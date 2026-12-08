/* Existing native Laguerre geometry and existing pressure law, with their
 * complete variational derivatives. No added weight inertia/shape energy. */
#include <malloc.h>
#include <limits.h>
#include "gfs_variational_pressure2d.h"
#include "gfs_variational_core.h"
#include "gfs_velocity_fit.h"
#define polygons_ragged gfs_var_pressure_unused_polygon_export
#include "../ext/certified_native/native_geometry.c"
#undef polygons_ragged
#ifdef GFS_VAR_PRESSURE_CUDA
#include "gfs_variational_pressure_cuda.h"
#include "vp_box_cuda.h"
#endif
/* GFS_VAR_PAR_MIN (default 2048): a loop over n cells or faces runs in parallel, and the per-cell gathers of the
 * incidence lists are used, when n is larger than this. One number for every such loop of the operator (it was the
 * literal 2048 in each of them). The results do not depend on it (each parallel loop gives the bits of its serial
 * loop); it decides only whether a patch of the local ticks, a few hundred to a few thousand cells, is worth the
 * start of the threads. */
static int vp_par_min(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_PAR_MIN");v=e?atoi(e):2048;if(v<0)v=0;}return v;}
/* v225 (2026-12-06): calloc for the work arrays of an evaluation, cleared by all threads. With the memory kept in the
 * heap (above) calloc clears recycled memory itself, in the calling thread: tens of megabytes at every evaluation of a
 * 1e5-cell mesh. */
static void vp_zero(void*p,size_t bytes){
 if(bytes<((size_t)1<<19)){memset(p,0,bytes);return;}
 const long nb=(long)((bytes+65535)>>16);
 #pragma omp parallel for schedule(static)
 for(long b=0;b<nb;b++){const size_t o=(size_t)b<<16;memset((char*)p+o,0,bytes-o<65536?bytes-o:65536);}
}
static void*vp_calloc(size_t num,size_t size){
 const size_t bytes=num*size;void*p=malloc(bytes?bytes:1);if(!p)return NULL;
 if(bytes<((size_t)1<<19)){memset(p,0,bytes);return p;}
 const long nb=(long)((bytes+65535)>>16);
 #pragma omp parallel for schedule(static)
 for(long b=0;b<nb;b++){const size_t o=(size_t)b<<16;memset((char*)p+o,0,bytes-o<65536?bytes-o:65536);}
 return p;
}

/* Export each native face endpoint. The old visualization export encodes
 * unit-periodic image owners; this one also supports RT reflecting walls
 * and KH's rectangular box, without altering the geometry operator. */
typedef struct {double x,y,angle;int owner;} VpPolygonVertex;
static int vp_vertex_order(const void*a,const void*b){
 double x=((const VpPolygonVertex*)a)->angle,y=((const VpPolygonVertex*)b)->angle;return(x>y)-(x<y);
}
int gfs_var_pressure_polygons(const GfsVarPressureConfig*c,const double*state13,
 int**offset,double**xy,int**owner){
 if(!c||!offset||!xy||!owner)return 0;
 *offset=NULL;*xy=NULL;*owner=NULL;int n=c->n,ok=0;
 GfsFvMesh m={0};m.n=n;m.dim=2;
 for(int a=0;a<2;a++){m.L[a]=c->L[a];m.bc[a]=c->bc[a];}
 m.cell=calloc(n,sizeof(*m.cell));if(!m.cell)return 0;
 for(int i=0;i<n;i++){m.cell[i].q[0]=state13[13*i];m.cell[i].q[1]=state13[13*i+1];m.cell[i].W=state13[13*i+9];}
 if(geometry_export(&m,NULL))goto cleanup;
 size_t total=0;for(int i=0;i<n;i++){total+=m.geometry[i].faces;if(total>INT_MAX)goto cleanup;}
 *offset=malloc(((size_t)n+1)*sizeof(int));*xy=malloc(2*total*sizeof(double));*owner=malloc(total*sizeof(int));
 if(!*offset||!*xy||!*owner)goto cleanup;
 (*offset)[0]=0;
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=m.geometry+i;VpPolygonVertex*v=malloc(g->faces*sizeof(*v));if(!v)goto cleanup;
  for(int k=0;k<g->faces;k++){GfsFvNativeFace*f=g->face+k;
   double x=f->centroid[0]+.5*f->area*f->normal[1],y=f->centroid[1]-.5*f->area*f->normal[0];
   v[k]=(VpPolygonVertex){m.cell[i].q[0]+x,m.cell[i].q[1]+y,atan2(y-g->centroid[1],x-g->centroid[0]),f->j};
  }
  qsort(v,g->faces,sizeof(*v),vp_vertex_order);int start=(*offset)[i];
  for(int k=0;k<g->faces;k++){(*xy)[2*(start+k)]=v[k].x;(*xy)[2*(start+k)+1]=v[k].y;(*owner)[start+k]=v[k].owner;}
  (*offset)[i+1]=start+g->faces;free(v);
 }
 ok=1;
 cleanup:lf_ragged_native_geometry_free(&m);free(m.cell);
 if(!ok){free(*offset);free(*xy);free(*owner);*offset=NULL;*xy=NULL;*owner=NULL;}return ok;
}

typedef struct {
 GfsFvMesh mesh;int nt,valid,nc[3],total,*head,*next,work_count;
 double h,cw[3],(*x)[3];NativeWork *work;
} VpCylinderGrid;
typedef struct {int owner;double grad[2];int mirror;} MotionNeighbor;
typedef struct {int count,capacity;MotionNeighbor *edges;} MotionNeighbors;
struct ContactCache;
static void contact_cache_destroy(struct ContactCache *);
struct FaceSolveHistory;
static void shared_history_free(struct FaceSolveHistory *);
struct GfsVarPressureWorkspace {
 int extensive_energy;
 int (*support_cuts)[3];int cut_count,cut_capacity;int clearance_certified; int clearance_predicting;
 struct ContactCache *contact_cache; int *ordering; int ordering_ready; struct FaceSolveHistory *face_history; const GfsVarPressureState *blend_base;
 MotionNeighbors *motion_neighbors;
 double re_diff,re_budget,re_dt,re_heat_sum,re_dye_sum,re_entropy_rate;
 const double *dye_origin;
 double *dye,*dye_rate,(*visc)[11];
 int re_limited;

 double face_horizon;
 GfsVarPressureConfig c; GfsFvMesh mesh;
 double h,*mem,*cap,*wr,*fp,*P,*D,*psi,*pw,*rhs,*step,*oldW,*trialW;
 double *q,*z,*r,*p,*ap,*pre,*tmp,*tmp2,*diag,*bv,*vd,*kd,*fw;
 double (*cx)[2],(*px)[2]; int *near,*mirror; unsigned char *active;
 int *row,*column,edge_capacity;double *coefficient,*jac_diagonal;
 int reuse,geometry_valid,nearest_valid,use_gpu; double (*nearest_x)[2];
 unsigned long long geometry_version;
 void *gpu; GfsVarPressurePerformance performance;
 int box_limit,box_active,*trow,*tcol;double*tcoef,*ns_mem;
 int cylinder,nt; GfsVarPressureState *sites; int *alias;
 int noclip;   /* region mode: exterior samples without the solid body (patch of a larger mesh) */
 int region_solid;   /* region mode of a mesh with the solid body: the cells of the patch are clipped by it as in the whole mesh */
 /* GFS_VAR_PATCH_HIDDEN (v256): neighbours of the UNCLIPPED cell whose faces lie inside the solid (whole mesh only) */
 int *hid_n,(*hid_j)[16];double (*hid_r)[16][2];int hid_cap;
 long *adj_off;int *adj_j;double (*adj_r)[2];   /* face lists imported from an evaluation done elsewhere (vp_import.inc); used instead of mesh.geometry by gfs_var_neighbors / gfs_var_level_limit */
 VpCylinderGrid cylinder_grid; void *box_gpu;
 GfsVarPressureBoundaryAudit boundary;
 double (*velocity_gradient)[3][3];
 /* GFS_VAR_SLIP_FLUX: mass, momentum and total-energy rates carried by the contact-induced face
  * motion (constrained minus free weight rate) of the latest evaluation; see contact.inc. */
 double *slip_m,(*slip_p)[2],*slip_E,slip_volume;int slip_active;
};
#include "vp_box_geometry.inc"
#include "nearest_cache.inc"
#include "gfs_variational_pressure_cylinder_geometry.inc"
static double vp_dot(int n,const double*a,const double*b){
 long double s=0;for(int i=0;i<n;i++)s+=(long double)a[i]*b[i];return (double)s;
}
static void vp_J(GfsVarPressureWorkspace*w,const double*x,double*y){
 const int n=w->c.n;
#pragma omp parallel for if(n>1024) schedule(static)
 for(int i=0;i<n;i++){
  double s=0;
  /* Preserve the native face order and arithmetic. Cache only the immutable
   * coefficients of the CURRENT geometry, avoiding full-face struct reads
   * and repeated divisions in every matrix-vector product. */
  for(int k=w->row[i];k<w->row[i+1];k++)
   s+=w->coefficient[k]*(x[i]-(w->column[k]<0?0:x[w->column[k]]));
  y[i]=s;
 }
}
#include "vp_box_solver.inc"
static void vp_spd(GfsVarPressureWorkspace*w,const double*x,double*y){
 int n=w->c.n;for(int i=0;i<n;i++)w->tmp[i]=w->q[i]*x[i];
 vp_J(w,w->tmp,w->tmp2);
 for(int i=0;i<n;i++)y[i]=x[i]+w->q[i]*w->tmp2[i];
}
/* (I+diag(D) J)^-1 b through I+sqrt(D)J sqrt(D), including capped D=0.
 * No diagonal shifts or physical tolerance changes. */
static int vp_solve_impl(GfsVarPressureWorkspace*w,const double*D,const double*b,
 double*out,GfsVarPressureAudit*a){
 if(w->box_active)return vp_box_solve(w,D,b,out,a,0);
 int n=w->c.n;vp_J(w,b,w->fw);
 for(int i=0;i<n;i++){
  if(!(D[i]>=0)||!isfinite(D[i]))return 0;
  w->q[i]=sqrt(D[i]);w->rhs[i]=w->q[i]*w->fw[i];w->z[i]=0;
  w->diag[i]=1+D[i]*w->jac_diagonal[i];w->r[i]=w->rhs[i];w->pre[i]=w->r[i]/w->diag[i];w->p[i]=w->pre[i];
 }
 double norm=sqrt(vp_dot(n,w->rhs,w->rhs)),rz=vp_dot(n,w->r,w->pre);
 int converged=norm==0;
#ifdef GFS_VAR_PRESSURE_CUDA
 if(!converged&&w->use_gpu){
  int iterations=0;
  if(gfs_vp_cuda_solve(&w->gpu,n,w->row[n],w->row,w->column,w->coefficient,
       w->geometry_version,w->q,w->diag,w->rhs,w->z,&iterations)){
   /* Original CPU arithmetic certifies the same SPD residual. */
   vp_spd(w,w->z,w->ap);
   for(int i=0;i<n;i++)w->tmp[i]=w->rhs[i]-w->ap[i];
   if(sqrt(vp_dot(n,w->tmp,w->tmp))<=4e-13*norm){
    converged=1;a->cg+=iterations;w->performance.gpu_solves++;
   }
  }
  if(!converged){
   w->performance.gpu_fallbacks++;
   for(int i=0;i<n;i++)w->z[i]=0;
  }
 }
#endif
 for(int it=0;it<500&&!converged;it++){
  vp_spd(w,w->p,w->ap);double pap=vp_dot(n,w->p,w->ap);
  if(!(pap>0)||!isfinite(pap)||!isfinite(rz))return 0;
  double alpha=rz/pap;
  for(int i=0;i<n;i++){w->z[i]+=alpha*w->p[i];w->r[i]-=alpha*w->ap[i];}
  a->cg++;
  if(sqrt(vp_dot(n,w->r,w->r))<=2e-13*norm){
   vp_spd(w,w->z,w->ap);
   for(int i=0;i<n;i++)w->r[i]=w->rhs[i]-w->ap[i];
   if(sqrt(vp_dot(n,w->r,w->r))<=4e-13*norm){converged=1;break;}
   for(int i=0;i<n;i++){w->pre[i]=w->r[i]/w->diag[i];w->p[i]=w->pre[i];}
   rz=vp_dot(n,w->r,w->pre);continue;
  }
  for(int i=0;i<n;i++)w->pre[i]=w->r[i]/w->diag[i];
  double next=vp_dot(n,w->r,w->pre),beta=next/rz;rz=next;
  for(int i=0;i<n;i++)w->p[i]=w->pre[i]+beta*w->p[i];
 }
 if(!converged)return 0;
 double scale=0,error=0;
 for(int i=0;i<n;i++)out[i]=b[i]-w->q[i]*w->z[i];
 vp_J(w,out,w->tmp);
 for(int i=0;i<n;i++){scale=fmax(scale,fabs(b[i]));error=fmax(error,fabs(out[i]+D[i]*w->tmp[i]-b[i]));}
 return isfinite(error)&&error<=2e-10*fmax(scale,1e-30);
}
static int vp_solve(GfsVarPressureWorkspace*w,const double*D,const double*b,
 double*out,GfsVarPressureAudit*a){
 double start=omp_get_wtime();w->performance.linear_solves++;
 int ok=vp_solve_impl(w,D,b,out,a);
 w->performance.linear_seconds+=omp_get_wtime()-start;return ok;
}
static int vp_geometry(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,const double*W){
 if(w->reuse&&w->geometry_valid){
  int equal=1;
  for(int i=0;i<w->c.n&&equal;i++)equal=w->mesh.cell[i].q[0]==s[i].x[0]&&
   w->mesh.cell[i].q[1]==s[i].x[1]&&w->mesh.cell[i].W==W[i];
  if(equal){w->performance.geometry_reuses++;return 1;}
 }
 double start=omp_get_wtime();w->geometry_valid=0;w->clearance_certified=0;
 for(int i=0;i<w->c.n;i++){
  w->mesh.cell[i].q[0]=s[i].x[0];w->mesh.cell[i].q[1]=s[i].x[1];w->mesh.cell[i].W=W[i];
 }
 w->performance.geometry_builds++;
 int bad=w->cylinder?vp_cylinder_geometry(w,s,W):geometry_export(&w->mesh,NULL);
 w->performance.geometry_seconds+=omp_get_wtime()-start;
 if(bad)return 0;
 int n=w->c.n;w->row[0]=0;
 for(int i=0;i<n;i++)w->row[i+1]=w->row[i]+w->mesh.geometry[i].faces;
 int ne=w->row[n];
 if(ne>w->edge_capacity){
  w->column=fv_memory(w->column,ne*sizeof(*w->column));
  w->coefficient=fv_memory(w->coefficient,ne*sizeof(*w->coefficient));w->edge_capacity=ne;
 }
 #pragma omp parallel for if(n>1024) schedule(static)
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;double jd=0;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int at=w->row[i]+k;
   w->column[at]=f->j<0?i:(f->j>=n?-1:f->j);
   w->coefficient[at]=f->j<0?0:f->area/(2*f->distance);
   if(f->j!=i)jd+=w->coefficient[at];
  }
  w->jac_diagonal[i]=jd;
 }
 w->box_active=0;
 if(w->box_limit&&w->cylinder)for(int i=0;i<n;i++)for(int k=0;k<w->mesh.geometry[i].faces;k++)
  w->box_active+=vp_box_face(w->mesh.geometry[i].face+k);
 vp_box_transpose(w);
 w->geometry_valid=1;w->geometry_version++;return 1;
}
static int vp_thermo(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
 const double*W,double*error){
 if(!vp_geometry(w,s,W))return 0;
 double e=0,base=w->c.kappa*w->c.kappa*w->h*w->h;
 for(int i=0;i<w->c.n;i++){
  double V=w->mesh.geometry[i].V,P=s[i].K*pow(s[i].m/V,w->c.gamma);
  if(!(P>0)||!isfinite(P))return 0;w->P[i]=P;
  double signal=P/w->c.pref;
  if(w->cylinder)signal*=V/(w->h*w->h);
  double f=w->c.dynamic?base*pow(signal,w->c.power):s[i].W;
  if(!isfinite(f))return 0;
  w->active[i]=w->c.dynamic&&f>=w->cap[i];
  w->wr[i]=w->c.dynamic?fmin(f,w->cap[i]):f;
  w->fp[i]=w->c.dynamic&&!w->active[i]?w->c.power*f/P:0;
  /* P V at fixed mass and entropy is proportional to V^(1-gamma). */
  w->D[i]=(w->cylinder?w->c.gamma-1:w->c.gamma)*P*w->fp[i]/V;
  e=fmax(e,fabs(W[i]-w->wr[i]));
 }
 *error=e/(w->h*w->h);return 1;
}
#include "../clearance.h"
static int vp_closure(GfsVarPressureWorkspace*w,GfsVarPressureState*s,GfsVarPressureAudit*a){
 int n=w->c.n;
 /* Certification of the interior branch, with a stop at first contact. */
 if(w->c.dynamic){
  int previously_certified=w->reuse && w->geometry_valid && w->clearance_certified;
  for(int i=0;i<n && previously_certified;i++)
    previously_certified=w->mesh.cell[i].q[0]==s[i].x[0] &&
      w->mesh.cell[i].q[1]==s[i].x[1] && w->mesh.cell[i].W==s[i].W;
  if(!previously_certified){
    const double started=omp_get_wtime();
    /* the scan certifies the ownership (support) bound of every generator; without that bound
     * (GFS_VAR_OWNERSHIP_SCALE >= 1e6, the convention of the 1D operator) there is nothing to certify */
    const int clear=clearance_scale()>=1e6?1:clearance_check(w,s);
    fprintf(stderr,"[RT clearance timing] seconds=%.9g\n",omp_get_wtime()-started);
    if(!clear){a->failure=48;return 0;}
  }else{
    fprintf(stderr,"[RT clearance reuse]\n");
  }
  #pragma omp parallel for schedule(static) if(n>vp_par_min())
  for(int i=0;i<n;i++){ w->cap[i]=1;w->oldW[i]=s[i].W;s[i].fraction=s[i].W;s[i].fraction_valid=1; }
  if(!vp_geometry(w,s,w->oldW)){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4] clearance geometry\n");a->failure=4;return 0;}
  w->clearance_certified=1;
  /* v225: when every cell passes the checks of the loop below (the normal case; tested first, in parallel, with the same
   * expressions) the loop has no early return and its cells are independent: it is run in parallel. Otherwise the serial
   * loop runs as before (same diagnostics, same state at the return). */
  if(n>vp_par_min()){
   double*tp=malloc(2*(size_t)n*sizeof(double));int tbad=!tp;
   if(tp){
    #pragma omp parallel for schedule(static) reduction(|:tbad)
    for(int i=0;i<n;i++){
     const double V=w->mesh.geometry[i].V;
     if(!(V>0 && isfinite(V))){tbad=1;continue;}
     double P,Kc;
     if(w->extensive_energy){
      if(!(s[i].U>0 && isfinite(s[i].U))){tbad=1;continue;}
      P=(w->c.gamma-1)*s[i].U/V;Kc=P*pow(V/s[i].m,w->c.gamma);tp[2*i+1]=Kc;
     }else{P=s[i].K*pow(s[i].m/V,w->c.gamma);Kc=s[i].K;tp[2*i+1]=P*V/(w->c.gamma-1);}
     if(!(P>0 && isfinite(P) && Kc>0 && isfinite(Kc)))tbad=1;
     tp[2*i]=P;
    }
    if(!tbad){
     #pragma omp parallel for schedule(static)
     for(int i=0;i<n;i++){
      if(w->extensive_energy)s[i].K=tp[2*i+1];else s[i].U=tp[2*i+1];
      s[i].W=w->oldW[i];s[i].V=w->mesh.geometry[i].V;s[i].P=w->P[i]=tp[2*i];
     }
     free(tp);return 1;
    }
    free(tp);
   }}
  for(int i=0;i<n;i++){
   const double V=w->mesh.geometry[i].V;
   if(!(V>0 && isfinite(V))){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4] V cell %d of %d V=%g x %g %g\n",i,n,V,s[i].x[0],s[i].x[1]);a->failure=4;return 0;}
   double P;
   if(w->extensive_energy){
    if(!(s[i].U>0 && isfinite(s[i].U))){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4] U cell %d of %d U=%g x %g %g\n",i,n,s[i].U,s[i].x[0],s[i].x[1]);a->failure=4;return 0;}
    P=(w->c.gamma-1)*s[i].U/V;
    s[i].K=P*pow(V/s[i].m,w->c.gamma);
   }else{
    P=s[i].K*pow(s[i].m/V,w->c.gamma);
    s[i].U=P*V/(w->c.gamma-1);
   }
   if(!(P>0 && isfinite(P) && s[i].K>0 && isfinite(s[i].K))){a->failure=4;return 0;}
   s[i].W=w->oldW[i];s[i].V=V;s[i].P=w->P[i]=P;
  }
  return 1;
 }
 for(int i=0;i<n;i++)w->oldW[i]=w->c.dynamic?fmin(fmax(s[i].W,0),w->cap[i]):s[i].W;
 for(int it=0;it<40;it++){
  double err;if(!vp_thermo(w,s,w->oldW,&err)){a->failure=4;return 0;}
  a->newton++;a->closure=err;
  if(err<2e-12){
   for(int i=0;i<n;i++){s[i].W=w->oldW[i];s[i].V=w->mesh.geometry[i].V;s[i].P=w->P[i];s[i].U=s[i].P*s[i].V/(w->c.gamma-1);}
   return 1;
  }
  for(int i=0;i<n;i++)w->bv[i]=w->wr[i]-w->oldW[i];
  if(!vp_solve(w,w->D,w->bv,w->step,a)){a->failure=5;return 0;}
  int accepted=0;double alpha=1;
  for(int back=0;back<24;back++,alpha*=.5){
   for(int i=0;i<n;i++)w->trialW[i]=fmin(fmax(w->oldW[i]+alpha*w->step[i],0),w->cap[i]);
   double next;
   if(vp_thermo(w,s,w->trialW,&next)&&(next<err*(1-1e-4*alpha)||next<2e-12)){
    memcpy(w->oldW,w->trialW,n*sizeof(double));accepted=1;break;
   }
  }
  if(!accepted){a->failure=6;return 0;}
 }
 a->failure=7;return 0;
}
static int restore_recorded_cuts(GfsVarPressureWorkspace *w,const char *path)
{
    FILE *file=fopen(path,"r");
    if(!file)return 0;
    int cells=0,count=0;
    int ok=fscanf(file,"%d %d",&cells,&count)==2 && cells==w->c.n && count>0 &&
           (size_t)count<=SIZE_MAX/sizeof(*w->support_cuts);
    if(ok){
        w->support_cuts=malloc((size_t)count*sizeof(*w->support_cuts));
        ok=w->support_cuts!=NULL;
    }
    for(int row=0;ok && row<count;row++){
        int *ids=w->support_cuts[row];
        ok=fscanf(file,"%d %d %d",ids,ids+1,ids+2)==3 &&
           ids[0]>=0 && ids[0]<cells && ids[1]>=0 && ids[1]<cells && ids[0]!=ids[1] &&
           ids[2]<cells && (ids[2]>=0 || (w->c.bc[1]==1 && ids[2]>=-2)) &&
           ids[2]!=ids[0];
    }
    char extra;
    const int clean=fscanf(file," %c",&extra)==EOF && !ferror(file);
    const int closed=fclose(file)==0;
    if(!ok||!clean||!closed)return 0;
    w->cut_count=w->cut_capacity=count;
    fprintf(stderr,"[RT restored support] triples=%d\n",count);
    return 1;
}

/* A patch workspace (exterior samples, region mode) of the local ticks carries the hyperbolic operator only (=1):
 * physical viscosity, conduction and dye of GFS_MATERIAL_REYNOLDS enter the patch cells through the slow part of the
 * host. =2 (2026-12-05, block evaluation for MPI): a region workspace WITH that physics; its rates are those of the
 * whole mesh for the cells a few rings inside the material edge (the same formulas; a cell next to a prescribed
 * sample has no exchange through the faces it cannot close). */
int gfs_var_pressure_create_inviscid=0;
GfsVarPressureWorkspace*gfs_var_pressure_create(const GfsVarPressureConfig*c){
 if(!c||c->n<2||!(c->gamma>1)||!(c->L[0]>0)||!(c->L[1]>0)||
    !(c->power>0)||!(c->pref>0)||!(c->pair_limit>0&&c->pair_limit<1))return NULL;
 GfsVarPressureWorkspace*w=calloc(1,sizeof(*w));if(!w)return NULL;
 const char*reuse=getenv("GFS_VAR_PRESSURE_REUSE"),*gpu=getenv("GFS_VAR_PRESSURE_GPU");
 w->reuse=!(reuse&&!strcmp(reuse,"0"));w->use_gpu=gpu&&!strcmp(gpu,"1");
 const char*box=getenv("GFS_VAR_CYLINDER_BOX20");w->box_limit=box&&!strcmp(box,"1");
 w->c=*c;w->h=sqrt(c->L[0]*c->L[1]/c->n);w->mesh.n=c->n;w->mesh.dim=2;
 for(int k=0;k<2;k++){w->mesh.L[k]=c->L[k];w->mesh.bc[k]=c->bc[k];}
 const char *re_text=getenv("GFS_MATERIAL_REYNOLDS");
 if(re_text && *re_text && strcmp(re_text,"0") && gfs_var_pressure_create_inviscid!=1){
  char *end;
  double reynolds=strtod(re_text,&end);
  if(end==re_text || *end || !(reynolds>0) || !isfinite(reynolds) ||
     (gfs_var_pressure_create_inviscid!=2 && (c->bc[0]!=0 || c->bc[1]!=0)) || c->gravity[0]!=0 || c->gravity[1]!=0){
   gfs_var_pressure_destroy(w);return NULL;
  }
  /* Reference KH velocity jump times layer separation is 2. */
  w->re_diff=2/reynolds;
  const char *budget=getenv("GFS_MATERIAL_DT");
  w->re_budget=budget?strtod(budget,&end):.000125;
  if((budget && (end==budget || *end)) || !(w->re_budget>0) || !isfinite(w->re_budget) ||
     !(w->re_diff>0) || !isfinite(w->re_diff)){
   gfs_var_pressure_destroy(w);return NULL;
  }
  w->visc=calloc(c->n,sizeof(*w->visc));
  w->dye=malloc((size_t)c->n*sizeof(*w->dye));
  w->dye_rate=calloc(c->n,sizeof(*w->dye_rate));
  if(!w->visc || !w->dye || !w->dye_rate){gfs_var_pressure_destroy(w);return NULL;}
  for(int i=0;i<c->n;i++)w->dye[i]=NAN;
 }
 {const char*nu_text=getenv("GFS_VAR_VISCOSITY_NU");      /* kinematic viscosity for a mesh with a solid body (vp_viscosity_open.inc) */
  if(nu_text&&*nu_text&&!w->visc){      /* also in the patch operator of the local ticks (vp_viscosity_open.inc) */const double nu=strtod(nu_text,NULL);
   if(nu>0&&isfinite(nu)){w->re_diff=nu;w->re_budget=.000125;w->visc=calloc(c->n,sizeof(*w->visc));if(!w->visc){gfs_var_pressure_destroy(w);return NULL;}}}}
 w->mesh.cell=calloc(c->n,sizeof(*w->mesh.cell));w->mem=calloc((size_t)c->n*26,sizeof(double));
 w->near=malloc(c->n*sizeof(int));w->mirror=malloc(c->n*sizeof(int));w->active=malloc(c->n);
 w->cx=calloc(c->n,sizeof(*w->cx));w->px=calloc(c->n,sizeof(*w->px));
 w->nearest_x=calloc(c->n,sizeof(*w->nearest_x));
 w->velocity_gradient=calloc(c->n,sizeof(*w->velocity_gradient));
 w->slip_m=calloc(c->n,sizeof(double));w->slip_p=calloc(c->n,sizeof(*w->slip_p));w->slip_E=calloc(c->n,sizeof(double));
 if(!w->slip_m||!w->slip_p||!w->slip_E){gfs_var_pressure_destroy(w);return NULL;}
 w->row=calloc(c->n+1,sizeof(*w->row));w->jac_diagonal=calloc(c->n,sizeof(double));
 if(!w->velocity_gradient||!w->mesh.cell||!w->mem||!w->near||!w->mirror||!w->active||!w->cx||!w->px||!w->row||!w->jac_diagonal||!w->nearest_x){gfs_var_pressure_destroy(w);return NULL;}
 if(c->dynamic){
  w->motion_neighbors=calloc(c->n,sizeof(*w->motion_neighbors));
  if(!w->motion_neighbors){gfs_var_pressure_destroy(w);return NULL;}
 }
 double*p=w->mem;int n=c->n;
#define VP_VECTOR(k) w->k=p;p+=n
 VP_VECTOR(cap);VP_VECTOR(wr);VP_VECTOR(fp);VP_VECTOR(P);VP_VECTOR(D);VP_VECTOR(psi);VP_VECTOR(pw);
 VP_VECTOR(rhs);VP_VECTOR(step);VP_VECTOR(oldW);VP_VECTOR(trialW);VP_VECTOR(q);VP_VECTOR(z);VP_VECTOR(r);
 VP_VECTOR(p);VP_VECTOR(ap);VP_VECTOR(pre);VP_VECTOR(tmp);VP_VECTOR(tmp2);VP_VECTOR(diag);VP_VECTOR(bv);
 VP_VECTOR(vd);VP_VECTOR(kd);VP_VECTOR(fw);
#undef VP_VECTOR
 const char *restore_path=getenv("LAG_RT_RECORDED_CUTS");
 if(restore_path && (!c->dynamic || !restore_recorded_cuts(w,restore_path))){
  gfs_var_pressure_destroy(w);
  return NULL;
 }
 return w;
}
void gfs_var_pressure_destroy(GfsVarPressureWorkspace*w){
 if(!w)return;shared_history_free(w->face_history);lf_ragged_native_geometry_free(&w->mesh);free(w->mesh.cell);free(w->mem);
 free(w->near);free(w->mirror);free(w->active);free(w->cx);free(w->px);
 free(w->visc);free(w->dye);free(w->dye_rate);free(w->velocity_gradient);free(w->slip_m);free(w->slip_p);free(w->slip_E);free(w->nearest_x);free(w->row);free(w->column);free(w->coefficient);free(w->jac_diagonal);
 if(w->motion_neighbors){for(int i=0;i<w->c.n;i++)free(w->motion_neighbors[i].edges);free(w->motion_neighbors);}
 free(w->sites);free(w->alias);vp_cylinder_grid_free(&w->cylinder_grid);
 free(w->adj_off);free(w->adj_j);free(w->adj_r);
 free(w->trow);free(w->tcol);free(w->tcoef);free(w->ns_mem);
#ifdef GFS_VAR_PRESSURE_CUDA
 gfs_vp_cuda_destroy(w->gpu);gfs_vp_box_cuda_destroy(w->box_gpu);
#endif
 contact_cache_destroy(w->contact_cache);free(w->ordering);free(w->support_cuts);free(w);
}
void gfs_var_pressure_performance(const GfsVarPressureWorkspace*w,GfsVarPressurePerformance*p){if(w&&p)*p=w->performance;}
static int vp_sign(int bits,int axis){return bits&((1<<axis)|(1<<(axis+3)))?-1:1;}
/* Existing Newtonian stress convention (planar restriction of 3D stress),
 * discretized by an affine-exact LS gradient and its EXACT transpose.
 * v is the kinetic/generator velocity in this native model. A/d weights
 * use the native Laguerre faces. This is physical viscosity, not AV.
 *
 * Q_i = V_i tau_i:G_i >= 0; F = -G^T(V tau), so v.F + sum Q = 0.
 * A mass-normalized quadratic-form bound limits explicit SSPRK2 diffusion.
 * No negative heat clipping, pair-distance smoothing or extra force exists.
 */
/* incidence lists of the face slots (defined in face_response.inc) */
static long *vp_fo,*vp_io,*vp_inc;static int *vp_own;static int vp_inc_ok,vp_has_ext,vp_has_wall,vp_inc_n;static const GfsFvGeometry*vp_inc_geom;
/* SLOW PHYSICS BOUND (2026-12-04). With GFS_VAR_RE (periodic box: viscosity, conduction, dye) the patch operator of
 * the local ticks is inviscid: physical viscosity reaches the
 * ticked cells only through the slow part (whole - patch), which is held over the macro step. The explicit diffusion
 * bound therefore limits the MACRO step, not only the finest tick (found on the viscous cylinder: strip cells ahead of
 * the stagnation point had a diffusion bound below the macro step and the viscous force grew exponentially). The
 * bound of the last whole-mesh evaluation is kept here for the runner. */
static double vp_slow_dt=HUGE_VAL;
double gfs_var_slow_bound(void){return vp_slow_dt;}
/* 2026-12-05: the same routine in region mode (block evaluation). A neighbour slot j >= n is an image of a material
 * cell (alias) or a prescribed sample; its state comes from the slots, its reaction goes to the aliased cell or is
 * dropped (the sample is not evaluated). On the periodic whole mesh every j < n and nothing changes. */
#define VP_SJ(J) ((J)<n?s+(J):w->sites+(J))
#define VP_JA(J) ((J)<n?(J):(w->alias&&w->alias[J]>=0?w->alias[J]:-1))
static int vp_physical_viscosity(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*a){
 int n=w->c.n,bad=0;double nu=w->re_diff;
 if(!(nu>0))return 1;
 memset(w->visc,0,(size_t)n*sizeof(*w->visc));
#pragma omp parallel for if(n>1024) reduction(|:bad) schedule(static)
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;double xx=0,xy=0,yy=0,t[4]={0};
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;
   if(f->mirror){bad=1;continue;}
   double z=f->area/f->distance,x=f->r[0],y=f->r[1];
   xx+=z*x*x;xy+=z*x*y;yy+=z*y*y;
   for(int d=0;d<2;d++){double dv=VP_SJ(j)->v[d]-s[i].v[d];t[2*d]+=z*dv*x;t[2*d+1]+=z*dv*y;}
  }
  double det=xx*yy-xy*xy;
  if(!(det>0)||!isfinite(det)){bad=1;continue;}
  double *b=w->visc[i];b[0]=yy/det;b[1]=-xy/det;b[2]=xx/det;
  double G[4];for(int d=0;d<2;d++){G[2*d]=t[2*d]*b[0]+t[2*d+1]*b[1];G[2*d+1]=t[2*d]*b[1]+t[2*d+1]*b[2];}
  double div=G[0]+G[3],mnu=s[i].m*nu;
  b[3]=mnu*(2*G[0]-(2./3)*div);b[4]=mnu*(G[1]+G[2]);b[5]=mnu*(2*G[3]-(2./3)*div);
  /* Algebraic sum of squares avoids negative local heat by cancellation. */
  double ex=G[0]-div/3,ey=G[3]-div/3,ez=-div/3,exy=.5*(G[1]+G[2]);
  b[6]=2*mnu*(ex*ex+ey*ey+ez*ez+2*exy*exy);
  if(!(b[6]>=0)||!isfinite(b[6])){bad=1;continue;}
  r[i].heat+=b[6];
 }
 if(bad)return 0;
 /* The summation order is deterministic. 2026-12-02: the face terms are computed in parallel and summed into the
  * forces and bounds of both cells in the serial order below (bitwise the former serial loop). */
 long*foff=malloc((size_t)(n+1)*sizeof(long));double*pq=NULL,*own=NULL;
 if(foff){foff[0]=0;for(int i=0;i<n;i++)foff[i+1]=foff[i]+w->mesh.geometry[i].faces;
  pq=malloc(3*(size_t)foff[n]*sizeof(double)+8);own=malloc((size_t)n*sizeof(double));}
 if(!foff||!pq||!own){free(foff);free(pq);free(own);return 0;}
#pragma omp parallel for if(n>1024) schedule(static)
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;double *b=w->visc[i],gx=0,gy=0,S=0;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;double z=f->area/f->distance;
   double ax=z*(b[0]*f->r[0]+b[1]*f->r[1]),ay=z*(b[1]*f->r[0]+b[2]*f->r[1]);
   double fx=b[3]*ax+b[4]*ay,fy=b[4]*ax+b[5]*ay;
   pq[3*(foff[i]+k)]=fx;pq[3*(foff[i]+k)+1]=fy;
   gx+=ax;gy+=ay;S+=hypot(ax,ay)/sqrt(VP_SJ(j)->m);
  }
  S+=hypot(gx,gy)/sqrt(s[i].m);b[7]=S;b[8]=gx;b[9]=gy;
  /* |G_i v|² <= S_i sum_k |a_ik| sqrt(m_k) |v_k|². */
  double scale=2*s[i].m*nu*S;
  own[i]=scale*hypot(gx,gy)/sqrt(s[i].m);
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;double z=f->area/f->distance;
   double ax=z*(b[0]*f->r[0]+b[1]*f->r[1]),ay=z*(b[1]*f->r[0]+b[2]*f->r[1]);
   pq[3*(foff[i]+k)+2]=scale*hypot(ax,ay)/sqrt(VP_SJ(j)->m);
  }
 }
 if(vp_inc_ok&&!w->cylinder){   /* per-cell gather in the serial order of the slots */
#pragma omp parallel for schedule(static)
  for(int t=0;t<n;t++){
   int done=0;
   for(long q=vp_io[t];q<vp_io[t+1];q++){
    const long sl=vp_inc[q]>>2;const int role=(int)(vp_inc[q]&3);
    if(!done&&sl>=vp_fo[t]){w->visc[t][10]+=own[t];done=1;}
    const double fx=pq[3*sl],fy=pq[3*sl+1];
    if(role&1){r[t].force[0]+=fx;r[t].force[1]+=fy;}
    if(role&2){r[t].force[0]-=fx;r[t].force[1]-=fy;w->visc[t][10]+=pq[3*sl+2];}
   }
   if(!done)w->visc[t][10]+=own[t];
  }
 }else{
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){const int j=VP_JA(g->face[k].j);const double fx=pq[3*(foff[i]+k)],fy=pq[3*(foff[i]+k)+1];
   r[i].force[0]+=fx;r[i].force[1]+=fy;if(j>=0){r[j].force[0]-=fx;r[j].force[1]-=fy;}}
 }
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;
  w->visc[i][10]+=own[i];
  for(int k=0;k<g->faces;k++){const int j=VP_JA(g->face[k].j);if(j>=0)w->visc[j][10]+=pq[3*(foff[i]+k)+2];}
 }
 }
 free(foff);free(pq);free(own);
 double bound=0;for(int i=0;i<n;i++)bound=fmax(bound,w->visc[i][10]);
 if(bound>0){double dt=1/bound;a->dt=fmin(a->dt,dt);vp_slow_dt=dt;}
 return 1;
}

#include "vp_re_scalar.inc"

#include "original_wall.inc"
#include "vp_viscosity_open.inc"
#include "gravity.inc"
#include "face_response.inc"

/* GFS_VAR_CENTERED_WORK=1 (same scheme as 3D LAG3D_VAR_CENTERED_WORK). Thermal power of a stage
 * update evaluated with the time-centred velocity vc = v_base + h F/(2m) on the frozen stage
 * geometry: volume rate, reconstruction work and viscous heat are linear in the velocity field and
 * the force is their transpose, so sum(power) + sum(F.vc) = 0 and no kinetic remainder is charged to
 * a cell's own internal energy. Requires fixed weights; interior, periodic-image and wall faces only
 * (no exterior stream, no gravity). The workspace geometry must be that of state a. */
int gfs_var_centred_power2d(GfsVarPressureWorkspace*w,const GfsVarPressureState*b,GfsVarPressureState*a,
                            const GfsVarPressureRate*r,double h,double*power){
 const int n=w->c.n;const double gamma=w->c.gamma;
 if(w->box_active||w->cylinder||!vp_cyl_fit_velocity(w,a))return 0;
 FaceShapeCell*c=calloc(n,sizeof(*c));double (*vc)[2]=malloc((size_t)n*sizeof(*vc));
 if(!c||!vc){free(c);free(vc);return 0;}
 face_shapes(w,a,c);
 for(int i=0;i<n;i++)for(int t=0;t<2;t++)vc[i][t]=b[i].v[t]+.5*h*r[i].force[t]/b[i].m;
 long double work=0,sum=0;int bad=0;long negc=0;
#pragma omp parallel for schedule(static) reduction(+:work,sum,negc) reduction(|:bad) if(n>1024)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;const double rho=a[i].m/a[i].V,cs=sqrt(gamma*a[i].P/rho);
  double vdot=0,cov=0,heat=0;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j;
   if(j>=n){bad=1;continue;}
   const double A=f->area,d=f->distance,dp=face_dp(g,f,c+i);
   const GfsVarPressureState*sj=j<0?a+i:a+j;
   double csj=sqrt(gamma*sj->P*sj->V/sj->m),g0=0,uint_n=0,mu_s=0,mu_c=0;
   for(int t=0;t<2;t++){
    const double nt=f->normal[t],z=f->centroid[t];
    uint_n+=nt*vc[i][t];
    if(j>=0){
     g0+=(z*vc[i][t]+(f->r[t]-z)*vp_sign(f->mirror,t)*vc[j][t])/d;
     mu_s+=(vp_sign(f->mirror,t)*a[j].v[t]-a[i].v[t])*nt;
     mu_c+=(vp_sign(f->mirror,t)*vc[j][t]-vc[i][t])*nt;
    }else{mu_s-=2*a[i].v[t]*nt;mu_c-=2*vc[i][t]*nt;}
   }
   vdot+=A*g0;cov+=A*dp*(g0-uint_n);
   if(mu_s<0){const double q=vp_cyl_pair_viscosity(w,a,i,f,f->centroid,A,cs,csj);heat+=vp_share*q*A*(-mu_c);}
   else if(vp_av_symmetric()&&mu_s>0){const double q=vp_cyl_pair_viscosity_open(w,a,i,f,f->centroid,A,cs,csj);heat+=vp_share*q*A*mu_c;}
  }
  if(heat<0&&heat*h<-1e-12*b[i].U)negc++;
  power[i]=-a[i].P*vdot-cov+heat;
  double mech=0;for(int t=0;t<2;t++)mech+=r[i].force[t]*vc[i][t];
  work+=power[i]+mech;sum+=fabsl((long double)power[i])+fabsl((long double)mech);
 }
 free(c);free(vc);
 const double defect=(double)(fabsl(work)/fmaxl(sum,1e-25L));
 if(bad||!(defect<=2e-9)){fprintf(stderr,"[var2d] centred-work unsupported or defect=%g bad=%d\n",defect,bad);return 0;}
 {static int strict=-1;if(strict<0){const char*e=getenv("GFS_VAR_CENTERED_STRICT");strict=e&&!strcmp(e,"1");}
  if(strict&&negc)return 0;}
 return 1;
}
/* These are exactly the face and AV bounds in the full evaluation below.
 * A rejection here cannot turn a previously inadmissible step into acceptance.
 * Volume-rate and all other checks still run for every accepted trial. */
static double vp_trial_bound(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){
 double dt=HUGE_VAL;int n=w->c.n;double gamma=w->c.gamma;
#pragma omp parallel for if(n>1024) reduction(min:dt) schedule(static)
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;double rho=s[i].m/s[i].V,cs=sqrt(gamma*s[i].P/rho),av_bound=0;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;double mu=0;
   for(int d=0;d<2;d++)mu+=(vp_sign(f->mirror,d)*s[j].v[d]-s[i].v[d])*f->normal[d];
   double csj=sqrt(gamma*s[j].P*s[j].V/s[j].m),rhob=.5*(rho+s[j].m/s[j].V),comp=fmax(-mu,0);
   double derivative=rhob*f->area*(.5*(cs+csj)+4*comp);
   av_bound+=derivative*(1/s[i].m+1/sqrt(s[i].m*s[j].m));
   dt=fmin(dt,w->c.cfl*f->distance/(cs+csj+4*comp+fabs(mu)));
  }
  if(av_bound>0)dt=fmin(dt,1/av_bound);
 }
 return dt;
}
static int measure_trial_impl(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*out,double trial_dt){
 if(!w||!s||!r||!out)return 0;
 double start=omp_get_wtime();int n=w->c.n;double gamma=w->c.gamma;
 GfsVarPressureAudit a={.dt=HUGE_VAL,.min_entropy_factor=HUGE_VAL};
 for(int i=0;i<n;i++)if(!(s[i].m>0)||!(s[i].K>0)||!isfinite(s[i].m)||!isfinite(s[i].K)){
  a.failure=1;*out=a;return 0;}
 if(!vp_closure(w,s,&a)){*out=a;return 0;}
 if(!w->cylinder && w->c.dynamic){
  /* The flat slip wall is the bisector of a site and its own image.
   * J is already assembled from the original topology. Restore image IDs
   * before cache reuse or another closure, including on failed trials. */
  if(w->c.bc[1])for(int i=0;i<n;i++){
   GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++){
    GfsFvNativeFace*f=g->face+k;
    if(f->j<0 || f->j>=n){a.failure=48;*out=a;return 0;}
   }
  }
  if(w->c.bc[1])for(int i=0;i<n;i++){
   GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++)if(g->face[k].mirror && g->face[k].j==i)g->face[k].j=-1;
  }
  int ok=face_response_rhs(w,s,r,&a,trial_dt);
  if(w->c.bc[1])for(int i=0;i<n;i++){
   GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++)if(g->face[k].mirror && g->face[k].j<0)g->face[k].j=i;
  }
  a.seconds=omp_get_wtime()-start;*out=a;return ok;
 }
 if(w->cylinder){int ok=w->c.dynamic?face_response_rhs(w,s,r,&a,trial_dt):vp_cylinder_rhs(w,s,r,&a,trial_dt);a.seconds=omp_get_wtime()-start;*out=a;return ok;}
 if(trial_dt>0){
  double bound=vp_trial_bound(w,s);
  if(trial_dt>bound*(1+1e-12)){
   a.dt=bound;w->performance.cfl_early++;*out=a;return -1;
  }
 }
 memset(r,0,n*sizeof(*r));memset(w->px,0,n*sizeof(*w->px));memset(w->pw,0,n*sizeof(double));
 long double potential=0;
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;
  for(int d=0;d<2;d++){
   potential-=s[i].m*w->c.gravity[d]*(s[i].x[d]+g->centroid[d]);
  }
  /* The physical-face Reynolds derivative below already includes the
   * centroid translation. Adding a separate m*grad(Phi) double-counts it. */
  double rho=s[i].m/s[i].V;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;
   for(int q=0;q<f->count;q++){
    GfsFvPoint*pt=g->point+f->point+q;double value=0;
    for(int d=0;d<2;d++)value-=w->c.gravity[d]*(pt->x[d]-g->centroid[d]);
    double fac=pt->weight*rho*value/f->distance;
    w->pw[i]+=.5*fac;w->pw[j]-=.5*fac;
    for(int d=0;d<2;d++){
     w->px[i][d]+=fac*pt->x[d];w->px[j][d]+=fac*(f->r[d]-pt->x[d])*vp_sign(f->mirror,d);
    }
   }
  }
 }
 for(int i=0;i<n;i++)w->bv[i]=w->P[i]+w->D[i]*w->pw[i];
 if(!vp_solve(w,w->D,w->bv,w->psi,&a)){a.failure=8;*out=a;return 0;}
 vp_J(w,w->psi,w->fw);
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;double rho=s[i].m/s[i].V,cs=sqrt(gamma*s[i].P/rho),av_bound=0;
  r[i].force[0]-=w->px[i][0];r[i].force[1]-=w->px[i][1];w->bv[i]=0;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;double fac=f->area/f->distance;
   double mu=0;
   for(int d=0;d<2;d++){
    int sign=vp_sign(f->mirror,d);
    r[i].force[d]+=fac*w->psi[i]*f->centroid[d];
    r[j].force[d]+=fac*w->psi[i]*(f->r[d]-f->centroid[d])*sign;
    w->bv[i]+=fac*(f->centroid[d]*s[i].v[d]+(f->r[d]-f->centroid[d])*s[j].v[d]*sign);
    mu+=(sign*s[j].v[d]-s[i].v[d])*f->normal[d];
   }
   double csj=sqrt(gamma*s[j].P*s[j].V/s[j].m),rhob=.5*(rho+s[j].m/s[j].V),comp=fmax(-mu,0);
   /* Existing alpha=1, beta=2 Monaghan pair pressure and half-pair heat. */
   double av=rhob*(.5*(cs+csj)*comp+2*comp*comp);
   double derivative=rhob*f->area*(.5*(cs+csj)+4*comp);
   av_bound+=derivative*(1/s[i].m+1/sqrt(s[i].m*s[j].m));
   for(int d=0;d<2;d++)r[i].force[d]-=av*f->area*f->normal[d];
   r[i].heat+=.5*av*f->area*comp;
   a.dt=fmin(a.dt,w->c.cfl*f->distance/(cs+csj+4*comp+fabs(mu)));
   a.pair_ratio=fmax(a.pair_ratio,fabs(s[i].W-s[j].W)/(f->distance*f->distance));
  }
  if(av_bound>0)a.dt=fmin(a.dt,1/av_bound);
  if(w->active[i]){
   int j=w->near[i];a.active++;
   for(int d=0;d<2;d++){
    double fx=w->cx[i][d],sign=vp_sign(w->mirror[i],d),q=w->fw[i]-w->pw[i];
    r[i].force[d]-=fx*q;r[j].force[d]+=fx*sign*q;
   }
  }
  double ri=1+(gamma-1)*w->fp[i]/s[i].V*(w->pw[i]-w->fw[i]);
  if(!(ri>0)||!isfinite(ri)){a.failure=9;*out=a;return 0;}
  r[i].entropy_factor=ri;a.min_entropy_factor=fmin(a.min_entropy_factor,ri);
  r[i].Kdot=r[i].heat*s[i].K/(s[i].U*ri);a.heat_sum+=r[i].heat;
 }
 if(a.pair_ratio>w->c.pair_limit+1e-10){a.failure=10;*out=a;return 0;}
 /* A Vdot = B v+J(f_x v+f_P P/K Kdot), A=I+J D.
  * The same transpose solve gives A^-1 b = b-J(I+D J)^-1 D b. */
 for(int i=0;i<n;i++){
  double fxv=0;
  if(w->active[i])for(int d=0;d<2;d++)fxv+=w->cx[i][d]*(vp_sign(w->mirror[i],d)*s[w->near[i]].v[d]-s[i].v[d]);
  w->kd[i]=fxv+w->fp[i]*s[i].P/s[i].K*r[i].Kdot;
 }
 vp_J(w,w->kd,w->vd);
 for(int i=0;i<n;i++){w->vd[i]+=w->bv[i];w->trialW[i]=w->D[i]*w->vd[i];}
 if(!vp_solve(w,w->D,w->trialW,w->step,&a)){a.failure=11;*out=a;return 0;}
 vp_J(w,w->step,w->tmp);
 long double energy=potential,power=0,scale=0;
 for(int i=0;i<n;i++){
  r[i].Vdot=w->vd[i]-w->tmp[i];r[i].Wdot=w->kd[i]-w->D[i]*r[i].Vdot;
  double udot=-s[i].P*r[i].Vdot+s[i].U/s[i].K*r[i].Kdot;
  double pdot=w->pw[i]*r[i].Wdot;
  for(int d=0;d<2;d++){pdot+=w->px[i][d]*s[i].v[d];power+=(long double)s[i].v[d]*r[i].force[d];
   scale+=fabs(s[i].v[d]*r[i].force[d]);energy+=.5L*s[i].m*s[i].v[d]*s[i].v[d];}
  energy+=s[i].U;power+=udot+pdot;scale+=fabs(udot)+fabs(pdot);
  double h=sqrt(s[i].V),speed=h*fabs(r[i].Vdot)/s[i].V;
  a.dt=fmin(a.dt,w->c.cfl*h/(sqrt(gamma*s[i].P*s[i].V/s[i].m)+speed));
  /* Positive heating does not impose an entropy-positivity CFL. The
   * acoustic, volume and AV stability bounds above are reevaluated after
   * heating at every SSP stage. No K/Kdot bound on cold pre-shock cells. */
 }
 a.energy=(double)energy;a.potential=(double)potential;a.power_defect=(double)power;a.power_scale=(double)scale;
 a.seconds=omp_get_wtime()-start;
 if(!isfinite(a.energy)||!(a.dt>0)||!isfinite(a.dt)||(!w->noclip&&fabs(a.power_defect)>2e-9*fmax(a.power_scale,1e-25))){      /* a patch is an open system (see face_response.inc) */
  a.failure=12;*out=a;return 0;}
 *out=a;return 1;
}
int gfs_var_pressure_evaluate_trial(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*out,double trial_dt){
 /* v224 (2026-12-06): the work arrays of an evaluation (some tens of arrays of n or of the number of faces) are taken and
  * returned at every evaluation. With the defaults of the C library each of them is a fresh mapping: its pages are
  * faulted in again, and the unmapping interrupts every thread of the process. The memory is now kept in the heap of
  * the process (no mapping per array, no trimming). No effect on the results. GFS_VAR_MALLOC_HEAP=0: the defaults. */
 {static int mh=-1;if(mh<0){const char*e=getenv("GFS_VAR_MALLOC_HEAP");mh=!(e&&!strcmp(e,"0"));
   if(mh){mallopt(M_MMAP_MAX,0);mallopt(M_TRIM_THRESHOLD,INT_MAX);mallopt(M_TOP_PAD,256<<20);}}}
    const double started=omp_get_wtime();
    const int base=(w->blend_base!=NULL);
    const double h=w->face_horizon;
    const GfsVarPressurePerformance before=w->performance;
    w->slip_active=0;
    const int ok=measure_trial_impl(w,s,r,out,trial_dt);
    fprintf(stderr,"[RHS stage probe] base=%d h=%.17g trial=%.17g result=%d failure=%d seconds=%.9g geometry_s=%.9g linear_s=%.9g solves=%lld\n",
            base,h,trial_dt,ok,out->failure,omp_get_wtime()-started,
            w->performance.geometry_seconds-before.geometry_seconds,
            w->performance.linear_seconds-before.linear_seconds,
            w->performance.linear_solves-before.linear_solves);
    return ok;
}
int gfs_var_pressure_evaluate(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*a){
 const int ok=gfs_var_pressure_evaluate_trial(w,s,r,a,0);
 /* GFS_VAR_PAIR_PROBE=1 with GFS_VAR_COUPLED_DIAG=1 (2026-12-03): DIAGNOSTIC, ends the run. Linear response of
  * the stiff pair recorded by coupled_frequency: (1) a relative velocity dv along the lever direction of cell k:
  * change of Vdot_k, Vdot_o per dv; (2) a pressure change dP_k (through U_k): change of F_k.l^ and F_o.l^ per dP. */
 static int probed=0;
 if(ok&&!probed&&getenv("GFS_VAR_PAIR_PROBE")&&vp_probe_k>=0){
  probed=1;const int n=w->c.n,k=vp_probe_k,o=vp_probe_o;
  GfsVarPressureState*s2=malloc((size_t)n*sizeof*s2);GfsVarPressureRate*r2=malloc((size_t)n*sizeof*r2);GfsVarPressureAudit a2;
  const double ln=hypot(vp_probe_l[0],vp_probe_l[1]),lh[2]={vp_probe_l[0]/ln,vp_probe_l[1]/ln};
  fprintf(stderr,"[PAIR_PROBE] pair %d-%d x_k %.9g %.9g x_o %.9g %.9g v_k %.6g %.6g v_o %.6g %.6g lever (%.4g, %.4g) |l| %.4g\n",k,o,s[k].x[0],s[k].x[1],s[o].x[0],s[o].x[1],s[k].v[0],s[k].v[1],s[o].v[0],s[o].v[1],vp_probe_l[0],vp_probe_l[1],ln);
  for(int pass=0;pass<4;pass++){
   const double dv=(pass==0?1e-5:pass==1?-1e-5:0),dU=(pass==2?1e-6*s[k].U:pass==3?-1e-6*s[k].U:0);
   memcpy(s2,s,(size_t)n*sizeof*s2);
   for(int t=0;t<2;t++)s2[k].v[t]+=dv*lh[t];
   s2[k].U+=dU;
   memset(&a2,0,sizeof a2);
   if(!gfs_var_pressure_evaluate_trial(w,s2,r2,&a2,0)){fprintf(stderr,"[PAIR_PROBE] pass %d failed %d\n",pass,a2.failure);continue;}
   double fk=0,fo=0,fk0=0,fo0=0;for(int t=0;t<2;t++){fk+=r2[k].force[t]*lh[t];fo+=r2[o].force[t]*lh[t];fk0+=r[k].force[t]*lh[t];fo0+=r[o].force[t]*lh[t];}
   fprintf(stderr,"[PAIR_PROBE] pass %d dv %.3g dU %.3g (dP %.4g): dVdot_k %.6g dVdot_o %.6g | dF_k.l %.6g dF_o.l %.6g | P_k %.6g P2_k %.6g\n",
    pass,dv,dU,s2[k].P-s[k].P,r2[k].Vdot-r[k].Vdot,r2[o].Vdot-r[o].Vdot,fk-fk0,fo-fo0,s[k].P,s2[k].P);
  }
  fprintf(stderr,"[PAIR_PROBE] predicted |dVdot|/dv: A L (1-phi) = %.6g, A L = %.6g\n",vp_probe_A*vp_probe_L*(1-vp_probe_phi),vp_probe_A*vp_probe_L);
  free(s2);free(r2);fflush(stderr);exit(3);
 }
 return ok;
}

int gfs_var_set_extensive(GfsVarPressureWorkspace*w,int use){
 if(!w || (use && !w->c.dynamic))return 0;
 w->extensive_energy=use;
 return 1;
}

/* Apply the slip transport of the latest (midpoint) evaluation to the provisional end state:
 * pairwise antisymmetric exchange of mass, momentum and total energy, so the three totals are
 * unchanged to roundoff. Internal energy is total minus the kinetic energy of the new mean velocity. */
int gfs_var_slip_apply(GfsVarPressureWorkspace*w,GfsVarPressureState*out,double h){
 if(!w||!w->slip_active)return 1;
 const int n=w->c.n;int bad=0;
#pragma omp parallel for if(n>1024) reduction(|:bad) schedule(static)
 for(int i=0;i<n;i++){
  if(w->slip_m[i]==0&&w->slip_E[i]==0&&w->slip_p[i][0]==0&&w->slip_p[i][1]==0)continue;
  const double m0=out[i].m,m1=m0+h*w->slip_m[i];
  if(!(m1>.5*m0)){bad=1;continue;}
  double ke0=0,ke1=0,v[2];
  for(int d=0;d<2;d++){ke0+=.5*m0*out[i].v[d]*out[i].v[d];v[d]=(m0*out[i].v[d]+h*w->slip_p[i][d])/m1;ke1+=.5*m1*v[d]*v[d];}
  const double U=out[i].U+ke0+h*w->slip_E[i]-ke1;
  if(!(U>0&&isfinite(U))){bad=1;continue;}
  out[i].m=m1;out[i].v[0]=v[0];out[i].v[1]=v[1];out[i].U=U;
 }
 if(getenv("GFS_VAR_FACE_AUDIT"))fprintf(stderr,"[slip flux] h=%.6g swept_volume=%.6g ok=%d\n",h,h*w->slip_volume,!bad);
 w->slip_active=0;return !bad;
}

#include "vp_import.inc"
