/* Existing native Laguerre geometry and existing pressure law, with their
 * complete variational derivatives. No added weight inertia/shape energy. */
#include "gfs_variational_pressure2d.h"
#include "gfs_variational_core.h"
#include "gfs_velocity_fit.h"
#define polygons_ragged gfs_var_pressure_unused_polygon_export
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/BaselineEnergyDynamicWeight2D_20261113_v1/periodic_power_polygons_ragged_export.c"
#undef polygons_ragged
#ifdef GFS_VAR_PRESSURE_CUDA
#include "gfs_variational_pressure_cuda.h"
#include "vp_box_cuda.h"
#endif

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
struct FaceSolveHistory;
static void shared_history_free(struct FaceSolveHistory *);
struct GfsVarPressureWorkspace {
 int (*line_end)[2],line_end_count;int (*line_cuts)[2];int cut_count,cut_capacity;const GfsVarPressureState *contact_base;unsigned long contact_events; int used_cells;unsigned char *touched_cell;long double *end_drop; int *end_side;
 struct FaceSolveHistory *face_history;
 MotionNeighbors *motion_neighbors;
 double re_diff,re_budget,re_dt,re_heat_sum,re_dye_sum,re_entropy_rate;
 double *dye,*dye_rate,(*visc)[11];
 int re_limited;

 double wall_audit[7];double face_horizon, reservoir_pressure[2];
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
 VpCylinderGrid cylinder_grid; void *box_gpu;
 GfsVarPressureBoundaryAudit boundary;
 double (*velocity_gradient)[3][3];
};
#include "vp_box_geometry.inc"

static int interval_open(const GfsVarPressureWorkspace *w,const GfsFvNativeFace *f){
 return f->mirror && gfs_fv_boundary_type(w->c.bc[0],f->normal[0]>0)==GFS_FV_MOVING_TRANSMIT;
}
int gfs_vp1d_set_reservoir_pressure(GfsVarPressureWorkspace*w,double left,double right){
 if(!w || !(left>0 && right>0))return 0;
 w->reservoir_pressure[0]=left;w->reservoir_pressure[1]=right;return 1;
}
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
 double start=omp_get_wtime();w->geometry_valid=0;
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
static int remember_cut(GfsVarPressureWorkspace*w,int i,int j){
 if(abs(i-j)<=1)return 1;
 for(int k=0;k<w->cut_count;k++)if(w->line_cuts[k][0]==i&&w->line_cuts[k][1]==j)return 1;
 if(w->cut_count==w->cut_capacity){
    int n=2*w->cut_capacity+4;void*p=realloc(w->line_cuts,(size_t)n*sizeof(*w->line_cuts));
    if(!p)return 0;w->line_cuts=p;w->cut_capacity=n;
 }
 w->line_cuts[w->cut_count][0]=i;w->line_cuts[w->cut_count++][1]=j;return 1;
}
static int vp_closure(GfsVarPressureWorkspace*w,GfsVarPressureState*s,GfsVarPressureAudit*a){
 int n=w->c.n;
 if(w->c.dynamic){
  double minimum=HUGE_VAL,maximum=-HUGE_VAL;
  for(int i=0;i<n;i++){
    w->oldW[i]=s[i].W;
    if(!isfinite(s[i].W)){a->failure=42;return 0;}
    minimum=fmin(minimum,s[i].W);maximum=fmax(maximum,s[i].W);
  }
  static int nobound=-1;if(nobound<0){const char*e=getenv("GFS_VAR_OWNERSHIP_SCALE");nobound=e&&atof(e)>=1e6;}
  static int wallb=-1;if(wallb<0){const char*e=getenv("GFS_VAR_OWNERSHIP_WALL");wallb=e&&!strcmp(e,"1");}
  for(int i=0;i<n;i++){
    if(nobound&&!(wallb&&((i==0&&gfs_fv_boundary_type(w->c.bc[0],0)==GFS_FV_REFLECT)||(i==n-1&&gfs_fv_boundary_type(w->c.bc[0],1)==GFS_FV_REFLECT))))continue;
    double ell=HUGE_VAL,x=s[i].x[0];
    if(i)ell=fmin(ell,x-s[i-1].x[0]);
    else if(gfs_fv_boundary_type(w->c.bc[0],0)==GFS_FV_REFLECT)ell=fmin(ell,2*x);
    if(i+1<n)ell=fmin(ell,s[i+1].x[0]-x);
    else if(gfs_fv_boundary_type(w->c.bc[0],1)==GFS_FV_REFLECT)ell=fmin(ell,2*(w->c.L[0]-x));
    if(!(ell>0)){a->failure=43;return 0;}
    for(int dj=-1;dj<=1;dj+=2)for(int j=i+dj;j>=0&&j<n;j+=dj){
      double bound=ell*fabs(s[j].x[0]-x);
      /* The root test admits a tight face within roundoff. Exclude the
         entire remaining ray only when every such candidate is impossible. */
      const double max_weight=fmax(fabs(minimum),fabs(maximum));
      if(bound-(s[i].W-minimum)>128*DBL_EPSILON*(bound+fabs(s[i].W)+max_weight))break;
      double dw=s[i].W-s[j].W;
      if(dw>=bound-128*DBL_EPSILON*(bound+fabs(s[i].W)+fabs(s[j].W))&&!remember_cut(w,i,j)){a->failure=43;return 0;}
      if(dw>bound+128*DBL_EPSILON*(bound+fabs(s[i].W)+fabs(s[j].W))){
        fprintf(stderr,"[support exceedance] donor=%d other=%d dx=%.17g ell=%.17g ratio=%.17g\n",i,j,fabs(s[j].x[0]-x),ell,dw/bound);
        a->failure=43;return 0;
      }
    }
  }
  if(!vp_geometry(w,s,w->oldW)){a->failure=4;return 0;}
  for(int i=0;i<n;i++){
   double V=w->mesh.geometry[i].V,P=(w->c.gamma-1)*s[i].U/V;
   if(!(V>0 && P>0 && isfinite(P))){a->failure=4;return 0;}
   s[i].V=V;s[i].P=w->P[i]=P;s[i].K=P*pow(V/s[i].m,w->c.gamma);
  }
  return 1;
 }
 /* Nearest-site ceiling from the ORIGINAL Voronoi builder, not a search
  * over potentially missing neighbors of a differently weighted mesh. */
 int same=w->reuse&&w->nearest_valid;
 for(int i=0;i<n&&same;i++)same=w->nearest_x[i][0]==s[i].x[0]&&w->nearest_x[i][1]==s[i].x[1];
 if(!same){
 w->nearest_valid=0;memset(w->trialW,0,n*sizeof(double));
 if(!vp_geometry(w,s,w->trialW)){a->failure=2;return 0;}
 for(int i=0;i<n;i++){
  if(w->cylinder){w->nearest_x[i][0]=s[i].x[0];w->nearest_x[i][1]=s[i].x[1];continue;}
  GfsFvGeometry*g=w->mesh.geometry+i;double d2=HUGE_VAL;int best=-1;
  for(int k=0;k<g->faces;k++){if(interval_open(w,g->face+k))continue;double v=g->face[k].distance*g->face[k].distance;if(v<d2){d2=v;best=k;}}
  if(best<0||!(d2>0)){a->failure=3;return 0;}
  if(!motion_cache_nearest(w,i,g,sqrt(d2))){a->failure=3;return 0;}
  GfsFvNativeFace*f=g->face+best;w->cap[i]=w->c.pair_limit*d2;w->near[i]=f->j;w->mirror[i]=f->mirror;
  w->cx[i][0]=2*w->c.pair_limit*f->r[0];w->cx[i][1]=2*w->c.pair_limit*f->r[1];
  w->nearest_x[i][0]=s[i].x[0];w->nearest_x[i][1]=s[i].x[1];
 }
 w->nearest_valid=1;
 if(w->cylinder)w->geometry_valid=0; /* nearest mesh had zero exterior W */
 }else w->performance.nearest_reuses++;
 if(w->c.dynamic){
  if(w->box_limit){a->failure=40;return 0;}
  for(int i=0;i<n;i++){
   if(!(w->cap[i]>0)){a->failure=41;return 0;}
   double eta=s[i].fraction_valid?s[i].fraction:s[i].W/w->cap[i];
   if(!isfinite(eta)||eta<0||eta>1+8*DBL_EPSILON){a->failure=42;return 0;}
   /* A ratio of the exact ceiling at restart can round one ulp above unity. */
   s[i].fraction=fmin(eta,1.0);s[i].fraction_valid=1;
   w->oldW[i]=s[i].fraction*w->cap[i];
   if(w->oldW[i]<0||w->oldW[i]>w->cap[i]){a->failure=43;return 0;}
  }
  if(!vp_geometry(w,s,w->oldW)){a->failure=4;return 0;}
  for(int i=0;i<n;i++){
   double V=w->mesh.geometry[i].V;
   double P=(w->c.gamma-1)*s[i].U/V;
   if(!(V>0 && P>0 && isfinite(P))){a->failure=4;return 0;}
   s[i].W=w->oldW[i];s[i].V=V;s[i].P=w->P[i]=P;
   s[i].K=P*pow(V/s[i].m,w->c.gamma);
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
GfsVarPressureWorkspace*gfs_var_pressure_create(const GfsVarPressureConfig*c){
 if(!c||c->n<2||!(c->gamma>1)||!(c->L[0]>0)||!(c->L[1]>0)||
    !(c->power>0)||!(c->pref>0)||!(c->pair_limit>0&&c->pair_limit<1))return NULL;
 GfsVarPressureWorkspace*w=calloc(1,sizeof(*w));if(!w)return NULL;
 const char*reuse=getenv("GFS_VAR_PRESSURE_REUSE"),*gpu=getenv("GFS_VAR_PRESSURE_GPU");
 w->reuse=!(reuse&&!strcmp(reuse,"0"));w->use_gpu=gpu&&!strcmp(gpu,"1");
 const char*box=getenv("GFS_VAR_CYLINDER_BOX20");w->box_limit=box&&!strcmp(box,"1");
 w->c=*c;w->h=c->L[0]/c->n;w->mesh.n=c->n;w->mesh.dim=1;
 for(int k=0;k<2;k++){w->mesh.L[k]=c->L[k];w->mesh.bc[k]=c->bc[k];}
 const char *re_text=getenv("GFS_MATERIAL_REYNOLDS");
 if(re_text && *re_text && strcmp(re_text,"0")){
  char *end;
  double reynolds=strtod(re_text,&end);
  if(end==re_text || *end || !(reynolds>0) || !isfinite(reynolds) ||
     c->bc[0]!=0 || c->bc[1]!=0 || c->gravity[0]!=0 || c->gravity[1]!=0){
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
 w->touched_cell=calloc(c->n,1);if(!w->touched_cell){gfs_var_pressure_destroy(w);return NULL;}
 w->line_end=calloc(c->n,sizeof(*w->line_end));if(!w->line_end){gfs_var_pressure_destroy(w);return NULL;}
 w->end_drop=calloc(c->n,sizeof(*w->end_drop));w->end_side=calloc(c->n,sizeof(*w->end_side));
 if(!w->end_drop||!w->end_side){gfs_var_pressure_destroy(w);return NULL;}
 w->mesh.cell=calloc(c->n,sizeof(*w->mesh.cell));w->mem=calloc((size_t)c->n*26,sizeof(double));
 w->near=malloc(c->n*sizeof(int));w->mirror=malloc(c->n*sizeof(int));w->active=malloc(c->n);
 w->cx=calloc(c->n,sizeof(*w->cx));w->px=calloc(c->n,sizeof(*w->px));
 w->nearest_x=calloc(c->n,sizeof(*w->nearest_x));
 w->velocity_gradient=calloc(c->n,sizeof(*w->velocity_gradient));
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
 return w;
}
void gfs_var_pressure_destroy(GfsVarPressureWorkspace*w){
 if(!w)return;shared_history_free(w->face_history);lf_ragged_native_geometry_free(&w->mesh);free(w->mesh.cell);free(w->mem);
 free(w->near);free(w->touched_cell);free(w->end_drop);free(w->end_side);free(w->mirror);free(w->active);free(w->cx);free(w->px);
 free(w->visc);free(w->dye);free(w->dye_rate);free(w->velocity_gradient);free(w->nearest_x);free(w->row);free(w->column);free(w->coefficient);free(w->jac_diagonal);
 if(w->motion_neighbors){for(int i=0;i<w->c.n;i++)free(w->motion_neighbors[i].edges);free(w->motion_neighbors);}
 free(w->sites);free(w->alias);vp_cylinder_grid_free(&w->cylinder_grid);
 free(w->trow);free(w->tcol);free(w->tcoef);free(w->ns_mem);
#ifdef GFS_VAR_PRESSURE_CUDA
 gfs_vp_cuda_destroy(w->gpu);gfs_vp_box_cuda_destroy(w->box_gpu);
#endif
 free(w->line_end);free(w->line_cuts);free(w);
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
   for(int d=0;d<2;d++){double dv=s[j].v[d]-s[i].v[d];t[2*d]+=z*dv*x;t[2*d+1]+=z*dv*y;}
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
 /* The summation order is deterministic. This O(nfaces) transpose is small
  * beside native tessellation; do not introduce floating atomics/noisy force. */
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;double *b=w->visc[i],gx=0,gy=0,S=0;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;double z=f->area/f->distance;
   double ax=z*(b[0]*f->r[0]+b[1]*f->r[1]),ay=z*(b[1]*f->r[0]+b[2]*f->r[1]);
   double fx=b[3]*ax+b[4]*ay,fy=b[4]*ax+b[5]*ay;
   r[i].force[0]+=fx;r[i].force[1]+=fy;r[j].force[0]-=fx;r[j].force[1]-=fy;
   gx+=ax;gy+=ay;S+=hypot(ax,ay)/sqrt(s[j].m);
  }
  S+=hypot(gx,gy)/sqrt(s[i].m);b[7]=S;b[8]=gx;b[9]=gy;
  /* |G_i v|² <= S_i sum_k |a_ik| sqrt(m_k) |v_k|². */
  double scale=2*s[i].m*nu*S;
  w->visc[i][10]+=scale*hypot(gx,gy)/sqrt(s[i].m);
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;double z=f->area/f->distance;
   double ax=z*(b[0]*f->r[0]+b[1]*f->r[1]),ay=z*(b[1]*f->r[0]+b[2]*f->r[1]);
   w->visc[j][10]+=scale*hypot(ax,ay)/sqrt(s[j].m);
  }
 }
 double bound=0;for(int i=0;i<n;i++)bound=fmax(bound,w->visc[i][10]);
 if(bound>0){double dt=1/bound;a->dt=fmin(a->dt,dt);}
 return 1;
}

#include "vp_re_scalar.inc"

#include "original_wall.inc"
#include "gravity.inc"
#include "face_response.inc"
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
int gfs_var_pressure_evaluate_trial(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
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
   for(int k=0;k<g->faces;k++)if(g->face[k].mirror && g->face[k].j==i && !interval_open(w,g->face+k))g->face[k].j=-1;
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
 if(!isfinite(a.energy)||!(a.dt>0)||!isfinite(a.dt)||fabs(a.power_defect)>2e-9*fmax(a.power_scale,1e-25)){
  a.failure=12;*out=a;return 0;}
 *out=a;return 1;
}
int gfs_var_pressure_evaluate(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*a){return gfs_var_pressure_evaluate_trial(w,s,r,a,0);}

/* Actual interval endpoints and the same nearest-neighbor cap used by the RHS. */
int pv_interval_bounds(GfsVarPressureWorkspace *w, const GfsVarPressureState *s,
                       const double *weights, double *left, double *right) {
 if (!vp_geometry(w,s,weights)) return 0;
 for(int i=0;i<w->c.n;i++){
  GfsFvGeometry *g=&w->mesh.geometry[i];
  if(g->faces!=2) return 0;
  left[i]=s[i].x[0]+g->face[0].centroid[0];
  right[i]=s[i].x[0]+g->face[1].centroid[0];
  if(!(right[i]>left[i])) return 0;
 }
 return 1;
}
double pv_max_absolute_ratio(const GfsVarPressureWorkspace *w,const GfsVarPressureState *s) {
 double ratio=0;
 for(int i=0;i+1<w->c.n;i++){double d=s[i+1].x[0]-s[i].x[0];ratio=fmax(ratio,fabs(s[i+1].W-s[i].W)/(d*d));}
 return ratio;
}

void contact_origin(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){w->contact_base=s;}
unsigned long contact_count(GfsVarPressureWorkspace*w){return w->contact_events;}

#include "endpoint_forest.inc"
void contact_endpoint(GfsVarPressureWorkspace*w,GfsVarPressureState*u){
 if(!w->c.dynamic)return;
 int n=w->c.n;
 long double mean=0,prefix=0,gauge=0;
 for(int i=0;i<n;i++){
  if(i){
   int side=w->end_side[i-1];
   if(side){
    if(w->cut_count)store_line_endpoint(w,side>0?i-1:i,side>0?i:i-1);
    int bond=i-1+abs(side)-2;
    long double d=bond<0 ? 2.L*u[0].x[0] : bond+1>=n ? 2.L*((long double)w->c.L[0]-u[n-1].x[0]) :
                          (long double)u[bond+1].x[0]-u[bond].x[0];
    w->end_drop[i-1]=(side>0?1:-1)*d*((long double)u[i].x[0]-u[i-1].x[0]);
   }
   prefix-=w->end_drop[i-1];
  }
  mean+=prefix;gauge+=u[i].W;
 }
 long double W=(gauge-mean)/n;
 for(int i=0;i<n;i++){
  if(i) W-=w->end_drop[i-1];
  u[i].fraction=u[i].W=(double)W;
 }
 if(w->cut_count)close_line_endpoint(w,u);
}

void wall_values(GfsVarPressureWorkspace*w,double *v){memcpy(v,w->wall_audit,7*sizeof(double));}
