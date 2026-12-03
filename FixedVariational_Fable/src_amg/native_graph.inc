/* GFS_VAR_TRACE_SPLIT (same law in 1D/2D/3D; 2D shared_graph.inc vp_split_coef): the kinematic target separates the pair
 * axis from the tangential offset of the face centroid c = s d n + t. 1 = linear on the axis; 2 = cubic Hermite spline
 * on the segment (linear trace of the nearer generator outside it); the tangential offset keeps the full gradient. */
static int v3_trace_split(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_TRACE_SPLIT");v=e?atoi(e):0;}return v;}
static void v3_split_coef(int mode,const double*n,const double*c,double d,double*aj,double*gi,double*gj){
 const double an=c[0]*n[0]+c[1]*n[1]+c[2]*n[2],sa=an/d,t[3]={c[0]-an*n[0],c[1]-an*n[1],c[2]-an*n[2]};
 if(mode==2&&sa<0){*aj=0;for(int k=0;k<3;k++){gi[k]=c[k];gj[k]=0;}return;}
 if(mode==2&&sa>1){*aj=1;for(int k=0;k<3;k++){gi[k]=0;gj[k]=c[k]-n[k]*d;}return;}
 if(mode==2){const double h00=2*sa*sa*sa-3*sa*sa+1,h01=1-h00,h10=sa*sa*sa-2*sa*sa+sa,h11=sa*sa*sa-sa*sa;
  *aj=h01;for(int k=0;k<3;k++){gi[k]=d*h10*n[k]+h00*t[k];gj[k]=d*h11*n[k]+h01*t[k];}return;}
 *aj=sa;for(int k=0;k<3;k++){gi[k]=(1-sa)*t[k];gj[k]=sa*t[k];}
}
/* Shared Laguerre-face normal motion. One undirected face contributes a
 * symmetric impedance and one pressure-work exchange to both owners. */
#include <mkl.h>
#ifdef GFS_VAR_GPU_PCG
extern void gfs_var_graph_cuda_destroy(void *);
extern int gfs_var_graph_cuda_solve(void **,int,const int*,const int*,const double*,
                                   const double*,const double*,double*,int,int,int*);
#endif
typedef struct {
 int j;
 double k;
} SharedEntry;
typedef struct {
 int i,j;
 const GfsFvNativeFace *f;
 double left_z,right_z;
} SharedEdge;
typedef struct {
 int n,nz,nf,*row,*col,*fixed;
 double *mat,*work,*rhs,*sol,*lower,*upper,*kin,*rate,*lambda,*diag,*trace,*drive;
 double *local_heat;
 double *gdot,*sr,*lam,*load;   /* per edge: d(d^2)/dt, (W_i-W_j)/d^2, ownership multiplier; per cell: slip load */
 int *pair,*pairedge;            /* dominant-pair blocks of the local sweeps (partner cell, its edge; -1 = none) */
 SharedEdge *edge;
 int *frow,*fcol;double *fmat;   /* both triangles row by row, for the parallel residual (2026-12-02) */
 int *ioff,*inc;                 /* edges of every cell in edge order, for the heat gather */
#ifdef GFS_VAR_GPU_PCG
 void *cuda_rows;
 int cuda_success,cuda_rejected;
#endif
} SharedGraph;
void gfs_var_face_horizon(GfsVarPressureWorkspace*w,double h){if(w)w->face_horizon=h;}
static int shared_order(const void *a,const void*b){
 const int i=((const SharedEntry*)a)->j,j=((const SharedEntry*)b)->j;return (i>j)-(i<j);
}
static void shared_free(SharedGraph*g){
#ifdef GFS_VAR_GPU_PCG
 gfs_var_graph_cuda_destroy(g->cuda_rows);g->cuda_rows=NULL;
#endif
 free(g->row);free(g->col);free(g->fixed);free(g->mat);free(g->work);
 free(g->rhs);free(g->sol);free(g->lower);free(g->upper);free(g->kin);
 free(g->rate);free(g->lambda);free(g->diag);free(g->trace);free(g->drive);free(g->edge);free(g->local_heat);free(g->gdot);free(g->sr);free(g->lam);free(g->load);free(g->pair);free(g->pairedge);
 free(g->frow);free(g->fcol);free(g->fmat);free(g->ioff);free(g->inc);g->frow=g->fcol=g->ioff=g->inc=NULL;g->fmat=NULL;
}
static void shared_rate_bounds(double fraction,double cap,double motion,double horizon,
                               double *lower,double *upper){
 *lower=horizon>0?motion-fraction*cap/horizon:(fraction==0?motion:-HUGE_VAL);
 *upper=horizon>0?motion+(1-fraction)*cap/horizon:(fraction==1?motion:HUGE_VAL);
}
/* GFS_VAR_METRIC_SPLIT=2 (same law as 2D shared_graph.inc, 2026-11-29; local closure only): the fit metric K is
 * the complete single matrix of the default; the slip matrix S (v3_metric_pass == 2) is the same without the
 * d/chord factor, so that the pressure jump of a face drives it at the acoustic contact speed whatever the pair
 * distance (as in 1D, where the factor is absent). */
static int v3_metric_split(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_METRIC_SPLIT");v=e&&atoi(e)==2;}return v;}
static int v3_metric_pass=0;
/* Patch instance of the local ticks: rows [v3_nfree, n) are prescribed sites; their weight rates are given
 * (v3_tail[0] kinematic part, v3_tail[1] slip of the graph in use) and are not relaxed. v3_nfree = 0: every row free. */
static int v3_nfree=0;static const double *v3_tail[2]={NULL,NULL};
static int shared_inc3(SharedGraph*g);
static int shared_make(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
                       FaceShapeCell*c,SharedGraph*g){
 int n=w->c.n,ne=w->row[n];g->n=n;
 free(g->frow);free(g->fcol);free(g->fmat);free(g->ioff);free(g->inc);g->frow=g->fcol=g->ioff=g->inc=NULL;g->fmat=NULL;
 #define SH_ALLOC(p,num) g->p=calloc((size_t)(num),sizeof(*g->p));if(!g->p)return 0
 SH_ALLOC(row,n+1);SH_ALLOC(col,ne+n);SH_ALLOC(mat,ne+n);SH_ALLOC(work,ne+n);
 SH_ALLOC(fixed,n);SH_ALLOC(rhs,2*n);SH_ALLOC(sol,2*n);SH_ALLOC(lower,n);SH_ALLOC(upper,n);
 SH_ALLOC(kin,n);SH_ALLOC(rate,n);SH_ALLOC(lambda,n);SH_ALLOC(diag,n);SH_ALLOC(trace,n);
 SH_ALLOC(drive,n);SH_ALLOC(edge,ne);SH_ALLOC(local_heat,n);
 SH_ALLOC(gdot,ne+1);SH_ALLOC(sr,ne+1);SH_ALLOC(lam,ne+1);SH_ALLOC(load,n);SH_ALLOC(pair,n);SH_ALLOC(pairedge,n);
 #undef SH_ALLOC
 double h=w->face_horizon;
 /* chord sums of GFS_VAR_VOLUME_MATCH=2, one per (cell, face), computed in parallel */
 double *chord_hp=NULL;long *chord_off=NULL;
 {const char*e=getenv("GFS_VAR_VOLUME_MATCH");
  if(e&&atoi(e)==2&&v3_metric_pass!=2){
   chord_off=malloc((size_t)(n+1)*sizeof(*chord_off));if(!chord_off)return 0;
   chord_off[0]=0;for(int i=0;i<n;i++)chord_off[i+1]=chord_off[i]+w->mesh.geometry[i].faces;
   chord_hp=malloc((size_t)(chord_off[n]+1)*sizeof(*chord_hp));if(!chord_hp){free(chord_off);return 0;}
   /* own[i,k] = sum_q A_q |n_q.n_k| over the faces of cell i (symmetric in k,q: one product per pair);
    * the pair needs it for both cells along the same normal, i.e. the neighbour's value on its face back to i. */
   double *own=malloc((size_t)(chord_off[n]+1)*sizeof(*own));if(!own){free(chord_hp);free(chord_off);return 0;}
   #pragma omp parallel for schedule(dynamic,256)
   for(int i=0;i<n;i++){
    const GfsFvGeometry*geom=w->mesh.geometry+i;double *o=own+chord_off[i];
    for(int k=0;k<geom->faces;k++)o[k]=geom->face[k].area;
    for(int k=0;k<geom->faces;k++){
     const double*nk=geom->face[k].normal;const double Ak=geom->face[k].area;
     for(int q=k+1;q<geom->faces;q++){
      const double*nq=geom->face[q].normal;const double c=fabs(nq[0]*nk[0]+nq[1]*nk[1]+nq[2]*nk[2]);
      o[k]+=geom->face[q].area*c;o[q]+=Ak*c;
     }
    }
   }
   #pragma omp parallel for schedule(dynamic,256)
   for(int i=0;i<n;i++){
    const GfsFvGeometry*geom=w->mesh.geometry+i;
    for(int k=0;k<geom->faces;k++){
     const GfsFvNativeFace*f=geom->face+k;int j=f->j;double hp=0;
     if(j>i&&j<n){
      const GfsFvGeometry*gj=w->mesh.geometry+j;double si=own[chord_off[i]+k],sj=-1;
      for(int q=0;q<gj->faces;q++){
       const GfsFvNativeFace*b=gj->face+q;
       if(b->j==i&&fabs(b->r[0]+f->r[0])+fabs(b->r[1]+f->r[1])+fabs(b->r[2]+f->r[2])<=1e-9*f->distance){sj=own[chord_off[j]+q];break;}
      }
      if(sj<0){sj=0;for(int q=0;q<gj->faces;q++){const double*nq=gj->face[q].normal;sj+=gj->face[q].area*fabs(nq[0]*f->normal[0]+nq[1]*f->normal[1]+nq[2]*f->normal[2]);}}
      if(si>0&&sj>0)hp=s[i].V/si+s[j].V/sj;
     }
     chord_hp[chord_off[i]+k]=hp;
    }
   }
   free(own);
  }}
 /* Face coefficients in parallel; the accumulation below keeps its serial order. */
 (void)v3_shock_impedance();(void)v3_weight_pair_impedance();
 long *asm_off=malloc((size_t)(n+1)*sizeof(*asm_off));
 if(!asm_off){free(chord_hp);free(chord_off);return 0;}
 asm_off[0]=0;for(int i=0;i<n;i++)asm_off[i+1]=asm_off[i]+w->mesh.geometry[i].faces;
 double *asm_v=malloc((size_t)(4*asm_off[n]+4)*sizeof(*asm_v));int asm_bad=0;
 if(!asm_v){free(asm_off);free(chord_hp);free(chord_off);return 0;}
 #pragma omp parallel for schedule(dynamic,256) reduction(|:asm_bad)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<=i)continue;
   if(j>=n){asm_bad=1;continue;}
   /* GFS_VAR_VOLUME_MATCH=1 (same law as 2D shared_graph.inc, h=V^(1/3)): face impedance * d/h_pair. */
   static int volume_match=-1;if(volume_match<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH");volume_match=e?atoi(e):0;}
   /* GFS_VAR_WEIGHT_IMPEDANCE_FACTOR (DIAGNOSTIC, uniform factor) and GFS_VAR_VOLUME_MATCH=2 (d over
    * the mean chord of the two cells along the face normal, l(n) = V / (1/2 sum_f' A_f' |n_f'.n|)):
    * same switches as the 2D shared_graph.inc. */
   static double wif=-1;if(wif<0){const char*e=getenv("GFS_VAR_WEIGHT_IMPEDANCE_FACTOR");wif=e?atof(e):1;if(!(wif>0))wif=1;}
   double hp=.5*(cbrt(s[i].V)+cbrt(s[j].V));
   if(volume_match==2&&chord_hp&&chord_hp[chord_off[i]+k]>0)hp=chord_hp[chord_off[i]+k];
   const double vm=wif*(volume_match&&v3_metric_pass!=2?f->distance/hp:1);
   /* GFS_VAR_WEIGHT_SHOCK_IMPEDANCE (same law as 2D shared_graph.inc): wave mass flux of the total
    * face pressure p* = pbar + q into each cell, in units of rho*c; =2 without q. */
   double fi=1,fj=1;
   if(v3_shock_impedance()){
    double pi=s[i].P,pj=s[j].P;
    for(int t=0;t<3;t++){pi+=c[i].gradp[t]*(f->centroid[t]-geom->centroid[t]);
     pj+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);}
    const double q=v3_shock_impedance()==1&&v3_faceq?v3_faceq[v3_faceq_off[i]+k]:0,ps=.5*(pi+pj)+q;
    fi=v3_wave_impedance(w->c.gamma,ps,pi);fj=v3_wave_impedance(w->c.gamma,ps,pj);
   }
   double zi=vm*fi*sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V);
   double zj=vm*fj*sqrt(w->c.gamma*s[j].P*s[j].m/s[j].V);
   if(v3_weight_pair_impedance()){
    const double ri=s[i].m/s[i].V,rj=s[j].m/s[j].V;double Zi,Zj;
    v3_pair_Z(v3_facedelta?v3_facedelta[v3_faceq_off[i]+k]:0,w->c.gamma,ri,rj,sqrt(w->c.gamma*s[i].P/ri),sqrt(w->c.gamma*s[j].P/rj),&Zi,&Zj);
    zi=vm*Zi;zj=vm*Zj;
   }
   /* GFS_VAR_KIN_GEOM=1 (same law as 2D shared_graph.inc, compiled default since 2026-12-01 via the defaults table, =0 restores the impedance-weighted fit; tested 2026-11-30): the metric of the kinematic fit is
    * geometric, A d/lbar without the impedances; the slip matrix (v3_metric_pass == 2) keeps the impedances. */
   {static int kg=-1;if(kg<0){const char*e=getenv("GFS_VAR_KIN_GEOM");kg=e?atoi(e):0;}
    if(kg==1&&v3_metric_pass!=2){zi=vm;zj=vm;}}
   /* GFS_VAR_OWNERSHIP_BARRIER=1 (same law as 2D shared_graph.inc, experiment 2026-11-27): the face cannot be
    * displaced beyond either generator, s = (W_i - W_j)/d^2 in (-1,1); its impedance is divided by 1 - s^2. */
   if(v3_ownership_barrier()&&!f->mirror){   /* one-sided, as in 1D/2D */
    const double sr=(s[i].W-s[j].W)/(f->distance*f->distance);
    double jump=s[i].P-s[j].P;
    for(int t=0;t<3;t++)jump+=c[i].gradp[t]*(f->centroid[t]-geom->centroid[t])-c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
    if(sr*jump>0){const double room=fmax(1-sr*sr,1e-6);zi/=room;zj/=room;}
   }
   const double Z=f->area*(zi+zj),inv=0.5/f->distance,K=Z*inv*inv;
   if(!(K>0&&isfinite(K))){asm_bad=1;continue;}
   double target=0,sweep=0;
   if(v3_trace_split()){      /* same law as 2D vp_split_coef (absolute frame here) */
    double aj,gi[3],gj[3];v3_split_coef(v3_trace_split(),f->normal,f->centroid,f->distance,&aj,gi,gj);
    for(int a=0;a<3;a++){
     double vl=(1-aj)*s[i].v[a],vr=aj*vp_sign(f->mirror,a)*s[j].v[a];
     for(int d=0;d<3;d++){vl+=c[i].gradv[a][d]*gi[d];vr+=vp_sign(f->mirror,a)*vp_sign(f->mirror,d)*c[j].gradv[a][d]*gj[d];}
     target+=f->normal[a]*(vl+vr);
     sweep+=(f->centroid[a]*s[i].v[a]+(f->r[a]-f->centroid[a])*vp_sign(f->mirror,a)*s[j].v[a])/f->distance;
    }
   }else
   for(int a=0;a<(int)(sizeof(s[i].v)/sizeof(s[i].v[0]));a++){
    double vl=s[i].v[a],vr=vp_sign(f->mirror,a)*s[j].v[a];
#ifdef GFS_SHARED_RELATIVE_FRAME
    vr-=vl;vl=0;
#endif
    for(int d=0;d<(int)(sizeof(s[i].v)/sizeof(s[i].v[0]));d++){
     vl+=c[i].gradv[a][d]*f->centroid[d];
     vr+=vp_sign(f->mirror,a)*vp_sign(f->mirror,d)*c[j].gradv[a][d]*(f->centroid[d]-f->r[d]);
    }
    target+=.5*f->normal[a]*(vl+vr);
#ifdef GFS_SHARED_RELATIVE_FRAME
    sweep+=(f->r[a]-f->centroid[a])*(vp_sign(f->mirror,a)*s[j].v[a]-s[i].v[a])/f->distance;
#else
    sweep+=(f->centroid[a]*s[i].v[a]+(f->r[a]-f->centroid[a])*vp_sign(f->mirror,a)*s[j].v[a])/f->distance;
#endif
   }
   double *o=asm_v+4*(asm_off[i]+k);o[0]=zi;o[1]=zj;o[2]=K;o[3]=Z*inv*(target-sweep);
  }
 }
 if(asm_bad){free(asm_v);free(asm_off);free(chord_hp);free(chord_off);return 0;}
 /* 2026-12-02: rows, edges and per-cell sums in parallel; each sum is formed in the serial edge order (bitwise the
  * serial loop below, which is kept for small meshes) */
 int *ecnt=n>2048?malloc((size_t)(n+1)*sizeof(int)):NULL,*ucnt=ecnt?malloc((size_t)(n+1)*sizeof(int)):NULL;
 SharedEntry *ent=ucnt?malloc((size_t)(asm_off[n]+1)*sizeof(SharedEntry)):NULL;long*eslot=NULL;
 if(ent){
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++){
   const GfsFvGeometry*geom=w->mesh.geometry+i;SharedEntry*e=ent+asm_off[i];int cnt=0;
   for(int k=0;k<geom->faces;k++){const int j=geom->face[k].j;if(j<=i)continue;e[cnt++]=(SharedEntry){j,asm_v[4*(asm_off[i]+k)+2]};}
   ecnt[i]=cnt;
   qsort(e,cnt,sizeof(*e),shared_order);
   int u=0;for(int k=0;k<cnt;k++)if(!(k&&e[k].j==e[k-1].j))u++;
   ucnt[i]=u;
  }
  int*eoff=malloc((size_t)(n+1)*sizeof(int));eslot=malloc((size_t)(ne+1)*sizeof(long));
  if(!eoff||!eslot){free(eoff);free(eslot);free(ent);free(ucnt);free(ecnt);free(asm_v);free(asm_off);free(chord_hp);free(chord_off);return 0;}
  eoff[0]=g->nf;{int z=g->nz;for(int i=0;i<n;i++){g->row[i]=z;z+=1+ucnt[i];eoff[i+1]=eoff[i]+ecnt[i];}g->nz=z;}
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++){
   c[i].cap_motion=0;g->lower[i]=-INFINITY;g->upper[i]=INFINITY;
   const GfsFvGeometry*geom=w->mesh.geometry+i;int ed=eoff[i];
   for(int k=0;k<geom->faces;k++){
    const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<=i)continue;
    const double *o=asm_v+4*(asm_off[i]+k);const double zi=o[0],zj=o[1];
    {double gd=0;for(int a=0;a<3;a++)gd+=2*f->r[a]*(vp_sign(f->mirror,a)*s[j].v[a]-s[i].v[a]);
     g->gdot[ed]=gd;g->sr[ed]=f->mirror?0:(s[i].W-s[j].W)/(f->distance*f->distance);}
    g->edge[ed]=(SharedEdge){i,j,f,zi,zj};eslot[ed]=asm_off[i]+k;ed++;
   }
   int z=g->row[i];g->col[z++]=i;const SharedEntry*e=ent+asm_off[i];
   for(int k=0;k<ecnt[i];k++){
    if(k&&e[k].j==e[k-1].j)g->mat[z-1]-=e[k].k;
    else{g->mat[z]=-e[k].k;g->col[z++]=e[k].j;}
   }
  }
  g->nf=eoff[n];
  free(eoff);free(ent);free(ucnt);free(ecnt);ent=NULL;
  if(!shared_inc3(g)){free(eslot);free(asm_v);free(asm_off);free(chord_hp);free(chord_off);return 0;}
  #pragma omp parallel for schedule(static)
  for(int t=0;t<n;t++)for(int q=g->ioff[t];q<g->ioff[t+1];q++){
   const int k=g->inc[q]>>1;const double*o=asm_v+4*eslot[k];const double K=o[2],projected=o[3];
   g->diag[t]+=K;
   if(g->inc[q]&1)g->trace[t]-=projected;else g->trace[t]+=projected;
  }
  free(eslot);
 }else{
 free(ent);free(ucnt);free(ecnt);
 for(int i=0;i<n;i++){
  c[i].cap_motion=0;g->lower[i]=-INFINITY;g->upper[i]=INFINITY;
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  SharedEntry entry[geom->faces+1];int cnt=0;
  g->row[i]=g->nz;g->col[g->nz++]=i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<=i)continue;
   if(j>=n){free(chord_hp);free(chord_off);return 0;}
   const double *o=asm_v+4*(asm_off[i]+k);const double zi=o[0],zj=o[1],K=o[2];
   {double gd=0;for(int a=0;a<3;a++)gd+=2*f->r[a]*(vp_sign(f->mirror,a)*s[j].v[a]-s[i].v[a]);
    g->gdot[g->nf]=gd;g->sr[g->nf]=f->mirror?0:(s[i].W-s[j].W)/(f->distance*f->distance);}
   g->edge[g->nf++]=(SharedEdge){i,j,f,zi,zj};entry[cnt++]=(SharedEntry){j,K};
   g->diag[i]+=K;g->diag[j]+=K;
   double projected=o[3];g->trace[i]+=projected;g->trace[j]-=projected;
  }
  qsort(entry,cnt,sizeof(*entry),shared_order);
  for(int k=0;k<cnt;k++){
   if(k&&entry[k].j==entry[k-1].j)g->mat[g->nz-1]-=entry[k].k;
   else{g->mat[g->nz]=-entry[k].k;g->col[g->nz++]=entry[k].j;}
  }
 }
 }
 g->row[n]=g->nz;
 for(int i=0;i<n;i++){
  if(v3_nfree&&i>=v3_nfree&&!(g->diag[i]>0))g->diag[i]=1;      /* a site without a face to a cell of the patch */
  if(!(g->diag[i]>0)){free(asm_v);free(asm_off);free(chord_hp);free(chord_off);return 0;}
  g->mat[g->row[i]]=g->diag[i];g->drive[i]=g->trace[i]+c[i].drive;
 }
 /* Fixed-weight variational (LAG3D_VAR_FIXED_WEIGHT=1): the weights are constant labels.
  * Removing both loads gives rate = kin = 0, so no weight motion, no weight heat and no
  * ownership contact; the forces assembled before this call are the configuration
  * derivative of the cell volumes at the stored weights. */
 {static int fixed_weight=-1;
  if(fixed_weight<0){const char*e=getenv("LAG3D_VAR_FIXED_WEIGHT");fixed_weight=e&&!strcmp(e,"1");
   if(fixed_weight)fprintf(stderr,"[var3d] LAG3D_VAR_FIXED_WEIGHT=1: weight loads removed\n");}
  if(fixed_weight){memset(g->trace,0,(size_t)n*sizeof(*g->trace));memset(g->drive,0,(size_t)n*sizeof(*g->drive));}}
 free(asm_v);free(asm_off);free(chord_hp);free(chord_off);
 return 1;
}
static void shared_L(const SharedGraph*g,const double*x,double*y){
 memset(y,0,(size_t)g->n*sizeof(*y));
 for(int i=0;i<g->n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){
  int j=g->col[k];double a=(-g->mat[k])*(x[i]-x[j]);y[i]+=a;y[j]-=a;
 }
}
#include "gfs_variational_graph_pcg.inc"
typedef struct {
 void *pt[64];MKL_INT ip[64],kind,n,maxf,mnum,msg,initialized;
 int try_iterative,profile,iterations,fallbacks,solves,warm_guess,free_guess_valid;
 double solver_seconds,verified_residual;
} SharedFactor;
static int shared_pardiso(SharedFactor*p,SharedGraph*g,int phase,int nrhs){
 MKL_INT op=phase,nr=nrhs,err=0,perm=0;
 pardiso(p->pt,&p->maxf,&p->mnum,&p->kind,&op,&p->n,g->work,g->row,g->col,&perm,&nr,p->ip,&p->msg,g->rhs,g->sol,&err);
 if(err)fprintf(stderr,"[SHARED_FACTOR] phase=%d error=%d\n",phase,(int)err);
 return err==0;
}
/* The same matrix factor handles kinematic motion and total motion. The
 * arbitrary constant of the unconstrained graph is removed afterwards. */
static int shared_solve(SharedGraph*g,SharedFactor*p,int free_graph){
 const int n=g->n,nrhs=free_graph?2:1;
 memcpy(g->rhs,g->drive,n*sizeof(double));
 if(free_graph)memcpy(g->rhs+n,g->trace,n*sizeof(double));
 for(int i=0;i<n;i++){
  int bi=g->fixed[i];double xi=bi<0?g->lower[i]:(bi==1?g->upper[i]:0);
  for(int k=g->row[i];k<g->row[i+1];k++){
   int j=g->col[k],bj=g->fixed[j];double v=g->mat[k];
   if(i==j){g->work[k]=v;continue;}
   g->work[k]=bi||bj?0:v;
   if(!bi&&bj)g->rhs[i]-=v*(bj<0?g->lower[j]:(bj==1?g->upper[j]:0));
   if(bi&&!bj)g->rhs[j]-=v*xi;
  }
 }
 for(int i=0;i<n;i++)if(g->fixed[i]){
  int bi=g->fixed[i];g->rhs[i]=g->diag[i]*(bi<0?g->lower[i]:(bi==1?g->upper[i]:0));
  if(free_graph)g->rhs[n+i]=0;
 }
 const double started=p->profile?dsecnd():0;
 ++p->solves;
 if(p->try_iterative){
  int guess=p->warm_guess && (!free_graph || p->free_guess_valid);
  if(guess){
   /* Retain the last solution on free rows and impose the new Dirichlet
    * values exactly. PCG verifies its residual on the current matrix. */
   for(int i=0;i<n;i++)if(g->fixed[i]){
    g->sol[i]=g->rhs[i]/g->diag[i];
    if(free_graph)g->sol[n+i]=0;
   }
  }
  if(shared_pcg_initial(g,nrhs,&p->iterations,&p->verified_residual,guess)){
   if(p->profile)p->solver_seconds+=dsecnd()-started;
   return 1;
  }
  ++p->fallbacks;
 }
 if(!p->initialized){
  p->kind=2;p->maxf=p->mnum=1;p->n=n;pardisoinit(p->pt,&p->kind,p->ip);
  p->ip[34]=1;p->ip[7]=2;p->initialized=1;
  if(!shared_pardiso(p,g,11,nrhs))return 0;
 }
 int ok=shared_pardiso(p,g,22,nrhs)&&shared_pardiso(p,g,33,nrhs);
 if(p->profile)p->solver_seconds+=dsecnd()-started;
 return ok;
}
/* The unconstrained problem is independent of both the cap horizon and the
 * active set. Compare every matrix and load entry before reusing its solution.
 * Per-workspace ownership also keeps distinct simulations independent. */
typedef struct FaceSolveHistory {
 int n,nz,capacity,valid;
 int *row,*col,*mask[2];
 double *mat,*loads,*free_solution;
} FaceSolveHistory;
static void shared_history_free(FaceSolveHistory *h){
 if(!h)return;
 free(h->row);free(h->col);free(h->mat);free(h->loads);free(h->free_solution);
 free(h->mask[0]);free(h->mask[1]);free(h);
}
static FaceSolveHistory *shared_history(GfsVarPressureWorkspace *w, const SharedGraph *g){
 int n=g->n;
 FaceSolveHistory *h=w->face_history;
 if(h && h->capacity>=g->nz && h->n==n)return h;
 shared_history_free(h);w->face_history=NULL;
 h=calloc(1,sizeof(*h));
 if(!h)return NULL;
 h->n=n;h->capacity=g->nz+g->nz/8+1;
 h->row=malloc((n+1)*sizeof(int));h->col=malloc(h->capacity*sizeof(int));
 h->mat=malloc(h->capacity*sizeof(double));h->loads=malloc(2*(size_t)n*sizeof(double));
 h->free_solution=malloc(2*(size_t)n*sizeof(double));
 h->mask[0]=calloc(n,sizeof(int));h->mask[1]=calloc(n,sizeof(int));
 if(!h->row||!h->col||!h->mat||!h->loads||!h->free_solution||!h->mask[0]||!h->mask[1]){
  shared_history_free(h);return NULL;
 }
 return w->face_history=h;
}
static int shared_free_motion(SharedGraph *g, SharedFactor *factor, FaceSolveHistory *h,int *count){
 int n=g->n,nz=g->nz;
 if(h && h->valid && h->nz==nz && !memcmp(h->row,g->row,(n+1)*sizeof(int)) &&
    !memcmp(h->col,g->col,nz*sizeof(int)) && !memcmp(h->mat,g->mat,nz*sizeof(double)) &&
    !memcmp(h->loads,g->drive,n*sizeof(double)) && !memcmp(h->loads+n,g->trace,n*sizeof(double))){
  memcpy(g->sol,h->free_solution,2*(size_t)n*sizeof(double));
  return 1;
 }
 factor->free_guess_valid=factor->warm_guess && h && h->valid;
 if(factor->free_guess_valid)memcpy(g->sol,h->free_solution,2*(size_t)n*sizeof(double));
 g->fixed[0]=2;
 int ok=shared_solve(g,factor,1);
 g->fixed[0]=0;
 if(!ok)return 0;
 (*count)++;
 if(h){
  memcpy(h->row,g->row,(n+1)*sizeof(int));memcpy(h->col,g->col,nz*sizeof(int));
  memcpy(h->mat,g->mat,nz*sizeof(double));memcpy(h->loads,g->drive,n*sizeof(double));
  memcpy(h->loads+n,g->trace,n*sizeof(double));memcpy(h->free_solution,g->sol,2*(size_t)n*sizeof(double));
  h->nz=nz;h->valid=1;
 }
 return 1;
}
static double shared_tol(double x,double y){
 return 256*DBL_EPSILON*fmax(1e-24,fmax(fabs(x),fabs(y)));
}
/* GFS_VAR_BOUND_COUPLED=1: step bound of the coupled (dynamic-weight) system instead of the fixed-weight
 * Hessian row. With V_dot = C[target + rho] v, rho_f = (D w_kin)_f - t_f the part of the bisector sweep the
 * weights do not absorb, and the force its transpose, the oscillation operator is m^-1 G^T Gamma G with
 * G = C T_u + C d(rho)/dv. For the one-sweep closure (w_i = sum_{g in i} K_g d_g t_g / diag_i):
 *   rho_f = -(1 - phi_f) t_f + [sum_{g in i, g!=f} K_g d_g t_g/diag_i - sum_{g in j, g!=f} K_g d_g t_g/diag_j]/(2 d_f),
 *   phi_f = K_f (1/diag_i + 1/diag_j)/2,  |dt_g/dv| = L_g = |n/2 - c/d| (offset of the face centroid from the
 *   pair midpoint over d) for both cells of g; C T_u gives A_f/2 for the neighbour across f.
 * The same Gershgorin form as the fixed-weight bound is evaluated with these entries; a regular mesh
 * (L = 0) leaves the acoustic part only. Result om2[i] (rad^2/s^2), used by gfs_variational3d_evolve.inc (3D copy of the 2D src2d/lib2d/src/fraction.inc). */
static int v3_bound_coupled(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_BOUND_COUPLED");v=e&&!strcmp(e,"1");}return v;}
static double *v3_coupled_om2=NULL;static int v3_coupled_n=0;
static int coupled_frequency(GfsVarPressureWorkspace *w,const GfsVarPressureState *s,const SharedGraph *g){
    const int n=g->n,nf=g->nf;
    if(v3_coupled_n<n){free(v3_coupled_om2);v3_coupled_om2=malloc((size_t)n*sizeof(double));v3_coupled_n=v3_coupled_om2?n:0;if(!v3_coupled_om2)return 0;}
    int *start=calloc((size_t)n+2,sizeof(int)),*inc=malloc((size_t)(2*nf+1)*sizeof(int)),*ei=malloc((size_t)(2*nf+2)*sizeof(int));
    /* per edge: Kd = K d, L = |lam|, lam = n/2 - c/d (outward normal and centroid of either cell give the same vector),
     * half area A/2 and A/(2d); per cell: 1/sqrt(m), 1/diag */
    double *E=malloc((size_t)(7*nf+7)*sizeof(double)),*im=malloc((size_t)(2*n+2)*sizeof(double));
    if(!start||!inc||!ei||!E||!im){free(start);free(inc);free(ei);free(E);free(im);return 0;}
    #pragma omp parallel for schedule(static) if(n>1024)
    for(int i=0;i<n;i++){im[2*i]=1/sqrt(s[i].m);im[2*i+1]=1/g->diag[i];v3_coupled_om2[i]=0;}
    #pragma omp parallel for schedule(static) if(nf>4096)
    for(int e=0;e<nf;e++){
        const SharedEdge*ed=g->edge+e;const GfsFvNativeFace*f=ed->f;const double d=f->distance;double *x=E+7*e,q=0;
        x[0]=f->area*(ed->left_z+ed->right_z)/(4*d);                       /* K d */
        double ai=.5;if(v3_trace_split()){double aj,gi[3],gj[3];v3_split_coef(v3_trace_split(),f->normal,f->centroid,d,&aj,gi,gj);ai=1-aj;}
        for(int t=0;t<3;t++){x[2+t]=ai*f->normal[t]-f->centroid[t]/d;q+=x[2+t]*x[2+t];}
        x[1]=sqrt(q);x[5]=.5*f->area;x[6]=f->area/(2*d);ei[2*e]=ed->i;ei[2*e+1]=ed->j;
    }
    for(int e=0;e<nf;e++){start[ei[2*e]+2]++;start[ei[2*e+1]+2]++;}
    for(int i=0;i<n;i++)start[i+2]+=start[i+1];
    for(int e=0;e<nf;e++){inc[start[ei[2*e]+1]++]=e;inc[start[ei[2*e+1]+1]++]=e;}
    const double gamma=w->c.gamma;
    /* FACTORED FORM of the row sums below (same sums, O(faces) per cell instead of O(faces^2)): the inner loop over the
     * faces g of a neighbour o is a sum over ALL faces of o minus the face e shared with k, so it needs only two
     * per-cell totals, VL_o = sum_g Kd_g lam_g and S_o = sum_g Kd_g |lam_g| / sqrt(m_other). The scatter to the second
     * ring is gathered through B_o = sum_k G_k R_k |cf_ke|. Valid when no two cells share more than one face (then
     * g != e implies q != k); otherwise, or with LAG3D_COUPLED_REF=1, the direct double loop below is used. */
    static int refmode=-1;if(refmode<0){const char*e_=getenv("LAG3D_COUPLED_REF");refmode=e_?atoi(e_):0;}
    int dup=0;
    #pragma omp parallel if(n>1024)
    {
        int *stamp=malloc((size_t)(n+1)*sizeof(int));
        if(stamp){for(int i=0;i<n;i++)stamp[i]=-1;
            #pragma omp for schedule(static) reduction(|:dup)
            for(int k=0;k<n;k++)for(int a_=start[k];a_<start[k+1];a_++){const int e=inc[a_],o=ei[2*e]==k?ei[2*e+1]:ei[2*e];if(stamp[o]==k||o==k)dup|=1;stamp[o]=k;}
        }else{
            #pragma omp atomic write
            dup=1;
        }
        free(stamp);
    }
    if(!dup&&refmode!=1){
        double *C=malloc((size_t)(6*n+6)*sizeof(double)),*nbm=malloc((size_t)(2*nf+2)*sizeof(double));
        if(!C||!nbm){free(C);free(nbm);free(start);free(inc);free(ei);free(E);free(im);return 0;}
        /* C[6k..]: VL (3), S, G R, |self| */
        #pragma omp parallel for schedule(static) if(n>1024)
        for(int o=0;o<n;o++){
            double v0=0,v1=0,v2=0,S=0;
            for(int b=start[o];b<start[o+1];b++){const int ge=inc[b];const double *y=E+7*ge;const int q=ei[2*ge]==o?ei[2*ge+1]:ei[2*ge];
                v0+=y[0]*y[2];v1+=y[0]*y[3];v2+=y[0]*y[4];S+=y[0]*y[1]*im[2*q];}
            C[6*o]=v0;C[6*o+1]=v1;C[6*o+2]=v2;C[6*o+3]=S;
        }
        #pragma omp parallel for schedule(static) if(n>1024)
        for(int k=0;k<n;k++){
            double hk=0;for(int a_=start[k];a_<start[k+1];a_++)hk+=E[7*inc[a_]+6];
            const double idk=im[2*k+1];double Rk=0,self[3]={0,0,0};
            for(int a_=start[k];a_<start[k+1];a_++){
                const int e=inc[a_];const double *x=E+7*e;const GfsFvNativeFace*f=g->edge[e].f;
                const int first=ei[2*e]==k,o=first?ei[2*e+1]:ei[2*e];const double sg=first?1.:-1.,ido=im[2*o+1];
                const double coef=-2*x[5]+hk*x[0]*idk+x[6]*x[0]*ido,cf=-x[6]*ido;const double *Co=C+6*o;
                double q2=0;
                for(int t=0;t<3;t++){const double ac=x[5]*sg*f->normal[t],cl=coef*x[2+t];self[t]+=ac+cl;
                    const double nb=ac-cl+cf*(Co[t]-x[0]*x[2+t]);q2+=nb*nb;}
                const double c_=sqrt(q2);nbm[2*e+(first?0:1)]=c_;
                Rk+=c_*im[2*o]+fabs(cf)*(Co[3]-x[0]*x[1]*im[2*k]);
            }
            const double c_=sqrt(self[0]*self[0]+self[1]*self[1]+self[2]*self[2]);Rk+=c_*im[2*k];
            C[6*k+4]=gamma*s[k].P/s[k].V*Rk;C[6*k+5]=c_;
        }
        double *Bt=malloc((size_t)(n+1)*sizeof(double));
        if(!Bt){free(C);free(nbm);free(start);free(inc);free(ei);free(E);free(im);return 0;}
        #pragma omp parallel for schedule(static) if(n>1024)
        for(int o=0;o<n;o++){double B_=0;
            for(int b=start[o];b<start[o+1];b++){const int e=inc[b],k=ei[2*e]==o?ei[2*e+1]:ei[2*e];B_+=E[7*e+6]*C[6*k+4];}
            Bt[o]=B_;}
        #pragma omp parallel for schedule(static) if(n>1024)
        for(int q=0;q<n;q++){
            const double GRq=C[6*q+4];double om=GRq*C[6*q+5];
            for(int a_=start[q];a_<start[q+1];a_++){
                const int ge=inc[a_];const double *y=E+7*ge;const int first=ei[2*ge]==q,o=first?ei[2*ge+1]:ei[2*ge];const double ido=im[2*o+1];
                const double Bo=Bt[o]-y[6]*GRq;                 /* sum over the faces of o other than ge: G_k R_k |cf_ke| diag_o */
                om+=C[6*o+4]*nbm[2*ge+(first?1:0)]+y[0]*y[1]*ido*Bo;
            }
            v3_coupled_om2[q]=om*im[2*q];
        }
        free(C);free(nbm);free(Bt);
        if(refmode!=2){free(start);free(inc);free(ei);free(E);free(im);return 1;}
    }
    double *chk=NULL;                                          /* LAG3D_COUPLED_REF=2: compare the factored form with the double loop */
    if(!dup&&refmode==2){chk=malloc((size_t)(n+1)*sizeof(double));if(chk)for(int i=0;i<n;i++){chk[i]=v3_coupled_om2[i];v3_coupled_om2[i]=0;}}
    /* Signed coefficient of each t_g in the residual volume rate of cell k (one-sweep closure,
     * w_i = sum_{g in i} K_g d_g t_g / diag_i with t_g outward from i):
     *   own face g=(k,o):        -A_g + h_k K_g d_g/diag_k + (A_g/2) K_g/diag_o,   h_k = sum_e A_e/(2 d_e)
     *   face g' of neighbour o:  -(A_e/(2 d_e)) K_g' d_g'/diag_o                  (e = face between k and o)
     * The entries for generator k and for each neighbour o are summed as vectors with the acoustic part
     * A_e n_e/2 (the own-cell compensation is a cancellation, not a sum of magnitudes); generators two
     * rings away enter by magnitude. */
    #pragma omp parallel if(n>1024)
    {
        int cap=0,*bl=NULL;double *bc=NULL;
        #pragma omp for schedule(dynamic,256)
        for(int k=0;k<n;k++){
            int need=1,cnt=0;double hk=0;
            for(int a=start[k];a<start[k+1];a++){const int e=inc[a],o=ei[2*e]==k?ei[2*e+1]:ei[2*e];need+=1+start[o+1]-start[o];hk+=E[7*e+6];}
            if(need>cap){cap=2*need+64;bl=realloc(bl,(size_t)cap*sizeof(int));bc=realloc(bc,(size_t)cap*sizeof(double));}
            const double Gk=gamma*s[k].P/s[k].V,idk=im[2*k+1];double Rk=0,self[3]={0,0,0};
            for(int a=start[k];a<start[k+1];a++){
                const int e=inc[a];const double *x=E+7*e;const GfsFvNativeFace*f=g->edge[e].f;
                const int first=ei[2*e]==k,o=first?ei[2*e+1]:ei[2*e];const double sg=first?1.:-1.,ido=im[2*o+1];
                /* K_e = Kd/d; own coefficient -A + h_k Kd/diag_k + (A/2)(Kd/d)/diag_o, with A/2 = x[5], A/(2d) = x[6] */
                const double coef=-2*x[5]+hk*x[0]*idk+x[6]*x[0]*ido,cf=-x[6]*ido;
                double nb[3];
                for(int t=0;t<3;t++){const double ac=x[5]*sg*f->normal[t],cl=coef*x[2+t];self[t]+=ac+cl;nb[t]=ac-cl;}   /* lam is the same vector seen from either cell (own outward orientation) */
                for(int b=start[o];b<start[o+1];b++){
                    const int ge=inc[b];if(ge==e)continue;
                    const double *y=E+7*ge;const int gfirst=ei[2*ge]==o,q=gfirst?ei[2*ge+1]:ei[2*ge];
                    const double c2=cf*y[0],c2s=c2;
                    nb[0]+=c2s*y[2];nb[1]+=c2s*y[3];nb[2]+=c2s*y[4];
                    if(q==k){self[0]-=c2s*y[2];self[1]-=c2s*y[3];self[2]-=c2s*y[4];}
                    else{const double c_=fabs(c2)*y[1];bl[cnt]=q;bc[cnt]=c_;Rk+=c_*im[2*q];cnt++;}
                }
                {const double c_=sqrt(nb[0]*nb[0]+nb[1]*nb[1]+nb[2]*nb[2]);bl[cnt]=o;bc[cnt]=c_;Rk+=c_*im[2*o];cnt++;}
            }
            {const double c_=sqrt(self[0]*self[0]+self[1]*self[1]+self[2]*self[2]);bl[cnt]=k;bc[cnt]=c_;Rk+=c_*im[2*k];cnt++;}
            const double GR=Gk*Rk;
            for(int q=0;q<cnt;q++){
                const double add=GR*bc[q]*im[2*bl[q]];
                #pragma omp atomic
                v3_coupled_om2[bl[q]]+=add;
            }
        }
        free(bl);free(bc);
    }
    if(chk){double worst=0;for(int i=0;i<n;i++){const double d_=fabs(chk[i]-v3_coupled_om2[i]),r_=fabs(v3_coupled_om2[i]);if(r_>0&&d_/r_>worst)worst=d_/r_;}
        fprintf(stderr,"[coupled_frequency check] n=%d max relative difference factored vs double loop %.3e\n",n,worst);free(chk);}
    free(start);free(inc);free(ei);free(E);free(im);
    return 1;
}
/* GFS_VAR_WEIGHT_LOCAL=m (same law as 2D shared_graph.inc and 1D): no global solve. L^-1 is replaced by
 * m damped-Jacobi sweeps from zero, B_m = (1/2) sum_{k<m} T^k diag^-1, T = I - diag^-1 L/2 (symmetric,
 * positive, m neighbour rings). w_kin = B D^T M t, y = B l; the generator reaction is the transpose of
 * the same map, so the power identity holds. Heat l^T y = (1/2) sum_k h_k with x_j = T^j diag^-1 l,
 * h_2j = sum_i diag_i x_j,i^2 (to cell i), h_2j+1 = sum_f (K_f/2)(x_j,i + x_j,j)^2 (to the two cells by
 * impedance): every term is non-negative. */
static int v3_weight_local(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WEIGHT_LOCAL");v=e?atoi(e):0;if(v<0)v=0;}return v;}
/* GFS_VAR_PAIR_BLOCK=1 (2026-11-27, same law as 2D shared_graph.inc): dominant-pair blocks in the local sweeps.
 * An edge whose conductance K is more than half of the diagonal of BOTH its cells (a close pair) is relaxed as a
 * 2x2 block: D_b = block diagonal, T = I - D_b^-1 L/2, B_m = (1/2) sum_{k<m} T^k D_b^-1; at most one such edge per
 * cell, no parameter. Heat: h_2j = x^T D_b x, h_2j+1 = (1/2)[sum_other K (x_i+x_j)^2 + sum_block K (x_i-x_j)^2]. */
static int v3_pair_block(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_PAIR_BLOCK");v=e&&!strcmp(e,"1");}return v;}
static double shared_edge_K(const SharedEdge e){const double d=e.f->distance;return e.f->area*(e.left_z+e.right_z)/(4*d*d);}
static void shared_pairs(SharedGraph*g){
 #pragma omp parallel for schedule(static)
 for(int i=0;i<g->n;i++){g->pair[i]=-1;g->pairedge[i]=-1;}
 if(!v3_pair_block())return;
 /* 2026-12-02: the candidate test in parallel, the greedy assignment over the candidates in edge order */
 unsigned char*cand=malloc((size_t)g->nf+1);
 if(cand){
  #pragma omp parallel for schedule(static)
  for(int k=0;k<g->nf;k++){const SharedEdge e=g->edge[k];const double K=shared_edge_K(e);
   cand[k]=!(e.i==e.j||!(K>.5*fmax(g->diag[e.i],g->diag[e.j])))&&!(v3_nfree&&(e.i>=v3_nfree||e.j>=v3_nfree));}
 }
 for(int k=0;k<g->nf;k++){
  const SharedEdge e=g->edge[k];
  if(cand){if(!cand[k])continue;}
  else{const double K=shared_edge_K(e);
   if(e.i==e.j||!(K>.5*fmax(g->diag[e.i],g->diag[e.j])))continue;
   if(v3_nfree&&(e.i>=v3_nfree||e.j>=v3_nfree))continue;}
  if(g->pair[e.i]>=0||g->pair[e.j]>=0)continue;
  g->pair[e.i]=e.j;g->pair[e.j]=e.i;g->pairedge[e.i]=g->pairedge[e.j]=k;
 }
 free(cand);
}
/* Both triangles of the matrix row by row: row t lists the lower neighbours i < t in ascending i (the order in which the
 * serial edge loop reaches res[t]), then its own upper entries in column order; summing a row in this order gives the
 * bits of the serial loop. Edge incidence per cell in edge order for the heat gather. */
static int shared_full3(SharedGraph*g){
 if(g->frow)return 1;
 const int n=g->n,m=2*(g->nz-n);
 g->frow=calloc((size_t)n+2,sizeof(int));g->fcol=malloc((size_t)(m+1)*sizeof(int));g->fmat=malloc((size_t)(m+1)*sizeof(double));
 int *pos=malloc((size_t)(n+1)*sizeof(int)),*lc=calloc((size_t)n+1,sizeof(int));
 if(!g->frow||!g->fcol||!g->fmat||!pos||!lc){free(pos);free(lc);free(g->frow);free(g->fcol);free(g->fmat);g->frow=g->fcol=NULL;g->fmat=NULL;return 0;}
 /* 2026-12-02: counts and fills in parallel; the lower part of every row is then sorted by the row index i, which is the
  * order of the serial fill (rows i ascending), so the arrays equal those of the serial construction */
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){
  #pragma omp atomic
  lc[g->col[k]]++;}
 for(int i=0;i<n;i++)g->frow[i+1]=g->frow[i]+lc[i]+(g->row[i+1]-g->row[i]-1);
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++)pos[i]=g->frow[i];
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){const int j=g->col[k];int p;
  #pragma omp atomic capture
  p=pos[j]++;
  g->fcol[p]=i;g->fmat[p]=g->mat[k];}
 #pragma omp parallel for schedule(dynamic,256)
 for(int t=0;t<n;t++){
  const int a=g->frow[t],e=a+lc[t];
  for(int x=a+1;x<e;x++){const int ci=g->fcol[x];const double cm=g->fmat[x];int y=x-1;
   while(y>=a&&g->fcol[y]>ci){g->fcol[y+1]=g->fcol[y];g->fmat[y+1]=g->fmat[y];y--;}g->fcol[y+1]=ci;g->fmat[y+1]=cm;}
  int p=e;for(int k=g->row[t]+1;k<g->row[t+1];k++){g->fcol[p]=g->col[k];g->fmat[p++]=g->mat[k];}
 }
 free(pos);free(lc);return 1;
}
static int shared_inc3(SharedGraph*g){
 if(g->ioff)return 1;
 const int n=g->n,nf=g->nf;
 g->ioff=calloc((size_t)n+2,sizeof(int));g->inc=malloc((size_t)(2*nf+1)*sizeof(int));int*pos=malloc((size_t)(n+1)*sizeof(int));
 if(!g->ioff||!g->inc||!pos){free(pos);free(g->ioff);free(g->inc);g->ioff=g->inc=NULL;return 0;}
 /* 2026-12-02: parallel counting sort, then every list sorted by edge index (= the serial fill order) */
 #pragma omp parallel for schedule(static)
 for(int k=0;k<nf;k++){
  #pragma omp atomic
  g->ioff[g->edge[k].i+1]++;
  #pragma omp atomic
  g->ioff[g->edge[k].j+1]++;}
 for(int i=0;i<n;i++)g->ioff[i+1]+=g->ioff[i];
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++)pos[i]=g->ioff[i];
 #pragma omp parallel for schedule(static)
 for(int k=0;k<nf;k++){int p;
  #pragma omp atomic capture
  p=pos[g->edge[k].i]++;
  g->inc[p]=2*k;
  #pragma omp atomic capture
  p=pos[g->edge[k].j]++;
  g->inc[p]=2*k+1;}
 #pragma omp parallel for schedule(dynamic,256)
 for(int t=0;t<n;t++){int*e=g->inc+g->ioff[t];const int mm=g->ioff[t+1]-g->ioff[t];
  for(int x=1;x<mm;x++){const int v=e[x];int y=x-1;while(y>=0&&e[y]>v){e[y+1]=e[y];y--;}e[y+1]=v;}}
 free(pos);return 1;
}
/* res = b - diag u - (off-diagonal part) u (b = NULL: b given in res already is not used) */
static void shared_residual3(const SharedGraph*g,const double*b,const double*u,double*res){
 #pragma omp parallel for schedule(static)
 for(int i=0;i<g->n;i++){
  double r=b[i]-g->diag[i]*u[i];
  for(int k=g->frow[i];k<g->frow[i+1];k++)r-=g->fmat[k]*u[g->fcol[k]];
  res[i]=r;
 }
}
static void shared_block_solve(const SharedGraph*g,const double*res,double*x){
 #pragma omp parallel for schedule(static)
 for(int i=0;i<g->n;i++){
  const int j=g->pair[i];
  if(v3_nfree&&i>=v3_nfree){x[i]=0;continue;}
  if(j<0){x[i]=res[i]/g->diag[i];continue;}
  const double K=shared_edge_K(g->edge[g->pairedge[i]]),di=g->diag[i],dj=g->diag[j],det=di*dj-K*K;
  x[i]=(dj*res[i]+K*res[j])/det;
 }
}
static void shared_block_heat_serial(const SharedGraph*g,int it,int sweeps,const double*x,double*heat){
 const int n=g->n;
 if(2*it<sweeps)for(int i=0;i<n;i++){
  const int j=g->pair[i];
  if(j<0){heat[i]+=.5*g->diag[i]*x[i]*x[i];continue;}
  const SharedEdge e=g->edge[g->pairedge[i]];const double K=shared_edge_K(e),Z=e.left_z+e.right_z;
  heat[i]+=.5*(g->diag[i]-K)*x[i]*x[i];
  if(i<j){const double hp=.5*K*(x[i]-x[j])*(x[i]-x[j]);heat[e.i]+=hp*e.left_z/Z;heat[e.j]+=hp*e.right_z/Z;}
 }
 if(2*it+1<sweeps)for(int k=0;k<g->nf;k++){
  SharedEdge e=g->edge[k];const double Z=e.left_z+e.right_z,d=e.f->distance;
  const double q=g->pairedge[e.i]==k?x[e.i]-x[e.j]:x[e.i]+x[e.j];
  const double hf=.25*e.f->area*Z/(4*d*d)*q*q;
  heat[e.i]+=hf*e.left_z/Z;heat[e.j]+=hf*e.right_z/Z;
 }
}
/* 2026-12-02: the same heat, every cell gathering its terms in the order of the serial loops */
static void shared_block_heat(const SharedGraph*g,int it,int sweeps,const double*x,double*heat){
 const int n=g->n;
 if(!g->ioff&&!shared_inc3((SharedGraph*)g)){shared_block_heat_serial(g,it,sweeps,x,heat);return;}
 if(2*it<sweeps){
  #pragma omp parallel for schedule(static)
  for(int t=0;t<n;t++){
   const int j=g->pair[t];
   if(j<0){heat[t]+=.5*g->diag[t]*x[t]*x[t];continue;}
   const SharedEdge e=g->edge[g->pairedge[t]];const double K=shared_edge_K(e),Z=e.left_z+e.right_z;
   const int lo=t<j?t:j,hi=t<j?j:t;
   const double hp=.5*K*(x[lo]-x[hi])*(x[lo]-x[hi]);
   if(t==lo){heat[t]+=.5*(g->diag[t]-K)*x[t]*x[t];heat[t]+=hp*(t==e.i?e.left_z:e.right_z)/Z;}
   else{heat[t]+=hp*(t==e.i?e.left_z:e.right_z)/Z;heat[t]+=.5*(g->diag[t]-K)*x[t]*x[t];}
  }
 }
 if(2*it+1<sweeps){
  #pragma omp parallel for schedule(static)
  for(int t=0;t<n;t++)for(int q=g->ioff[t];q<g->ioff[t+1];q++){
   const int k=g->inc[q]>>1;const SharedEdge e=g->edge[k];const double Z=e.left_z+e.right_z,d=e.f->distance;
   const double qq=g->pairedge[e.i]==k?x[e.i]-x[e.j]:x[e.i]+x[e.j];
   const double hf=.25*e.f->area*Z/(4*d*d)*qq*qq;
   heat[t]+=hf*((g->inc[q]&1)?e.right_z:e.left_z)/Z;
  }
 }
}
/* m sweeps of the slip problem for a given load (same decomposition as in shared_local) */
static void local_slip3(const SharedGraph*g,int sweeps,const double*load,double*res,double*x,double*y,double*heat){
 const int n=g->n;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++){y[i]=v3_nfree&&i>=v3_nfree&&v3_tail[1]?v3_tail[1][i]:0;heat[i]=0;}
 for(int it=0;it<sweeps;it++){
  if(g->frow||shared_full3((SharedGraph*)g))shared_residual3(g,load,y,res);
  else{
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++)res[i]=load[i]-g->diag[i]*y[i];
  for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){
   int j=g->col[k];res[i]-=g->mat[k]*y[j];res[j]-=g->mat[k]*y[i];
  }}
  shared_block_solve(g,res,x);
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++)y[i]+=.5*x[i];
  shared_block_heat(g,it,sweeps,x,heat);
 }
}
static int shared_local(SharedGraph*g,GfsVarPressureAudit*a){
 const int n=g->n,sweeps=v3_weight_local();
 double *res=g->sol,*y=g->sol+n,*x=g->rhs,*heat=g->local_heat;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++){const int t=v3_nfree&&i>=v3_nfree;g->kin[i]=t&&v3_tail[0]?v3_tail[0][i]:0;y[i]=t&&v3_tail[1]?v3_tail[1][i]:0;heat[i]=0;g->lambda[i]=0;g->fixed[i]=0;}
 shared_pairs(g);
 {static long calls=0;if(v3_pair_block()&&calls++%200==0){int np=0;for(int i=0;i<n;i++)np+=g->pair[i]>i;fprintf(stderr,"[weight local] dominant pairs relaxed as blocks: %d\n",np);}}
 for(int it=0;it<sweeps;it++){
  for(int col=0;col<2;col++){
   double *u=col?y:g->kin;
   if(g->frow||shared_full3(g)){
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++){double r=(col?g->drive[i]-g->trace[i]:g->trace[i])-g->diag[i]*u[i];
     for(int k=g->frow[i];k<g->frow[i+1];k++)r-=g->fmat[k]*u[g->fcol[k]];
     res[i]=r;}
   }else{
   #pragma omp parallel for schedule(static)
   for(int i=0;i<n;i++)res[i]=(col?g->drive[i]-g->trace[i]:g->trace[i])-g->diag[i]*u[i];
   for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){
    int j=g->col[k];res[i]-=g->mat[k]*u[j];res[j]-=g->mat[k]*u[i];
   }}
   shared_block_solve(g,res,x);
   #pragma omp parallel for schedule(static)
   for(int i=0;i<n;i++)u[i]+=.5*x[i];
  }
  shared_block_heat(g,it,sweeps,x,heat);
 }
 long double cheat=0;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++)g->load[i]=g->drive[i]-g->trace[i];
 for(int k=0;k<g->nf;k++)g->lam[k]=0;
 /* GFS_VAR_OWNERSHIP_LOCAL=1 (same law as 1D/2D, 2026-11-27): the face between two generators lies between
  * them, sigma (W_i - W_j) <= d^2. Edges at the limit whose free rates would carry the face further get a
  * multiplier (Uzawa passes with the edge conductance as step; the slip is recomputed with the same sweeps for
  * the load l - A^T lambda); the two generators are pushed apart with 2 lambda r (applied by the caller); the
  * part of the violation that is left is heat, kept non-negative. Energy is conserved for any multipliers. */
 if(v3_ownership_local()){
  double *nu=calloc((size_t)g->nf+1,sizeof(double));int *na=calloc((size_t)n,sizeof(int)),any=0;
  if(!nu||!na){free(nu);free(na);return 0;}
  for(int k=0;k<g->nf;k++){
   if(!(fabs(g->sr[k])>=1))continue;
   const SharedEdge e=g->edge[k];const double sg=g->sr[k]>0?1:-1;
   const double v=sg*((g->kin[e.i]+y[e.i])-(g->kin[e.j]+y[e.j]))-g->gdot[k];
   if(v>0){nu[k]=sg*v;na[e.i]++;na[e.j]++;any++;}
  }
  if(any){
   int kept=0;
   #define OWN_RES(k,sg) ((sg)*((g->kin[g->edge[k].i]+y[g->edge[k].i])-(g->kin[g->edge[k].j]+y[g->edge[k].j]))-g->gdot[k])
   #define OWN_APPLY() do{for(int i=0;i<n;i++)g->load[i]=g->drive[i]-g->trace[i];\
     for(int k=0;k<g->nf;k++)if(g->lam[k]!=0){g->load[g->edge[k].i]-=g->lam[k];g->load[g->edge[k].j]+=g->lam[k];}\
     local_slip3(g,sweeps,g->load,res,x,y,heat);}while(0)
   for(int pass=0;pass<3;pass++){
    for(int k=0;k<g->nf;k++){
     if(nu[k]==0)continue;
     const SharedEdge e=g->edge[k];const double sg=nu[k]>0?1:-1,d=e.f->distance,K=e.f->area*(e.left_z+e.right_z)/(4*d*d);
     double l=fabs(g->lam[k])+OWN_RES(k,sg)*K/(na[e.i]>na[e.j]?na[e.i]:na[e.j]);
     g->lam[k]=l>0?sg*l:0;
    }
    OWN_APPLY();
   }
   for(int fix=0;fix<4;fix++){
    int bad=0;
    for(int k=0;k<g->nf;k++){
     if(g->lam[k]==0)continue;
     if(OWN_RES(k,g->lam[k]>0?1:-1)<0){g->lam[k]=fix<2?.5*g->lam[k]:0;bad++;}
    }
    if(!bad)break;
    if(fix==3)for(int k=0;k<g->nf;k++)g->lam[k]=0;
    OWN_APPLY();
   }
   for(int k=0;k<g->nf;k++){
    if(g->lam[k]==0)continue;
    const SharedEdge e=g->edge[k];const double sg=g->lam[k]>0?1:-1,Z=e.left_z+e.right_z;
    const double left=OWN_RES(k,sg),hc=fabs(g->lam[k])*left;
    if(left<0){free(nu);free(na);fprintf(stderr,"[weight local] ownership: over-corrected edge left after the fixes\n");return 0;}
    heat[e.i]+=hc*e.left_z/Z;heat[e.j]+=hc*e.right_z/Z;cheat+=hc;kept++;
   }
   #undef OWN_RES
   #undef OWN_APPLY
   {static long calls=0;if(calls++%200==0)
     fprintf(stderr,"[weight local] ownership: %d edges at the limit with a violating rate, %d multipliers kept\n",any,kept);}
  }
  free(nu);free(na);
 }
 long double ly=0,hs=-cheat,sc=0;
 for(int i=0;i<n;i++){ly+=g->load[i]*y[i];hs+=heat[i];sc+=fabs(g->load[i]*y[i]);}
 /* GFS_VAR_HEAT_EXACT=1 (same law as 2D shared_graph.inc, TEST 2026-12-02): the slip heat is the slip work l.y; the non-negative
  * sweep terms are scaled to it (they agree up to roundoff, which near-coincident pairs raise to ~1e-9) */
 {static int he=-1;if(he<0){const char*e=getenv("GFS_VAR_HEAT_EXACT");he=e&&!strcmp(e,"1");}
  if(he&&!v3_nfree&&hs+cheat>0&&fabsl(ly-hs)<=1e-6L*fmaxl(sc,1e-300L)){const long double f=(ly+cheat)/(hs+cheat);
   for(int i=0;i<n;i++)heat[i]=(double)(heat[i]*f);hs=ly;}}
 if(!v3_nfree&&fabsl(ly-hs)>1e-9L*fmaxl(sc,1e-300L)){fprintf(stderr,"[weight local] heat identity defect %Lg of %Lg\n",ly-hs,sc);return 0;}
 for(int i=0;i<n;i++){
  g->rate[i]=g->kin[i]+y[i];
  if(g->rate[i]<g->lower[i]||g->rate[i]>g->upper[i]){fprintf(stderr,"[weight local] bound active at cell %d (not supported)\n",i);return 0;}
 }
 a->active=0;return 1;
}
static int shared_constrained(GfsVarPressureWorkspace*w,SharedGraph*g,GfsVarPressureAudit*a,int*factor_count){
 const int n=g->n;SharedFactor fact={0};int ok=0,active=0;
 if(v3_weight_local())return shared_local(g,a);
 const char *solver=getenv("LAG_VAR_GRAPH_PCG"),*profile=getenv("LAG_VAR_GRAPH_PROFILE");
 fact.try_iterative=solver && !strcmp(solver,"1");
 fact.profile=profile && !strcmp(profile,"1");
 const char *guess=getenv("LAG_VAR_GRAPH_WARM_PCG");
 fact.warm_guess=fact.try_iterative && guess && !strcmp(guess,"1");
 FaceSolveHistory *history=shared_history(w,g);
 int *previous=history?history->mask[w->face_horizon>0]:NULL;
 if(!shared_free_motion(g,&fact,history,factor_count))goto done;
 double m=0,kmean=0,lo=-HUGE_VAL,hi=HUGE_VAL;
 for(int i=0;i<n;i++){m+=g->sol[i]/n;kmean+=g->sol[n+i]/n;}
 for(int i=0;i<n;i++){
  g->kin[i]=g->sol[n+i]-kmean;g->rate[i]=g->sol[i]-m;
  lo=fmax(lo,g->lower[i]-g->rate[i]);hi=fmin(hi,g->upper[i]-g->rate[i]);
 }
 if(lo<=hi){
  double gauge=fmin(fmax(0,lo),hi);
  for(int i=0;i<n;i++)g->rate[i]+=gauge;
  ok=1;goto done;
 }
 /* A warm seed changes only the initial guess after free motion has violated
  * the current bounds. All signs, reactions and free rows are rechecked. */
 int warm=0;
 if(previous){
  for(int i=0;i<n;i++){
   int b=previous[i];
   if((b<0&&isfinite(g->lower[i]))||(b>0&&isfinite(g->upper[i]))){
    g->fixed[i]=b;warm++;
   }
  }
 }
 if(!warm){
 cold_seed:
 for(int i=0;i<n;i++){
  double v=(history && warm<0 ? history->free_solution[i]-m : g->rate[i])+.5*(lo+hi);
  g->fixed[i]=v<g->lower[i]?-1:v>g->upper[i]?1:0;
 }
 }
 /* Primal-dual active set. Only an actual crossing can enter the set.
  * Multipliers with the wrong sign release their constraint. */
 for(int it=0;it<n+1;it++){
  if(!shared_solve(g,&fact,0))goto done;
  (*factor_count)++;memcpy(g->rate,g->sol,n*sizeof(double));
  shared_L(g,g->rate,g->lambda);active=0;int changes=0;
  for(int i=0;i<n;i++){
   int b=g->fixed[i];g->lambda[i]=g->drive[i]-g->lambda[i];
   double proposal=g->rate[i]+g->lambda[i]/g->diag[i];
   int next=b;
   if(isfinite(g->lower[i])&&proposal<g->lower[i]-shared_tol(proposal,g->lower[i]))next=-1;
   else if(isfinite(g->upper[i])&&proposal>g->upper[i]+shared_tol(proposal,g->upper[i]))next=1;
   else if((b<0&&g->lambda[i]>shared_tol(g->drive[i],g->diag[i]*g->rate[i]))||
           (b>0&&g->lambda[i]<-shared_tol(g->drive[i],g->diag[i]*g->rate[i])))next=0;
   if(!b&&next==0)g->lambda[i]=0;
   if(next!=b){g->fixed[i]=next;changes++;}
   if(next)active++;
  }
  if(!changes){ok=1;break;}
  if(warm>0&&(!active||it>=7)){
   warm=-1;goto cold_seed;
  }
  if(!active||it>=63){fprintf(stderr,"[SHARED_ACTIVE] failed iter=%d active=%d changes=%d\n",it,active,changes);break;}
 }
 done:
#ifdef GFS_VAR_GPU_PCG
 if(fact.profile)fprintf(stderr,"[var gpu] accepted=%d rejected=%d\n",g->cuda_success,g->cuda_rejected);
 g->cuda_success=g->cuda_rejected=0;
#endif
#ifdef GFS_VAR_ACCUMULATE_LINEAR_TIME
 GFS_VAR_ACCUMULATE_LINEAR_TIME(w,fact.solver_seconds);
#endif
 if(fact.initialized)shared_pardiso(&fact,g,-1,1);
 if(fact.profile)fprintf(stderr,"[var graph] pcg=%d solves=%d iterations=%d direct_fallbacks=%d verified_rel2=%.4g seconds=%.6f success=%d\n",
    fact.try_iterative,fact.solves,fact.iterations,fact.fallbacks,fact.verified_residual,fact.solver_seconds,ok);
 if(ok){
  if(previous)memcpy(previous,g->fixed,n*sizeof(*previous));
  a->active=active;
  for(int i=0;i<n;i++){
   int b=g->fixed[i];
   if(!b)g->lambda[i]=0;
   if(b)g->rate[i]=b>0?g->upper[i]:g->lower[i];
  }
 }
 return ok;
}
