/* Shared Laguerre-face normal motion. One undirected face contributes a
 * symmetric impedance and one pressure-work exchange to both owners. */
#include <mkl.h>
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
 SharedEdge *edge;
} SharedGraph;
void gfs_var_face_horizon(GfsVarPressureWorkspace*w,double h){if(w)w->face_horizon=h;}
static int shared_order(const void *a,const void*b){
 const int i=((const SharedEntry*)a)->j,j=((const SharedEntry*)b)->j;return (i>j)-(i<j);
}
static void shared_free(SharedGraph*g){
 free(g->row);free(g->col);free(g->fixed);free(g->mat);free(g->work);
 free(g->rhs);free(g->sol);free(g->lower);free(g->upper);free(g->kin);
 free(g->rate);free(g->lambda);free(g->diag);free(g->trace);free(g->drive);free(g->edge);
}
static int shared_make(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
                       FaceShapeCell*c,SharedGraph*g){
 int n=w->c.n,ne=w->row[n];g->n=n;
 #define SH_ALLOC(p,num) g->p=calloc((size_t)(num),sizeof(*g->p));if(!g->p)return 0
 SH_ALLOC(row,n+1);SH_ALLOC(col,ne+n);SH_ALLOC(mat,ne+n);SH_ALLOC(work,ne+n);
 SH_ALLOC(fixed,n);SH_ALLOC(rhs,2*n);SH_ALLOC(sol,2*n);SH_ALLOC(lower,n);SH_ALLOC(upper,n);
 SH_ALLOC(kin,n);SH_ALLOC(rate,n);SH_ALLOC(lambda,n);SH_ALLOC(diag,n);SH_ALLOC(trace,n);
 SH_ALLOC(drive,n);SH_ALLOC(edge,ne);
 #undef SH_ALLOC
 double h=w->face_horizon;
 for(int i=0;i<n;i++){
  motion_cap(w,s,i,c+i);
  const double eta=s[i].fraction,G=w->cap[i],moving=c[i].cap_motion;
  g->lower[i]=h>0?moving-eta*G/h:(eta==0?moving:-HUGE_VAL);
  g->upper[i]=h>0?moving+(1-eta)*G/h:(eta==1?moving:HUGE_VAL);
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  SharedEntry entry[geom->faces+1];int cnt=0;
  g->row[i]=g->nz;g->col[g->nz++]=i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<=i || interval_open(w,f))continue;
   if(j>=n)return 0;
   /* GFS_VAR_VOLUME_MATCH=1 (same law as 2D/3D, h=V in 1D): face impedance * d/h_pair. */
   static int volume_match=-1;if(volume_match<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH");volume_match=e&&!strcmp(e,"1");}
   const double vm=volume_match?f->distance/(.5*(s[i].V+s[j].V)):1;
   const double zi=vm*sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V);
   const double zj=vm*sqrt(w->c.gamma*s[j].P*s[j].m/s[j].V);
   const double Z=f->area*(zi+zj),inv=0.5/f->distance,K=Z*inv*inv;
   if(!(K>0&&isfinite(K)))return 0;
   g->edge[g->nf++]=(SharedEdge){i,j,f,zi,zj};entry[cnt++]=(SharedEntry){j,K};
   g->diag[i]+=K;g->diag[j]+=K;
  }
  qsort(entry,cnt,sizeof(*entry),shared_order);
  for(int k=0;k<cnt;k++){
   if(k&&entry[k].j==entry[k-1].j)g->mat[g->nz-1]-=entry[k].k;
   else{g->mat[g->nz]=-entry[k].k;g->col[g->nz++]=entry[k].j;}
  }
 }
 g->row[n]=g->nz;
 for(int i=0;i<n;i++){
  if(!(g->diag[i]>0))return 0;
  g->mat[g->row[i]]=g->diag[i];g->drive[i]=g->trace[i]+c[i].drive;
 }
 return 1;
}
static void shared_L(const SharedGraph*g,const double*x,double*y){
 memset(y,0,(size_t)g->n*sizeof(*y));
 for(int i=0;i<g->n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){
  int j=g->col[k];double a=(-g->mat[k])*(x[i]-x[j]);y[i]+=a;y[j]-=a;
 }
}
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/VariationalSharedFaceEvolution_20261120_v1/conservative_surface/standard_pairs/impedance_trace/local_fraction/common_rate/integrated_fluid_work/shock_weight_impedance/face_motion/pressure_history/planar/face_difference/linear.inc"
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
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/VariationalSharedFaceEvolution_20261120_v1/conservative_surface/standard_pairs/impedance_trace/local_fraction/common_rate/integrated_fluid_work/shock_weight_impedance/face_motion/pressure_history/planar/face_difference/path_obstacle.inc"
static int shared_constrained(GfsVarPressureWorkspace*w,SharedGraph*g,GfsVarPressureAudit*a,int*factor_count){
 if(current_path(g))return path_obstacle(g,a,factor_count);
 const int n=g->n;SharedFactor fact={0};int ok=0,active=0;
 const char *solver=getenv("LAG_VAR_GRAPH_PCG"),*profile=getenv("LAG_VAR_GRAPH_PROFILE");
 fact.try_iterative=solver && !strcmp(solver,"1");
 fact.profile=profile && !strcmp(profile,"1");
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
 current_release(&fact);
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
/* Squared one-sided acoustic work on the same directed normal motion. */
static int pressure_network(GfsVarPressureWorkspace *w,GfsVarPressureState *s,FaceShapeCell *c,
                            SharedGraph *g,GfsVarPressureAudit *a,double *deposition,int *solves){
    if(!shared_make(w,s,c,g)||!shared_constrained(w,g,a,solves))return 0;
    for(int k=0;k<g->nf;k++){
        SharedEdge e=g->edge[k];
        double speed=(g->rate[e.i]-g->rate[e.j])/(2*e.f->distance);
        double power=e.f->area*speed*speed;
        deposition[e.i]+=e.left_z*power;
        deposition[e.j]+=e.right_z*power;
    }
    for(int i=0;i<g->n;i++){
        double relative=g->rate[i]-c[i].cap_motion;
        double cap_heat=g->lambda[i]*relative;
        if(cap_heat<0 && fabs(cap_heat)>128*DBL_EPSILON*(fabs(g->drive[i])+g->diag[i]*fabs(g->rate[i]))*fabs(relative))return 0;
        deposition[i]+=fmax(0.,cap_heat);
        if(!isfinite(deposition[i]))return 0;
    }
    return 1;
}
