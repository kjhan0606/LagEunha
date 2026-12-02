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
 SharedEdge *edge;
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
 free(g->rate);free(g->lambda);free(g->diag);free(g->trace);free(g->drive);free(g->edge);
}
static void shared_rate_bounds(double fraction,double cap,double motion,double horizon,
                               double *lower,double *upper){
 *lower=horizon>0?motion-fraction*cap/horizon:(fraction==0?motion:-HUGE_VAL);
 *upper=horizon>0?motion+(1-fraction)*cap/horizon:(fraction==1?motion:HUGE_VAL);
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
  c[i].cap_motion=0;g->lower[i]=-INFINITY;g->upper[i]=INFINITY;
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  SharedEntry entry[geom->faces+1];int cnt=0;
  g->row[i]=g->nz;g->col[g->nz++]=i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<=i)continue;
   if(j>=n)return 0;
   const double zi=sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V);
   const double zj=sqrt(w->c.gamma*s[j].P*s[j].m/s[j].V);
   const double Z=f->area*(zi+zj),inv=0.5/f->distance,K=Z*inv*inv;
   if(!(K>0&&isfinite(K)))return 0;
   g->edge[g->nf++]=(SharedEdge){i,j,f,zi,zj};entry[cnt++]=(SharedEntry){j,K};
   g->diag[i]+=K;g->diag[j]+=K;
   double target=0,sweep=0;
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
   double projected=Z*inv*(target-sweep);g->trace[i]+=projected;g->trace[j]-=projected;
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
 /* Fixed-weight variational (LAG3D_VAR_FIXED_WEIGHT=1): the weights are constant labels.
  * Removing both loads gives rate = kin = 0, so no weight motion, no weight heat and no
  * ownership contact; the forces assembled before this call are the configuration
  * derivative of the cell volumes at the stored weights. */
 {static int fixed_weight=-1;
  if(fixed_weight<0){const char*e=getenv("LAG3D_VAR_FIXED_WEIGHT");fixed_weight=e&&!strcmp(e,"1");
   if(fixed_weight)fprintf(stderr,"[var3d] LAG3D_VAR_FIXED_WEIGHT=1: weight loads removed\n");}
  if(fixed_weight){memset(g->trace,0,(size_t)n*sizeof(*g->trace));memset(g->drive,0,(size_t)n*sizeof(*g->drive));}}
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
static int shared_constrained(GfsVarPressureWorkspace*w,SharedGraph*g,GfsVarPressureAudit*a,int*factor_count){
 const int n=g->n;SharedFactor fact={0};int ok=0,active=0;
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
