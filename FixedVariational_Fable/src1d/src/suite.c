#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/gfs_fv_native.h"
/* Evolution of the nine archived initial conditions with the native PV RHS. */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "gfs_variational_pressure2d.h"
#include "standard_interval_projection.h"
#include "ssprk2.inc"
/* GFS_VAR_MIDPOINT=1: the explicit midpoint stage of the 2D/3D drivers (gfs_vp_stage in
 * gfs_variational_pressure_native.inc, v3_step in gfs_variational3d_evolve.inc): out = b + h*rates(a),
 * extensive energy U += h*(U/K Kdot - P Vdot + (a.v - b.v - dv/2).F) so total energy is exact. */
static int vp_mid(int n,const GfsVarPressureConfig*c,const GfsVarPressureState*b,const GfsVarPressureState*a,
                  const GfsVarPressureRate*r,double h,GfsVarPressureState*out){
 for(int i=0;i<n;i++){
  out[i]=b[i];
  double power=a[i].U/a[i].K*r[i].Kdot-a[i].P*r[i].Vdot;
  for(int d=0;d<2;d++){
   const double dq=h*a[i].v[d],dv=h*r[i].force[d]/b[i].m;
   if(c->bc[d]==0&&fabs(dq)>=.5*c->L[d])return 0;
   double q=b[i].x[d]+dq;
   if(c->bc[d]==0)q-=c->L[d]*floor(q/c->L[d]);
   else{int lo=gfs_fv_boundary_type(c->bc[d],0),hi=gfs_fv_boundary_type(c->bc[d],1);
        if(!isfinite(q)||(lo==1&&q<=0)||(hi==1&&q>=c->L[d]))return 0;}
   out[i].x[d]=q;out[i].v[d]=b[i].v[d]+dv;
   power+=(a[i].v[d]-b[i].v[d]-.5*dv)*r[i].force[d];
  }
  out[i].U=b[i].U+h*power;
  if(c->dynamic){out[i].W=b[i].W+h*r[i].Wdot;out[i].fraction=out[i].W;out[i].fraction_valid=1;}
  if(!(out[i].U>0)||!isfinite(out[i].U)||!isfinite(out[i].W)||!isfinite(out[i].v[0])||!isfinite(out[i].v[1]))return 0;
 }
 return 1;
}

/* GFS_VAR_BLOCK_KDK=L: the kick-drift-kick macro step of the 2D block path (gfs_vp_block_kdk in
 * gfs_variational_pressure_native.inc) with every cell at the finest tick: H = min(2^L x bound, cap) = N h_f.
 * Every tick: all generators drift with their half-kicked velocity, the operator is evaluated at the state
 * predicted to the tick (velocity, U and W half a tick ahead of their accumulated values), U and W take the
 * fresh rates with trapezoid weights, the kick closes the tick and opens the next. The mechanical work
 * weight x F.v of every evaluation goes to an account from which the kicks draw their change of kinetic energy;
 * its remainder returns to U of the same cell, so sum(Udot + F.v) = 0 of each evaluation gives exact total energy.
 * A generator that reaches a reflecting wall bounces (as in 2D); the stage-based contact end points of the
 * midpoint path (contact_origin / contact_endpoint) are not used. */
/* Continuous ticks (GFS_VAR_BLOCK_CONTINUE, default on; as in 2D/3D): the evaluation closing the last tick also opens
 * the next macro step (carry: its thermal rate and mechanical work are kept here); the corrected state is evaluated
 * only at the end time. */
static double *vp_carry_e=NULL,*vp_carry_fv=NULL;
static double vp_step_worst=0;      /* largest (tick)/(bound measured at the tick) of the last macro step */
static int vp_block_levels(void){static int v=-2;if(v==-2){const char*e=getenv("GFS_VAR_BLOCK_KDK");v=e?atoi(e):-1;if(v>12)v=12;}return v;}
/* LOCAL TICKS (GFS_VAR_BLOCK_REGION=K, 2026-11-30; the rule of the 2D host gfs_vp_block_kdk, build2d/v126, and of the
 * 3D v3_kdk, solver_cd56a):
 *  - levels from the per-cell bounds of the start state relative to H_top = min(2^L hb, cap); candidates
 *    H_j = H_top/2^j, j = 0..Lmax-1, all with the same finest tick; a patch step H_j costs one whole evaluation and
 *    N_j + 1 patch evaluations (N_j = 2^(Lmax-j): N_j - 1 ticks and the two values of the slow part), so its work
 *    per H_top is (1 + (N_j + 1) patch/n) 2^j against N for whole-mesh ticks; the candidate with the least work
 *    is taken and a patch is used only if it saves 10 %; otherwise the step is ONE step of the whole mesh,
 *    H = min(hb, cap), exactly as without the switch at L = 0;
 *  - REACH: in a macro step H_j a signal from a cell crosses cfl H_j/(its signal bound) cells; a cell that needs
 *    finer steps makes the cells within that many rings tick with it; with the level limit this is one integer
 *    field that falls by one per ring, v_i = max(level_i - j, 1 + floor(cfl H_j/(signal bound_i))) where
 *    level_i > j; the cells with v > 0 are the seeds;
 *  - patch = seeds + K rings along the line (evaluated) + 2 rings (prescribed samples); no patch where one of these
 *    cells (but the outermost ring) touches a wall or an open end; inner cells = depth <= K - G
 *    (GFS_VAR_BLOCK_GUARD=G, default 2 as in 2D and 3D) take the fresh rates of every tick; every other cell is HELD: one
 *    kick-drift-kick step H_j with the two whole-mesh evaluations, U and W by the trapezoid of the same two,
 *    linear prediction in between for its role as neighbour;
 *  - SLOW PART = (whole-mesh rates) - (patch-operator rates) at the same state, an impulse of weight (H - h_f)/2
 *    on the inner cells at the two ends of the macro step in 2D and 3D. In 1D the operator has no sub-mesh mode
 *    with prescribed neighbours (the interval geometry is the archived strip code), so a patch tick evaluates the
 *    whole chain at the predicted state (held cells linearly predicted) and only the inner cells take its rates:
 *    the patch operator IS the whole operator restricted to the inner cells, the slow part is identically zero
 *    and nothing is coded for it. (For the same reason a patch tick saves no work in 1D; the work estimate above
 *    is kept so that the macro step is chosen by the same rule in the three codes.)
 *  - remainders: the energy and the momentum that the inner cells exchange with the rest are integrated with two
 *    quadratures (ticks / one step H); the difference (second order) goes to the held cells of the patch (guard
 *    rings and samples) by mass, energy as heat, momentum as a uniform velocity change with its kinetic energy
 *    from their heat. They are summed over the inner cells (tick quadrature minus one-step quadrature of their
 *    power and force), which stays exact with reservoir ends and walls. Total energy and momentum exact.
 * bound0, sig0 = per-cell bounds and signal bounds of the evaluation that gave r0 (NULL: switch off, path unchanged). */
extern int gfs_var_cell_bounds(const GfsVarPressureWorkspace*,double*);
extern int gfs_var_cell_signal(const GfsVarPressureWorkspace*,double*);
extern int gfs_var_level_limit(const GfsVarPressureWorkspace*,int*);
extern int gfs_var_neighbors(const GfsVarPressureWorkspace*,int,int,int*,double(*)[2]);
static int vp_region_rings(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_BLOCK_REGION");v=e?atoi(e):0;if(v<0)v=0;}return v;}
static int vp_region_guard(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_BLOCK_GUARD");v=e?atoi(e):2;if(v<0)v=0;if(v>vp_region_rings())v=vp_region_rings();}return v;}
static long vp_region_steps=0,vp_region_patch_steps=0,vp_region_ticks=0,vp_region_patch_ticks=0,vp_region_fresh=0,vp_region_slots=0,vp_region_jump[13]={0};
static double vp_region_e_max=0,vp_region_p_max=0,vp_region_work=0;
/* cells within `rings` rings of the seeds along the line (seed[i] != 0): depth[i] = 0 seed, 1..rings, -1 outside.
 * Returns their number, or -1 if a wall, an open end or an exterior slot is met (no patch there); as the 2D
 * gfs_vp_region_count. queue = work array of n ints. */
static long vp_region_count(const GfsVarPressureWorkspace*w,int n,const int*seed,int rings,int*depth,int*queue){
 int fj[8];double fr[8][2];long nq=0;
 for(int i=0;i<n;i++){depth[i]=seed[i]>0?0:-1;if(seed[i]>0)queue[nq++]=i;}
 for(long q=0;q<nq;q++){
  const int i=queue[q];if(depth[i]>=rings)continue;
  const int nf=gfs_var_neighbors(w,i,8,fj,fr);if(nf<0||nf>8)return -1;
  for(int k=0;k<nf;k++){const int j=fj[k];if(j<0||j>=n)return -1;if(depth[j]<0){depth[j]=depth[i]+1;queue[nq++]=j;}}
 }
 return nq;
}
static int vp_kdk(GfsVarPressureWorkspace*w,const GfsVarPressureConfig*c,int n,int L,double cap,double shrink,
                  const GfsVarPressureState*b,const GfsVarPressureRate*r0,const GfsVarPressureAudit*a0,
                  GfsVarPressureState*cur,GfsVarPressureRate*rk,GfsVarPressureAudit*ak,GfsVarPressureState*out,double*Hout,int carry,const double*bound0,const double*sig0){
 const int K=bound0?vp_region_rings():0,G=vp_region_guard();
 double hb=a0->dt*shrink;
 if(K>0){double q=a0->dt;for(int i=0;i<n;i++)q=fmin(q,bound0[i]);hb=q*shrink;}
 double H=ldexp(hb,L);if(cap>0)H=fmin(H,cap);
 int Lmax=0;while(Lmax<L&&ldexp(H,-Lmax)>hb)Lmax++;
 if(ldexp(H,-Lmax)>hb)H=ldexp(hb,Lmax);
 int N=1<<Lmax;double hf=H/N;
 if(!(hf>0))return 0;
 vp_step_worst=0;
 double *Ust=malloc(n*sizeof(double)),*Wst=malloc(n*sizeof(double)),*eprev=malloc(n*sizeof(double)),*wfresh=malloc(n*sizeof(double)),*pend=malloc(n*sizeof(double));
 double (*vh)[2]=malloc(n*sizeof(*vh)),(*ah)[2]=malloc(n*sizeof(*ah));
 int ok=Ust&&Wst&&eprev&&wfresh&&pend&&vh&&ah;
 if(!vp_carry_e){vp_carry_e=malloc(n*sizeof(double));vp_carry_fv=malloc(n*sizeof(double));ok=ok&&vp_carry_e&&vp_carry_fv;}
 /* choice of the macro step and patch of this macro step */
 int patch=0,*depth=NULL,seljump=0;unsigned char*held=NULL;double *bound=NULL,selcost=1;long nfresh=0,nt=0;
 if(K>0){bound=malloc(n*sizeof(double));ok=ok&&bound;if(bound)memcpy(bound,bound0,n*sizeof(double));}
 if(ok&&K>=1&&Lmax>0){
  int *lev=malloc(n*sizeof(int)),*lv=malloc(n*sizeof(int)),*queue=malloc(n*sizeof(int));depth=malloc(n*sizeof(int));
  if(lev&&lv&&queue&&depth){
   for(int i=0;i<n;i++){int l=0;while(l<Lmax&&ldexp(H,-l)>bound0[i]*shrink)l++;lev[i]=l;}
   double best=.9*N;int bj=-1;
   #define VP_SEED(J,OUT) do{const double Hj=ldexp(H,-(J));for(int i=0;i<n;i++){int v=lev[i]>(J)?lev[i]-(J):0;\
     if(v>0&&sig0&&sig0[i]>0){const double rr=c->cfl*Hj/(sig0[i]*shrink);const int q=1+(rr<64?(int)rr:64);if(q>v)v=q;}(OUT)[i]=v;}\
     gfs_var_level_limit(w,(OUT));}while(0)
   for(int j=0;j<Lmax;j++){
    long ns=0;VP_SEED(j,lv);
    for(int i=0;i<n;i++)ns+=lv[i]>0;
    if(!ns)continue;
    const long np=vp_region_count(w,n,lv,K+2,depth,queue);if(np<0)continue;
    const double Nj=ldexp(1.,Lmax-j),cost=(1+(Nj+1)*(double)np/n)*ldexp(1.,j);      /* N_j - 1 ticks and the two values of the slow part */
    if(cost<best){best=cost;bj=j;}
   }
   if(bj>=0){
    VP_SEED(bj,lv);
    nt=vp_region_count(w,n,lv,K+2,depth,queue);
    held=malloc(n);
    if(nt>0&&held){
     H=ldexp(H,-bj);Lmax-=bj;N=1<<Lmax;seljump=bj;selcost=best/ldexp(1.,Lmax+bj);patch=1;
     /* every inner cell of the patch runs at the finest step (as in 2D and 3D) */
     for(int i=0;i<n;i++){held[i]=1;if(depth[i]>=0&&depth[i]<=K-G){held[i]=0;nfresh++;}}
    }
   }
   #undef VP_SEED
   if(!patch){H=cap>0?fmin(hb,cap):hb;Lmax=0;N=1;hf=H;}      /* no patch: one step of the whole mesh, as without the switch at L = 0 */
  }else ok=0;
  free(lev);free(lv);free(queue);
 }
 #define HELD(i) (patch&&held[i])
 long double sE=0,sP[2]={0,0};      /* inner cells: (tick quadrature) - (one-step quadrature) of power and force */
 for(int i=0;i<n&&ok;i++){
  cur[i]=b[i];
  const double m=b[i].m;double e=-b[i].P*r0[i].Vdot+(b[i].U/b[i].K)*r0[i].Kdot,fv=0;
  for(int d=0;d<2;d++)fv+=r0[i].force[d]*b[i].v[d];
  if(carry){e=vp_carry_e[i];fv=vp_carry_fv[i];}
  const double h0=HELD(i)?H:hf;      /* two classes: held cells take one step H, all others the tick */
  Ust[i]=b[i].U+.5*h0*e;Wst[i]=b[i].W+.5*h0*r0[i].Wdot;eprev[i]=e;wfresh[i]=r0[i].Wdot;pend[i]=.5*h0*fv;
  for(int d=0;d<2;d++){const double dv=.5*h0*r0[i].force[d]/m;pend[i]-=m*dv*(b[i].v[d]+.5*dv);vh[i][d]=b[i].v[d]+dv;ah[i][d]=r0[i].force[d]/m;}
  if(patch&&!held[i]){const double wr=.5*hf-.5*H;sE+=(long double)wr*((long double)e+fv);for(int d=0;d<2;d++)sP[d]+=(long double)wr*r0[i].force[d];}
 }
 for(int k=1;k<=N&&ok;k++){
  const double wk=k==N?.5*hf:hf;
  for(int i=0;i<n&&ok;i++){
   for(int d=0;d<2;d++){
    const double dq=hf*vh[i][d];double q=cur[i].x[d]+dq;
    if(c->bc[d]==0){if(fabs(dq)>=.5*c->L[d])ok=0;q-=c->L[d]*floor(q/c->L[d]);}
    else{
     const int lo=gfs_fv_boundary_type(c->bc[d],0),hi=gfs_fv_boundary_type(c->bc[d],1);
     if(!isfinite(q))ok=0;
     else if((lo==1&&q<=0)||(hi==1&&q>=c->L[d])){      /* reflecting wall: the generator bounces */
      q=2*(q<=0?0:c->L[d])-q;vh[i][d]=-vh[i][d];ah[i][d]=-ah[i][d];
      if(!(q>0&&q<c->L[d]))ok=0;
     }
    }
    cur[i].x[d]=q;
    if(HELD(i))cur[i].v[d]=vh[i][d]+ah[i][d]*(k*hf-.5*H);      /* from the middle of its one step to the tick */
    else cur[i].v[d]=vh[i][d]+.5*hf*ah[i][d];
   }
   if(HELD(i)){
    const double f=k==N?.5*H:k*hf;
    if(c->dynamic){cur[i].W=(k==N?Wst[i]:b[i].W)+f*wfresh[i];cur[i].fraction=cur[i].W;cur[i].fraction_valid=1;}
    cur[i].U=(k==N?Ust[i]:b[i].U)+f*eprev[i];
   }else{
   if(c->dynamic){cur[i].W=Wst[i]+.5*hf*wfresh[i];cur[i].fraction=cur[i].W;cur[i].fraction_valid=1;}
   cur[i].U=Ust[i]+.5*hf*eprev[i];
   }
   if(!(cur[i].U>0)||!isfinite(cur[i].U)||!isfinite(cur[i].W))ok=0;
  }
  if(!ok)break;
  gfs_var_face_horizon(w,hf);
  if(gfs_var_pressure_evaluate(w,cur,rk,ak)!=1){ok=0;break;}
  const int sub=patch&&k<N;      /* patch tick: fresh rates for the inner cells of the patch only */
  if(bound){
   /* bounds measured at the tick (report only: steps are not changed inside a macro step) */
   double *tb=malloc(n*sizeof(double));
   if(tb&&gfs_var_cell_bounds(w,tb))for(int i=0;i<n;i++)if(!(sub&&held[i]))bound[i]=tb[i];
   free(tb);
  }else if(ak->dt>0&&hf/ak->dt>vp_step_worst)vp_step_worst=hf/ak->dt;
  vp_region_ticks++;if(sub)vp_region_patch_ticks++;
  for(int i=0;i<n;i++){
   if(sub&&held[i])continue;
   const double m=cur[i].m,e=-cur[i].P*rk[i].Vdot+(cur[i].U/cur[i].K)*rk[i].Kdot;double fv=0,vs[2];
   for(int d=0;d<2;d++)fv+=rk[i].force[d]*cur[i].v[d];
   if(k==N){vp_carry_e[i]=e;vp_carry_fv[i]=fv;}
   const double wq=HELD(i)?.5*H:wk,wp=HELD(i)?.5*H:.5*hf,hs=HELD(i)?H:hf;      /* held cell: the closing half of its one step H */
   Ust[i]+=wq*e;Wst[i]+=wq*rk[i].Wdot;eprev[i]=e;wfresh[i]=rk[i].Wdot;
   pend[i]+=wp*fv;
   for(int d=0;d<2;d++){const double dv=.5*hs*rk[i].force[d]/m;pend[i]-=m*dv*(vh[i][d]+.5*dv);vs[d]=vh[i][d]+dv;}
   Ust[i]+=pend[i];pend[i]=0;
   if(bound&&hs/bound[i]>vp_step_worst)vp_step_worst=hs/bound[i];
   if(patch&&!held[i]){const double wr=k==N?.5*hf-.5*H:hf;sE+=(long double)wr*((long double)e+fv);for(int d=0;d<2;d++)sP[d]+=(long double)wr*rk[i].force[d];}
   if(k<N){
    pend[i]=.5*hf*fv;
    for(int d=0;d<2;d++){const double dv=.5*hf*rk[i].force[d]/m;pend[i]-=m*dv*(vs[d]+.5*dv);vh[i][d]=vs[d]+dv;ah[i][d]=rk[i].force[d]/m;}
   }else for(int d=0;d<2;d++)vh[i][d]=vs[d];
  }
 }
 if(ok&&patch){
  /* remainders of the energy identity and of the momentum (two time weights): to the held cells of the patch, by mass */
  /* The energy remainder is shared in proportion to the THERMAL ENERGY of the recipients (one common factor), not
   * their mass: next to a strong shock the held cells differ by many orders of magnitude in energy, and the exchange
   * that the two quadratures disagree about belongs to the cells that carry it; a cold cell cannot be driven to a
   * negative energy by its neighbours' share. The momentum remainder stays a uniform velocity change (by mass). */
  long double mg=0,ug=0,uh=0;for(int i=0;i<n;i++)if(held[i]&&depth[i]>=0){mg+=b[i].m;ug+=b[i].U;uh+=Ust[i];}
  if(mg>0&&uh>0&&sE<uh){
   const double dv[2]={(double)(-sP[0]/mg),(double)(-sP[1]/mg)},fe=(double)(1-sE/uh);
   for(int i=0;i<n;i++){
    if(!(held[i]&&depth[i]>=0))continue;
    Ust[i]*=fe;
    Ust[i]-=b[i].m*(vh[i][0]*dv[0]+vh[i][1]*dv[1]+.5*(dv[0]*dv[0]+dv[1]*dv[1]));vh[i][0]+=dv[0];vh[i][1]+=dv[1];
   }
   if(ug>0&&fabsl(sE/ug)>vp_region_e_max)vp_region_e_max=(double)fabsl(sE/ug);
   if(fabs(dv[0])>vp_region_p_max)vp_region_p_max=fabs(dv[0]);
   if(vp_region_patch_steps%200==0)fprintf(stderr,"[BLOCK_REGION] H=%.6g ticks %d | cells ticked %ld, slots %ld of %d | macro step = top/2^%d, estimated work %.3f | identity remainder %.3e = %.3e of the guard thermal energy | momentum remainder %.3e -> guard velocity change %.3e\n",
     H,N,nfresh,nt,n,seljump,selcost,(double)sE,ug>0?(double)(sE/ug):0,(double)sP[0],dv[0]);
  }else ok=0;
 }
 for(int i=0;i<n&&ok;i++){
  out[i]=cur[i];
  if(c->dynamic){out[i].W=Wst[i];out[i].fraction=out[i].W;out[i].fraction_valid=1;}
  out[i].v[0]=vh[i][0];out[i].v[1]=vh[i][1];out[i].U=Ust[i];
  if(!(out[i].U>0)||!isfinite(out[i].U)||!isfinite(out[i].W)||!isfinite(out[i].v[0]))ok=0;
 }
 if(ok&&K>0){vp_region_steps++;if(patch){vp_region_patch_steps++;vp_region_fresh+=nfresh;vp_region_slots+=nt;vp_region_jump[seljump<12?seljump:12]++;vp_region_work+=selcost;}}
 #undef HELD
 free(Ust);free(Wst);free(eprev);free(wfresh);free(pend);free(vh);free(ah);free(bound);free(depth);free(held);
 if(ok)*Hout=H;
 return ok;
}

int pv_interval_bounds(GfsVarPressureWorkspace*,const GfsVarPressureState*,const double*,double*,double*);
double pv_max_absolute_ratio(const GfsVarPressureWorkspace*,const GfsVarPressureState*);
int gfs_vp1d_set_reservoir_pressure(GfsVarPressureWorkspace*,double,double);

void contact_origin(GfsVarPressureWorkspace*,const GfsVarPressureState*);
unsigned long contact_count(GfsVarPressureWorkspace*);
void contact_endpoint(GfsVarPressureWorkspace*,GfsVarPressureState*);
void wall_values(GfsVarPressureWorkspace*,double*);
typedef struct {
 int n,side;
 double offset;
 GfsVarPressureConfig c;
 FvOriginalCase problem;
 GfsVarPressureWorkspace *workspace;
 GfsVarPressureState *base,*trial,*end,*half;
 GfsVarPressureRate *r0,*r1,*r2,*rh;
 double *weights,*next_weights,*left,*right,*original_m;
} Suite;

static int configure(Suite *s,const char *name,int side,int padding_factor){
 FvOriginalCase *sp=&s->problem;
 const char *names[]={"sod","blast","collision","shu","noh","lax","double_fan","contact","moving_contact"};
 int ids[]={0,BLAST,COLLISION,SHU_OSHER,NOH,LAX,DOUBLE_FAN,CONTACT_OPEN,MOVING_CONTACT_OPEN};
 int k=0;
 while(k<9 && strcmp(name,names[k])) k++;
 /* "wallslab" (toy of 2026-12-07, not a suite case): uniform gas rho = P = 1 in [0, 0.5] between two reflecting walls,
  * the slab 0.3 < x < 0.5 moves towards the upper wall at Mach 2; the 1D counterpart of analysis/wall_ic.py --half --step */
 const int slab=!strcmp(name,"wallslab");
 if((k==9&&!slab) || side<2 || padding_factor<1) return 0;
 if(slab) *sp=(FvOriginalCase){0,.5,{.3,.5},1.4,.15,{1,1,1},{0,2.3664319132398464,0},{1,1,1},2,1,1,0};
 else if(k==0) *sp=(FvOriginalCase){0,1,{.5,1},1.4,.2,{1,.125,1},{0,0,0},{1,.1,1},2,1,1,0};
 else if(!original_case(ids[k],sp)) return 0;
 double h=(sp->hi-sp->lo)/side,signal=0;
 for(int i=0;i<sp->regions;i++){
  double rho=sp->sinusoidal && i==1 ? .8 : sp->rho[i];
  signal=fmax(signal,fabs(sp->u[i])+sqrt(sp->gamma*sp->p[i]/rho));
 }
 int guard=padding_factor*((int)ceil(signal*sp->end/h)+4);
 int padl=sp->lower==GFS_FV_REFLECT?0:guard,padr=sp->upper==GFS_FV_REFLECT?0:guard;
 int n=s->n=side+padl+padr;
 s->offset=sp->lo-padl*h;s->side=side;
 int lower=padl?3:1,upper=padr?3:1;
 s->c=(GfsVarPressureConfig){.n=n,.bc={0x10000|lower|(upper<<8),1},.dynamic=!getenv("PV_ZERO_CONTROL"),.L={n*h,1},
       .gamma=sp->gamma,.kappa=.4,.power=.2,.pref=2.5,.pair_limit=.9,.gravity={0,0},.cfl=.2};
 s->workspace=gfs_var_pressure_create(&s->c);
 if(!s->workspace || !gfs_vp1d_set_reservoir_pressure(s->workspace,sp->p[0],sp->p[sp->regions-1])) return 0;
 #define ALLOC(field) if(!(s->field=calloc(n,sizeof(*s->field)))) return 0
 ALLOC(base);ALLOC(trial);ALLOC(half);ALLOC(rh);ALLOC(end);ALLOC(r0);ALLOC(r1);ALLOC(r2);ALLOC(weights);ALLOC(next_weights);
 ALLOC(left);ALLOC(right);ALLOC(original_m);
 #undef ALLOC
 for(int i=0;i<n;i++){s->base[i].x[0]=(i+.5)*h;s->base[i].x[1]=.5;}
 FILE *f=fopen("spec.json","wx");if(!f) return 0;
 fprintf(f,"{\"case\":\"%s\",\"lo\":%.17g,\"hi\":%.17g,\"target\":%.17g,\"gamma\":%.17g,\"n_physical\":%d,\"n_total\":%d,\"padding\":[%d,%d],\"weight_law\":\"all_site_clearance\",\"initial_W\":0,\"pair_geometry_cap\":1.0,\"CFL\":0.2,\"integrator\":\"SSPRK2\"}\n",name,sp->lo,sp->hi,sp->end,sp->gamma,side,n,padl,padr);fclose(f);
 return 1;
}

static int project(Suite *s){
 double h=s->c.L[0]/s->n, h2=h*h;
 for(int it=0;it<200;it++){
  if(!pv_interval_bounds(s->workspace,s->base,s->weights,s->left,s->right))return 0;
  double maxerr=0;
  for(int i=0;i<s->n;i++){
   LFIntervalState ic;
   if(!lf_interval_project(&s->problem,s->left[i]+s->offset,s->right[i]+s->offset,&ic))return 0;
   GfsVarPressureState *p=s->base+i;
   p->V=s->right[i]-s->left[i];p->m=(double)ic.mass;p->v[0]=(double)ic.velocity;
   p->P=(double)ic.pressure;p->U=p->P*p->V/(s->c.gamma-1);
   p->K=p->P*pow(p->V/p->m,s->c.gamma);p->W=s->weights[i];
   double w=s->c.kappa*s->c.kappa*h2*pow(p->P*p->V/(s->c.pref*h),s->c.power);
   s->next_weights[i]=0 /* Common initial weight. Subsequent stages evolve the fraction. */;
   maxerr=fmax(maxerr,fabs(p->W-s->next_weights[i])/h2);
   s->original_m[i]=p->m;
  }
  if(maxerr<1e-13)return 1;
  memcpy(s->weights,s->next_weights,s->n*sizeof(double));
 }
 return 0;
}
static int bounds(Suite *s){
 for(int i=0;i<s->n;i++)s->weights[i]=s->base[i].W;
 return pv_interval_bounds(s->workspace,s->base,s->weights,s->left,s->right);
}
static int dump(Suite *s,const char *name){
 if(!bounds(s)) return 0;
 FILE*f=fopen(name,"wx");if(!f)return 0;
 fprintf(f,"id,x,left,right,rho,p,u,m,W\n");
 for(int i=0;i<s->n;i++){
  GfsVarPressureState *p=s->base+i;
  fprintf(f,"%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",i,p->x[0]+s->offset,s->left[i]+s->offset,s->right[i]+s->offset,p->m/p->V,p->P,p->v[0],p->m,p->W);
 }return fclose(f)==0;
}
static double work(Suite *s,double left0,double right0){
 FvOriginalCase *p=&s->problem;
 double l=p->lower==GFS_FV_REFLECT?0:1.5*s->base[0].x[0]-.5*s->base[1].x[0]-left0;
 double r=p->upper==GFS_FV_REFLECT?0:1.5*s->base[s->n-1].x[0]-.5*s->base[s->n-2].x[0]-right0;
 return p->p[0]*l-p->p[p->regions-1]*r;
}
/* ADOPTED CONFIGURATION AS THE DEFAULT (user decision 2026-11-30: local ticks + metric split, on top of the unified
 * rules of 2026-11-29). A switch that the environment does not set takes the adopted value, so the program without
 * any of these variables runs the adopted algorithm in one dimension. A variable that is set wins: an earlier configuration is
 * reproduced by setting its switches explicitly (for example GFS_VAR_BLOCK_REGION=0, GFS_VAR_METRIC_SPLIT=0,
 * GFS_VAR_BLOCK_KDK=0). GFS_VAR_ARCHIVED_DEFAULTS=1 installs nothing (the archived behaviour of unset switches).
 * The same three new switches and values in the 1D, 2D and 3D codes. Since 2026-12-03 (user: adopted) the head-on
 * repulsion GFS_VAR_AV_SQUEEZE=2 is part of the default in the three codes, and so is the vertex-ball candidate search
 * of the cell construction in 2D and 3D (with the distance-resolved weight bound in 3D); the search does not change
 * the cells beyond round-off. */
static void gfs_var_adopted_defaults(void){
 static int done=0;if(done)return;done=1;
 const char*a=getenv("GFS_VAR_ARCHIVED_DEFAULTS");if(a&&!strcmp(a,"1"))return;
 static const char*kv[][2]={
  {"GFS_VAR_AV_SYMMETRIC","1"},{"GFS_VAR_AV_BOUND_IMPEDANCE","1"},{"GFS_VAR_FACE_BOUND_HESSIAN","1"},
  {"GFS_VAR_AV_PAIR_SIGNAL","1"},{"GFS_VAR_AV_IMPEDANCE_SPLIT","1"},{"GFS_VAR_OWNERSHIP_SCALE","1e9"},
  {"GFS_VAR_AV_FIT","1"},{"GFS_VAR_WEIGHT_PAIR_IMPEDANCE","1"},{"GFS_VAR_WEIGHT_LOCAL","8"},
  {"GFS_VAR_AV_NATIVE_FLOOR","0"},{"GFS_VAR_BOUND_COUPLED","1"},{"GFS_VAR_NO_CFL_RETRY","1"},
  {"GFS_VAR_PAIR_BLOCK","1"},{"GFS_VAR_WALL_APPROACH","0"},
  {"GFS_VAR_METRIC_SPLIT","2"},{"GFS_VAR_BLOCK_KDK","6"},{"GFS_VAR_BLOCK_REGION","3"},{"GFS_VAR_BLOCK_REJECT","1"},{"GFS_VAR_KIN_GEOM","1"},{"GFS_VAR_AV_SQUEEZE","2"}};
 for(size_t q=0;q<sizeof(kv)/sizeof(kv[0]);q++)setenv(kv[q][0],kv[q][1],0);
}
int main(int argc,char **argv){
 if(argc!=4)return 2;
 gfs_var_adopted_defaults();
 Suite s={0};
 if(!configure(&s,argv[1],atoi(argv[2]),atoi(argv[3]))||!project(&s))return 3;
 GfsVarPressureAudit initial={0};
 if(!gfs_var_pressure_evaluate(s.workspace,s.base,s.r0,&initial)||!dump(&s,"initial.csv"))return 4;
 double E0=initial.energy,energy=E0,t=0,target=getenv("SOD_ENDPOINT")?atof(getenv("SOD_ENDPOINT")):s.problem.end,maxE=0,maxPow=0,maxClosure=0,capMax=0,minU=HUGE_VAL,minV=HUGE_VAL;
 double left0=s.left[0],right0=s.right[s.n-1];
 int steps=0,retries=0,failed=0,last_failure=0,maxactive=0;
 int pair_id=-1;
 FILE *pair_out=NULL;
 const char *track=getenv("PV_TRACK_PAIR_LEFT_ID");
 if(track){
  char *end=NULL;long id=strtol(track,&end,10);
  if(!end || *end || id<0 || id+1>=s.n)return 8;
  pair_id=(int)id;pair_out=fopen("accepted_pair.csv","wx");if(!pair_out)return 8;
  fprintf(pair_out,"step,t,dt,distance,relative_v,relative_a,U0,U1,V0,V1,P0,P1,W0,W1,left_outer_d,right_outer_d\n");
 }
 FILE*wall=getenv("SUPPORT_WALL_AUDIT")?fopen("wall.csv","wx"):NULL;
 if(wall)fprintf(wall,"step,t,dt,x0,V0,v0,x1,W0,W1,P0,P1,acoustic,viscous,fraction_wall,volume,a_before,a_constraint,operator_dt\n");
 double *cellb=NULL,*cellsig=NULL;      /* GFS_VAR_BLOCK_REGION: per-cell bounds and signal bounds of the start state of a macro step */
 if(vp_block_levels()>=0&&vp_region_rings()>0){cellb=malloc(s.n*sizeof(double));cellsig=malloc(s.n*sizeof(double));
  if(!cellb||!cellsig||!gfs_var_cell_bounds(s.workspace,cellb)||!gfs_var_cell_signal(s.workspace,cellsig))return 4;}
 double block_start=0;
 int falling_bound=0,predicted_steps=0;
 int use_predictor=getenv("GFS_VAR_PRESSURE_RETRY_PREDICT") && !strcmp(getenv("GFS_VAR_PRESSURE_RETRY_PREDICT"),"1");
 GfsVarPressureAudit endpoint=initial;
 double previous_dt=0,previous_drop=0,slope=0;
 while(t<target){
  GfsVarPressureAudit a={0},b={0},c={0};
  for(int i=0;i<s.n;i++){
   GfsVarPressureState*p=s.base+i;
   p->K=(s.c.gamma-1)*p->U*pow(p->V,s.c.gamma-1)/pow(p->m,s.c.gamma);
  }
  a=endpoint;
  double dt=fmin(target-t,a.dt);int good=0;
  if(use_predictor && falling_bound && dt==a.dt){dt*=.5;predicted_steps++;}
  if(previous_drop>0 && previous_dt>0){
   double estimate=previous_drop+.5*(previous_dt+dt)*fmax(0,slope);
   double forecast=a.dt/(1+estimate);
   if(forecast<dt){dt=forecast;predicted_steps++;}
  }
  int used_bound=0;
  static int midpoint=-1;if(midpoint<0){const char*e=getenv("GFS_VAR_MIDPOINT");midpoint=e&&!strcmp(e,"1");}
  const int kdk=vp_block_levels();
  /* A macro step opened by the carried rates of the last tick (lazy) is repeated with the SAME opening: the carried
   * thermal rate and mechanical work belong to the state at which the rates in s.r0 were evaluated, and an attempt
   * overwrites them at its last tick. (Before 2026-12-01 a repeated attempt recomputed e = -P dV/dt from the base
   * state with rates of the tick state: energy defect after a rejection, e.g. 6e-10 in Noh, 1e-7 in the spline blast.) */
  static double *carry_e0=NULL,*carry_fv0=NULL;static int carry_n=0;
  static int lazy=0;const int lazy0=lazy;lazy=0;
  if(lazy0&&vp_carry_e){
   if(carry_n<s.n){free(carry_e0);free(carry_fv0);carry_e0=malloc(s.n*sizeof(double));carry_fv0=malloc(s.n*sizeof(double));carry_n=carry_e0&&carry_fv0?s.n:0;}
   if(carry_n>=s.n){memcpy(carry_e0,vp_carry_e,s.n*sizeof(double));memcpy(carry_fv0,vp_carry_fv,s.n*sizeof(double));}
  }
  for(int retry=0;kdk>=0&&retry<16;retry++){
   double H=0;
   static int cont=-1;
   if(cont<0){const char*e=getenv("GFS_VAR_BLOCK_CONTINUE");cont=!(e&&!strcmp(e,"0"));}
   if(lazy0&&retry>0&&carry_n<s.n){failed=5;break;}
   if(lazy0&&retry>0){memcpy(vp_carry_e,carry_e0,s.n*sizeof(double));memcpy(vp_carry_fv,carry_fv0,s.n*sizeof(double));}
   const int opened=lazy0;
   good=vp_kdk(s.workspace,&s.c,s.n,kdk,target-t,ldexp(1.,-retry),s.base,s.r0,&a,s.half,s.r1,&b,s.end,&H,opened,cellb,cellsig);
   gfs_var_face_horizon(s.workspace,0);
   /* GFS_VAR_BLOCK_REJECT=1 (same rule as 2D and 3D; switch, not the default): a macro step in which a cell used more
    * than half of its linear stability limit is repeated with half the steps */
   {static int rej=-1;if(rej<0){const char*e=getenv("GFS_VAR_BLOCK_REJECT");rej=e&&!strcmp(e,"1");}
    if(good&&rej&&retry<9&&vp_step_worst>1/(2*s.c.cfl)){good=0;}}
   /* no closing evaluation before the end time, unless the step used more than half of the linear stability limit
    * of a bound measured at one of its ticks, (tick)/(bound) > 1/(2 cfl) (as in 2D) */
   if(good&&cont&&H<(target-t)*(1-1e-12)&&vp_step_worst<=1/(2*s.c.cfl)){
    long double en=0;for(int i=0;i<s.n;i++)en+=s.end[i].U+.5L*s.end[i].m*(s.end[i].v[0]*s.end[i].v[0]+s.end[i].v[1]*s.end[i].v[1]);
    dt=H;memcpy(s.r0,s.r1,s.n*sizeof(*s.r0));c=b;c.energy=(double)en;lazy=1;break;
   }
   good=good && gfs_var_pressure_evaluate(s.workspace,s.end,s.r2,&c)==1;
   if(good){dt=H;memcpy(s.r0,s.r2,s.n*sizeof(*s.r0));b=c;break;}
   last_failure=c.failure?c.failure:b.failure;retries++;
  }
  /* the per-cell bounds of the evaluation that opens the next macro step (the closing one, or the last tick) */
  if(cellb&&good&&!(gfs_var_cell_bounds(s.workspace,cellb)&&gfs_var_cell_signal(s.workspace,cellsig))){failed=5;break;}
  for(int retry=0;kdk<0&&midpoint&&retry<16;retry++){
   if(!(t+dt>t))break;
   gfs_var_face_horizon(s.workspace,.5*dt);
   if(!gfs_var_pressure_evaluate(s.workspace,s.base,s.rh,&a)){last_failure=a.failure;retries++;dt*=.5;continue;}
   if(dt>a.dt*(1+1e-12)){dt=a.dt;continue;}
   good=vp_mid(s.n,&s.c,s.base,s.base,s.rh,.5*dt,s.half);
   if(good)contact_endpoint(s.workspace,s.half);
   gfs_var_face_horizon(s.workspace,dt);
   contact_origin(s.workspace,s.base);
   /* GFS_VAR_NO_CFL_RETRY=1 (same rule as 2D/3D): the step chosen from the start state is not repeated when
    * the half-step bound is smaller; real failures still halve. */
   static int no_cfl_retry=-1;if(no_cfl_retry<0){const char*e=getenv("GFS_VAR_NO_CFL_RETRY");no_cfl_retry=e&&!strcmp(e,"1");}
   int stage_status=good?gfs_var_pressure_evaluate_trial(s.workspace,s.half,s.r1,&b,no_cfl_retry?0:dt):0;
   contact_origin(s.workspace,NULL);
   good=stage_status==1 && (no_cfl_retry || dt<=b.dt*(1+1e-12));
   good=good && vp_mid(s.n,&s.c,s.base,s.half,s.r1,dt,s.end);
   if(good)contact_endpoint(s.workspace,s.end);
   gfs_var_face_horizon(s.workspace,0);
   good=good && gfs_var_pressure_evaluate(s.workspace,s.end,s.r2,&c)==1;
   if(good)break;
   last_failure=c.failure?c.failure:b.failure;
   retries++;
   if(!used_bound && (stage_status==-1 || (stage_status==1 && dt>b.dt*(1+1e-12))) && b.dt>0 && b.dt<dt){
    dt=nextafter(b.dt,0);used_bound=1;
   }else dt*=.5;
  }
  for(int retry=0;kdk<0&&!midpoint&&retry<16;retry++){
   if(!(t+dt>t))break;
   gfs_var_face_horizon(s.workspace,dt);
   if(!gfs_var_pressure_evaluate(s.workspace,s.base,s.r0,&a)){last_failure=a.failure;retries++;dt*=.5;continue;}
   if(dt>a.dt*(1+1e-12)){dt=a.dt;continue;}
   good=gfs_vp_stage(s.n,&s.c,s.base,s.base,s.r0,dt,1,s.r0,s.trial);
   if(good)contact_endpoint(s.workspace,s.trial);
   GfsVarPressureAudit half_audit={0};
   gfs_var_face_horizon(s.workspace,.5*dt);
   good=good && gfs_var_pressure_evaluate(s.workspace,s.base,s.rh,&half_audit);
   good=good && gfs_vp_stage(s.n,&s.c,s.base,s.base,s.rh,.5*dt,1,s.rh,s.half);
   if(good)contact_endpoint(s.workspace,s.half);
   gfs_var_face_horizon(s.workspace,dt);
   contact_origin(s.workspace,s.half);
   int stage_status=good?gfs_var_pressure_evaluate_trial(s.workspace,s.trial,s.r1,&b,dt):0;
   contact_origin(s.workspace,NULL);
   good=stage_status==1;
   good=good && dt<=b.dt*(1+1e-12);
   good=good && finish_intervals(s.n,&s.c,s.base,s.trial,s.half,s.rh,s.r1,dt,s.end);
   if(good)contact_endpoint(s.workspace,s.end);
   gfs_var_face_horizon(s.workspace,0);
   good=good && gfs_var_pressure_evaluate(s.workspace,s.end,s.r2,&c)==1;
   if(good)break;
   last_failure=c.failure?c.failure:b.failure;
   retries++;
   if(!used_bound && (stage_status==-1 || (stage_status==1 && dt>b.dt*(1+1e-12))) && b.dt>0 && b.dt<dt){
    dt=nextafter(b.dt,0);used_bound=1;
   }else dt*=.5;
  }
  if(!good){failed=2;break;}
  GfsVarPressureState*tmp=s.base;s.base=s.end;s.end=tmp;
  double observed=fmax(0.,(a.dt-b.dt)/dt);
  slope=previous_dt>0?(observed-previous_drop)/(.5*(previous_dt+dt)):0;
  previous_drop=observed;previous_dt=dt;endpoint=c;
  falling_bound=b.dt<a.dt/(1+1e-12);
  t+=dt;steps++;energy=c.energy;
  if(wall && (steps<5 || steps%32==0 || t==target)){
   double vals[7];wall_values(s.workspace,vals);
   fprintf(wall,"%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g",steps,t,dt,s.base[0].x[0],s.base[0].V,s.base[0].v[0],s.base[1].x[0],s.base[0].W,s.base[1].W,s.base[0].P,s.base[1].P);
   for(int z=0;z<7;z++)fprintf(wall,",%.17g",vals[z]);
   fputc('\n',wall);
  }
  if(pair_out){
   int i=pair_id,j=pair_id+1;
   GfsVarPressureState*l=s.base+i,*r=s.base+j;
   fprintf(pair_out,"%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",steps,t,dt,r->x[0]-l->x[0],r->v[0]-l->v[0],s.r2[j].force[0]/r->m-s.r2[i].force[0]/l->m,l->U,r->U,l->V,r->V,l->P,r->P,l->W,r->W,i==0?NAN:l->x[0]-s.base[i-1].x[0],j+1==s.n?NAN:s.base[j+1].x[0]-r->x[0]);
  }
  maxE=fmax(maxE,fabs(energy-E0-work(&s,left0,right0))/fabs(E0));
  capMax=fmax(capMax,pv_max_absolute_ratio(s.workspace,s.base));
  maxPow=fmax(maxPow,fmax(fabs(a.power_defect),fmax(fabs(b.power_defect),fabs(c.power_defect))));
  maxClosure=fmax(maxClosure,fmax(a.closure,fmax(b.closure,c.closure)));
  maxactive=fmax(maxactive,fmax(a.active,fmax(b.active,c.active)));
  for(int i=0;i<s.n;i++){minU=fmin(minU,s.base[i].U);minV=fmin(minV,s.base[i].V);}
  if(steps==1 || steps%1024==0){
   double nearest=HUGE_VAL;
   int owner=-1;
   for(int i=1;i<s.n;i++){
    double gap=s.base[i].x[0]-s.base[i-1].x[0];
    if(gap<nearest){nearest=gap;owner=i-1;}
   }
   fprintf(stderr,"[ACCEPT] step=%d t=%.17g dt=%.17g accepted_cfl=%.17g closest=%d gap=%.17g cap=%.17g retries=%d\n",steps,t,dt,c.dt,owner,nearest,capMax,retries);
   if(steps%1024==0){
    double h0=s.c.L[0]/s.n;
    if(nearest < h0*1.e-9 && t-block_start < 1.e-10*target){
     FILE*record=fopen("stall.json","wx");
     if(!record)return 7;
     fprintf(record,"{\"time\":%.17g,\"dt\":%.17g,\"h0\":%.17g,\"separation\":%.17g,\"separation_h\":%.17g,\"pair\":[%d,%d],\"volume_h\":[%.17g,%.17g],\"W_h2\":[%.17g,%.17g],\"pressures\":[%.17g,%.17g],\"relative_velocity\":%.17g,\"relative_acceleration\":%.17g,\"volume_rate\":[%.17g,%.17g],\"step_count\":%d,\"last_1024_advance\":%.17g}\n",t,dt,h0,nearest,nearest/h0,owner,owner+1,s.base[owner].V/h0,s.base[owner+1].V/h0,s.base[owner].W/(h0*h0),s.base[owner+1].W/(h0*h0),s.base[owner].P,s.base[owner+1].P,s.base[owner+1].v[0]-s.base[owner].v[0],s.r2[owner+1].force[0]/s.base[owner+1].m-s.r2[owner].force[0]/s.base[owner].m,s.r2[owner].Vdot,s.r2[owner+1].Vdot,steps,t-block_start);
     fclose(record);failed=4;break;
    }
    block_start=t;
   }
   fflush(stderr);
  }
  if(steps>=(getenv("SUPPORT_STEP_BUDGET")?atoi(getenv("SUPPORT_STEP_BUDGET")):1000000)){failed=3;break;}
 }
 if(!dump(&s,"final.csv"))return 5;
 double dm=0;for(int i=0;i<s.n;i++)dm=fmax(dm,fabs(s.base[i].m-s.original_m[i]));
 FILE*f=fopen("result.json","wx");if(!f)return 6;
 fprintf(f,"{\"time\":%.17g,\"target\":%.17g,\"failed\":%d,\"last_rejection_operator_code\":%d,\"steps\":%d,\"retries\":%d,\"predicted_steps\":%d,\"energy_initial\":%.17g,\"energy_final\":%.17g,\"boundary_work\":%.17g,\"energy_relative_with_boundary_max\":%.17g,\"power_defect_max\":%.17g,\"weight_closure_max\":%.17g,\"pair_cap_ratio_max\":%.17g,\"max_active_cells\":%d,\"cell_mass_change_max\":%.17g,\"minimum_U\":%.17g,\"minimum_V\":%.17g}\n",t,target,failed,last_failure,steps,retries,predicted_steps,E0,energy,work(&s,left0,right0),maxE,maxPow,maxClosure,capMax,maxactive,dm,minU,minV);fclose(f);
 if(cellb){
  fprintf(stderr,"[BLOCK_REGION total] macro steps %ld with a patch %ld | evaluations in ticks %ld of which patch ticks %ld | mean inner cells %.1f mean slots %.1f of %d | mean estimated work of a patch step %.3f | largest identity remainder / guard thermal energy %.3e largest guard velocity change %.3e\n",
   vp_region_steps,vp_region_patch_steps,vp_region_ticks,vp_region_patch_ticks,vp_region_patch_steps?(double)vp_region_fresh/vp_region_patch_steps:0,vp_region_patch_steps?(double)vp_region_slots/vp_region_patch_steps:0,s.n,
   vp_region_patch_steps?vp_region_work/vp_region_patch_steps:0,vp_region_e_max,vp_region_p_max);
  fprintf(stderr,"[BLOCK_REGION jumps] patch steps by j (macro step = top/2^j):");
  for(int j=0;j<13;j++)fprintf(stderr," %ld",vp_region_jump[j]);
  fprintf(stderr,"\n");
 }
 fprintf(stderr,"[contact count] %lu\n",contact_count(s.workspace));
 if(pair_out)fclose(pair_out);
 gfs_var_pressure_destroy(s.workspace);
 return failed?7:0;
}

