#include "../../ext/material_work/thermal.h"
#include "../gfs_variational_pressure2d.h"
#include <limits.h>
#include "gfs_variational_pressure_cylinder_native.inc"
/* Isolated mean-state pressure-holonomic branch. The native MPI wrapper,
 * k-section ownership, checkpoint payload, and outer time/output loop are
 * shared. The historical material/Riemann step below is not changed.
 * Entropy K is primary: applying the total-E Euler predictor would introduce
 * -dt^2 |F|^2/(2m) into a cold static cell's internal energy. SSPRK2 applied
 * to (x,v,K) instead has its ordinary, measured second-order energy error.
 * No energy repair, weight inertia, mass exchange, or Riemann call is used. */
void gfs_var_face_horizon(GfsVarPressureWorkspace*,double);
void gfs_var_diffusion_horizon(double);
/* step over which the diffusive rates of a whole-mesh evaluation are applied at most (2026-12-05): twice the last macro
 * step; the next macro step is limited to it. 0 until the first block step has ended. */
static double gfs_vp_dh_macro=0;
#include "../gfs_variational_energy_stage.h"
int gfs_var_set_extensive(GfsVarPressureWorkspace*,int);
#include "../gfs_material_diffusion.h"
void gfs_var_dye_origin(GfsVarPressureWorkspace*,const double*);
extern void gfs_var_stage_origin(GfsVarPressureWorkspace*,const GfsVarPressureState*);
extern int gfs_var_centred_power2d(GfsVarPressureWorkspace*,const GfsVarPressureState*,GfsVarPressureState*,
                                   const GfsVarPressureRate*,double,double*);
extern int gfs_var_slip_apply(GfsVarPressureWorkspace*,GfsVarPressureState*,double);
static int gfs_vp_slip(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_SLIP_FLUX");v=e&&atoi(e)>0;}return v;}
static GfsVarPressureWorkspace *gfs_vp_centred_w=NULL;
static int gfs_vp_centred(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_CENTERED_WORK");v=e&&!strcmp(e,"1");}return v;}
/* cells prescribed by the runner (set before each step; NULL = none): their update is replaced afterwards
 * (gfs_vp_prescribe), so it is not computed or checked here */
static const unsigned char *gfs_vp_stage_skip=NULL;
/* Gravitational force of the state whose rates are passed to gfs_vp_stage (NULL = no gravity). The thermal
 * energy closes the kinetic energy of the hydrodynamic force only: U_new - U = h (Udot + (v_a - v_b - dv/2).F_hyd),
 * so that U + (kinetic energy gained from F_hyd) changes by exactly h x (the hydrodynamic power at state a).
 * The work of gravity along the step is exchanged with the potential energy by the kick itself. With the total
 * force in that term (before 2026-11-27) the second-order kinetic energy of the gravitational kick, h^2 F^2/2m,
 * was taken from U: negligible in RT, larger than U in a cold Kepler disc. */
extern int gfs_var_gravity_force(const GfsVarPressureWorkspace*,double (*)[2]);
static const double (*gfs_vp_stage_gravity)[2]=NULL;
static int gfs_vp_stage(int n,const GfsVarPressureConfig*c,
 const GfsVarPressureState*b,const GfsVarPressureState*a,
 const GfsVarPressureRate*r,double h,int stage,int extensive,const GfsVarPressureRate *first_rates,GfsVarPressureState*out){
 double *centred=NULL;
 if(gfs_vp_centred()){
  centred=malloc((size_t)n*sizeof(double));
  if(!centred||!gfs_vp_centred_w||!gfs_var_centred_power2d(gfs_vp_centred_w,b,(GfsVarPressureState*)a,r,h,centred)){free(centred);return 0;}
 }
 for(int i=0;i<n;i++){
  out[i]=b[i];
  if(gfs_vp_stage_skip&&gfs_vp_stage_skip[i])continue;
  /* bc 2 = open direction with prescribed exterior samples (cylinder): the generator is not wrapped or
   * confined; entry and exit are handled by the boundary transport at acceptance. */
  if(!extensive||!c->dynamic||(c->bc[0]!=0&&c->bc[0]!=2)||(c->bc[1]!=0&&c->bc[1]!=1)){free(centred);return 0;}
  double power=centred?centred[i]:-a[i].P*r[i].Vdot+(a[i].U/a[i].K)*r[i].Kdot;
  int wall_hit=0;
  for(int d=0;d<2;d++){
     const double dq=h*a[i].v[d],dv=h*r[i].force[d]/b[i].m;
     if(fabs(dq)>=.5*c->L[d]){free(centred);return 0;}
     double q=b[i].x[d]+dq;
     if(c->bc[d]==0)out[i].x[d]=q-c->L[d]*floor(q/c->L[d]);
     else if(c->bc[d]==2)out[i].x[d]=q;
     else{
       /* reflecting wall: a generator that reaches it is reflected (position mirrored, normal velocity reversed
        * after the kick below; kinetic energy unchanged, the wall takes the momentum). GFS_VAR_WALL_REFLECT=0:
        * the step fails as before 2026-11-27. */
       if(!(q>0 && q<c->L[d])){
        static int reflect=-1;if(reflect<0){const char*e=getenv("GFS_VAR_WALL_REFLECT");reflect=!(e&&!strcmp(e,"0"));}
        const double qr=q<=0?-q:2*c->L[d]-q;
        if(!reflect||!(qr>0&&qr<c->L[d])){free(centred);return 0;}
        q=qr;wall_hit=d+1;
       }
       out[i].x[d]=q;
     }
     out[i].v[d]=b[i].v[d]+dv;
     if(!centred)power+=(a[i].v[d]-b[i].v[d]-.5*dv)*(r[i].force[d]-(gfs_vp_stage_gravity?gfs_vp_stage_gravity[i][d]:0));
  }
  if(wall_hit){out[i].v[wall_hit-1]=-out[i].v[wall_hit-1];static long hits=0;if(hits++%1000==0)fprintf(stderr,"[VAR_WALL_REFLECT] cell %d at (%.6g,%.6g) v_n %.4g (event %ld)\n",i,out[i].x[0],out[i].x[1],out[i].v[wall_hit-1],hits);}
  out[i].U=b[i].U+h*power;
  out[i].W=b[i].W+h*r[i].Wdot;
  out[i].fraction=out[i].W;out[i].fraction_valid=1;
  if(!(out[i].U>0&&isfinite(out[i].U)&&isfinite(out[i].W))){
   fprintf(stderr,"[VAR_STAGE_FAIL] stage %d cell %d at (%.6g,%.6g): U %.6g -> %.6g (h=%.4g, -P Vdot=%.4g, heat-work=%.4g, kinetic correction=%.4g)\n",stage,i,b[i].x[0],b[i].x[1],b[i].U,out[i].U,h,
     -a[i].P*r[i].Vdot,(a[i].U/a[i].K)*r[i].Kdot,power+a[i].P*r[i].Vdot-(a[i].U/a[i].K)*r[i].Kdot);
   free(centred);return 0;}
  if(!(out[i].K>0)||!isfinite(out[i].K)||!isfinite(out[i].v[0])||!isfinite(out[i].v[1])){free(centred);return 0;}
 }
 free(centred);
 return 1;
}
/* GFS_VAR_PRESCRIBED_ORBIT_ID=a, GFS_VAR_PRESCRIBED_STATIC_ID=b (with the central potential GFS_VAR_CENTRAL_GM,
 * _CX, _CY, _EPS of the operator): cells with particle id >= a are not evolved. Ids in [a,b) follow the exact
 * circular orbit of the softened potential with their thermal state and weight unchanged (the stationary
 * solution of a pressure-uniform disc); ids >= b stay at rest (padding of the empty parts of the box). They
 * bound the evolved cells by prescribed data and do not limit the step (gfs_var_bound_mask). */
extern void gfs_var_bound_mask(const unsigned char*);
static int gfs_vp_prescribed_kind(long long id){
 static int on=-1;static long long orbit,fixed;
 if(on<0){
  const char*a=getenv("GFS_VAR_PRESCRIBED_ORBIT_ID"),*z=getenv("GFS_VAR_PRESCRIBED_STATIC_ID");
  orbit=a?atoll(a):LLONG_MAX;fixed=z?atoll(z):LLONG_MAX;on=a||z;
 }
 return !on?0:id>=fixed?2:id>=orbit?1:0;
}
/* Weight rate of a cell on a prescribed analytic orbit: its own evaluated rate times a factor that falls linearly
 * to zero over GFS_VAR_PRESCRIBED_TAPER (default 0.1) towards the static padding, whose cells are at rest
 * (GFS_VAR_PRESCRIBED_RMIN / _RMAX: radii where the padding begins; unset: factor 1). Next to the evolved cells
 * the ring then behaves like them; next to the padding (an artificial shear layer) the weights stay frozen. */
static double gfs_vp_ring_factor(const GfsVarPressureState*b){
 static int on=-1;static double cx,cy,r0,r1,dl;
 if(on<0){const char*x=getenv("GFS_VAR_CENTRAL_CX"),*y=getenv("GFS_VAR_CENTRAL_CY"),*a=getenv("GFS_VAR_PRESCRIBED_RMIN"),*c=getenv("GFS_VAR_PRESCRIBED_RMAX"),*t=getenv("GFS_VAR_PRESCRIBED_TAPER");
  cx=x?atof(x):0;cy=y?atof(y):0;r0=a?atof(a):0;r1=c?atof(c):0;dl=t?atof(t):.1;on=a&&c&&dl>0;}
 if(!on)return 1;
 const double R=hypot(b->x[0]-cx,b->x[1]-cy),f=fmin(R-r0,r1-R)/dl;
 return f<=0?0:f>=1?1:f;
}
static int gfs_vp_prescribe(int n,const unsigned char*kind,const GfsVarPressureState*b,GfsVarPressureState*o,double h){
 static int on=-1;static double gm,cx,cy,eps,radial;
 if(on<0){
  const char*g=getenv("GFS_VAR_CENTRAL_GM"),*x=getenv("GFS_VAR_CENTRAL_CX"),*y=getenv("GFS_VAR_CENTRAL_CY"),*e=getenv("GFS_VAR_CENTRAL_EPS"),*q=getenv("GFS_VAR_PRESCRIBED_RADIAL");
  gm=g?atof(g):0;cx=x?atof(x):0;cy=y?atof(y):0;eps=e?atof(e):0;radial=q?atof(q):0;on=1;
 }
 if(!kind)return 0;
 int count=0;
 for(int i=0;i<n;i++){
  if(!kind[i])continue;
  o[i]=b[i];count++;
  if(kind[i]==1&&radial>0){      /* GFS_VAR_PRESCRIBED_RADIAL=u: cold radial inflow towards the centre at speed u (Noh exterior) */
   const double dx=b[i].x[0]-cx,dy=b[i].x[1]-cy,r=hypot(dx,dy),f=r>radial*h?1-radial*h/r:0;
   o[i].x[0]=cx+f*dx;o[i].x[1]=cy+f*dy;o[i].v[0]=r>0?-radial*dx/r:0;o[i].v[1]=r>0?-radial*dy/r:0;
  }else if(kind[i]==1){
   const double dx=b[i].x[0]-cx,dy=b[i].x[1]-cy,q=dx*dx+dy*dy+eps*eps,om=sqrt(gm/(q*sqrt(q))),c=cos(om*h),sn=sin(om*h);
   const double X=c*dx-sn*dy,Y=sn*dx+c*dy;
   o[i].x[0]=cx+X;o[i].x[1]=cy+Y;o[i].v[0]=-om*Y;o[i].v[1]=om*X;
  }else{o[i].v[0]=o[i].v[1]=0;}
  o[i].fraction=o[i].W;o[i].fraction_valid=1;
 }
 return count;
}
/* GFS_VAR_BLOCK_KDK=L (2026-11-27, user proposal): block time steps with kick-drift-kick.
 * One call advances one synchronised macro step H = N h_f, N = 2^Lmax <= 2^L; H = min(2^L x smallest bound, cap),
 * h_f <= smallest bound. Two classes of cells:
 *   - cells at the tick h_f: every cell when the whole mesh is evaluated at every tick; with a patch
 *     (GFS_VAR_BLOCK_REGION=K) the inner cells of the patch around the cells whose bound is below H;
 *   - held cells (all others when a patch is used): one step H.
 * Every tick ALL generators drift with their half-kicked velocity; the operator is evaluated at the state predicted
 * to the tick (velocity, U and W half a tick ahead of their accumulated values; held cells: linear prediction from
 * the start of the macro step); U and W take the fresh rates with trapezoid weights; the kick closes the step of the
 * cell and opens the next.
 * Energy: the operator gives sum(Udot + F_hyd.v) = 0 identically at every evaluated state. The thermal energy of a
 * cell takes weight x Udot; the mechanical work weight x F_hyd.v goes to an account of the cell from which its kicks
 * take their change of kinetic energy (hydrodynamic part); the remainder (second order) is added to the thermal
 * energy of the same cell when its step ends, so total energy is exact; gravity exchanges with the potential in the
 * drift. Gravity at the generator (GFS_VAR_GRAVITY_AT_GENERATOR=1) is integrated inside the drift of every cell,
 * uniform field exactly, central potential with kick-drift-kick substeps <= eta / (orbital frequency)
 * (GFS_VAR_BLOCK_KDK_ETA, default 0.003); the kicks then carry the hydrodynamic force only.
 * Steps are chosen at the start of the macro step and not changed inside it; the largest (step)/(bound measured at
 * a tick) is reported and decides whether the step gets a closing evaluation (continuous ticks, below). */
extern int gfs_var_cell_bounds(const GfsVarPressureWorkspace*,double*);
extern int gfs_var_level_limit(const GfsVarPressureWorkspace*,int*);
extern int gfs_var_cell_signal(const GfsVarPressureWorkspace*,double*);
#include "gfs_variational_pressure_region_native.inc"
#include "gfs_variational_pressure_mpiblock.inc"
#include "gfs_variational_pressure_dist.inc"
/* Continuous ticks (GFS_VAR_BLOCK_CONTINUE, default on): the evaluation that closes the last tick of a macro step
 * (state predicted to the tick) also opens the first tick of the next one, exactly as it does between two ticks
 * inside a macro step; the corrected state is evaluated only when the step ends at a stop or output time. The
 * thermal rate and the mechanical work of that evaluation are carried here. */
static double *gfs_vp_carry_e=NULL,*gfs_vp_carry_fv=NULL;static int gfs_vp_carry_n=0,gfs_vp_carry_on=0;
static GfsVarPressureState *gfs_vp_carry_state=NULL;static int gfs_vp_carry_state_n=0;      /* the state of that evaluation (start of the slow part of a patch step) */
static double gfs_vp_worst_info[8];      /* v241 print only: cell of the worst ratio (index, x, y, V, m, step, bound, held) */
static double gfs_vp_step_worst=0;      /* largest (own step)/(bound measured at a tick) of the last macro step */
/* GFS_VAR_CONTACT_ELASTIC=1 (TEST, 2026-12-06, Astra consultation 8): a generator that ended a drift inside the polygon
 * is placed at the mirror image of its overshoot (as gfs_fixed_cylinder_contact: the end point of a straight drift
 * reflected elastically at that facet) and its normal velocity is REFLECTED, v+ = v - 2 (v.n) n, instead of removed:
 * no kinetic energy is lost, the wall takes the impulse. Default: the inelastic rule of the header. Both rules book the
 * impulse that the wall receives, -sum m (v+ - v-), per macro step ([WALL_CONTACT], with GFS_VAR_WALL_FORCE). */
static double gfs_vp_contact_imp[2]={0,0};static long gfs_vp_contact_n=0;
static int gfs_vp_contact_elastic(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_CONTACT_ELASTIC");v=e&&!strcmp(e,"1");}return v;}
#define GFS_VP_CYL_SKIP2 ((.5+1e-9)*(.5+1e-9))
static int gfs_vp_cylinder_contact_elastic(double*x,double*y,double*vx,double*vy);
/* contact of generator i at tick k (v214: shared by the tick loop and the replay of the lazy held cells); returns 0, or
 * the failure code (7: contact routine failed, 3: thermal energy not positive) */
static int gfs_vp_tick_contact(int elastic,int i,int k,int heldi,double hf,const double*hi,GfsVarPressureState*cur,double (*vh)[2],double (*ah)[2],double*Ust,const double*eprev);
static int gfs_vp_cylinder_contact_elastic(double*x,double*y,double*vx,double*vy){
 if(!isfinite(*x)||!isfinite(*y)||!isfinite(*vx)||!isfinite(*vy))return 0;
 if(gfs_fixed_cylinder_outside_box(*x,*y))return 1;
 int face;double n[2],gap=gfs_fixed_cylinder_gap(*x,*y,&face,n);
 if(gap>=0)return 1;
 *x=fma(-2*gap,n[0],*x);*y=fma(-2*gap,n[1],*y);
 const double vn=*vx*n[0]+*vy*n[1];
 if(vn<0){*vx-=2*vn*n[0];*vy-=2*vn*n[1];}
 double qn[2];int q;
 if(gfs_fixed_cylinder_gap(*x,*y,&q,qn)<0){
  if(fabs(n[0])>=fabs(n[1]))*x=nextafter(*x,n[0]>0?HUGE_VAL:-HUGE_VAL);
  else *y=nextafter(*y,n[1]>0?HUGE_VAL:-HUGE_VAL);
 }
 return gfs_fixed_cylinder_gap(*x,*y,&q,qn)>=0;
}
/* GFS_VAR_WALL_REFLECT=f (TEST, user 2026-12-07: "reflect when it comes within some distance of the wall"; default 0 = off):
 * a generator outside the solid but closer to it than f sqrt(V) (its own cell length) that moves towards it has its normal
 * velocity reflected, v+ = v - 2 (v.n) n, at its position (no displacement): elastic, the wall takes the impulse 2 m v.n
 * (booked as the contact impulse), the kinetic energy is unchanged. Inside the solid the contact rule below applies. */
static double gfs_vp_wall_reflect(void){static double v=-1;if(v<0){const char*e=getenv("GFS_VAR_WALL_REFLECT");v=e?atof(e):0;if(!(v>0)||!isfinite(v))v=0;}return v;}
static int gfs_vp_tick_contact(int elastic,int i,int k,int heldi,double hf,const double*hi,GfsVarPressureState*cur,double (*vh)[2],double (*ah)[2],double*Ust,const double*eprev){
 const double fr=gfs_vp_wall_reflect(),del=fr>0&&cur[i].V>0?fr*sqrt(cur[i].V):0;
 /* 2026-12-06 (v213): a generator outside the circle through the polygon vertices (radius 0.5 about (2.5, 2)) with a
  * margin of 1e-9 is outside the convex polygon, where the contact routine returns without a change: skip the call */
 {const double dx=cur[i].x[0]-2.5,dy=cur[i].x[1]-2.,r2=dx*dx+dy*dy;
  if(!(del>0)){if(r2>GFS_VP_CYL_SKIP2&&r2<HUGE_VAL&&isfinite(vh[i][0])&&isfinite(vh[i][1]))return 0;}
  else{const double rs=.5+del+1e-9;if(r2>rs*rs&&r2<HUGE_VAL&&isfinite(vh[i][0])&&isfinite(vh[i][1]))return 0;}}
 const double before=.5*cur[i].m*(vh[i][0]*vh[i][0]+vh[i][1]*vh[i][1]),v0[2]={vh[i][0],vh[i][1]};
 int shell=0;
 if(del>0&&isfinite(cur[i].x[0])&&isfinite(cur[i].x[1])&&!gfs_fixed_cylinder_outside_box(cur[i].x[0],cur[i].x[1])){
  int face;double nn[2];const double gap=gfs_fixed_cylinder_gap(cur[i].x[0],cur[i].x[1],&face,nn);
  if(gap>=0&&gap<del){shell=1;const double vn=vh[i][0]*nn[0]+vh[i][1]*nn[1];if(vn<0){vh[i][0]-=2*vn*nn[0];vh[i][1]-=2*vn*nn[1];}}}
 if(!shell&&!(elastic?gfs_vp_cylinder_contact_elastic:gfs_fixed_cylinder_contact)(&cur[i].x[0],&cur[i].x[1],&vh[i][0],&vh[i][1]))return 7;
 if(shell)elastic=1;      /* bookkeeping of an elastic change (de = 0 up to rounding) */
 if(vh[i][0]!=v0[0]||vh[i][1]!=v0[1]){gfs_vp_contact_n++;for(int d=0;d<2;d++)gfs_vp_contact_imp[d]-=cur[i].m*(vh[i][d]-v0[d]);}
 const double de=.5*cur[i].m*(vh[i][0]*vh[i][0]+vh[i][1]*vh[i][1])-before;
 if(elastic){if(vh[i][0]!=v0[0]||vh[i][1]!=v0[1]){Ust[i]-=de;      /* de = 0 up to rounding */
   const double tau=(heldi?k:1)*hf-.5*hi[i];for(int d=0;d<2;d++)cur[i].v[d]=vh[i][d]+ah[i][d]*tau;cur[i].U=(heldi?cur[i].U-de:Ust[i]+.5*hf*eprev[i]);
   if(!(cur[i].U>0))return 3;}}
 else if(de!=0){Ust[i]-=de;cur[i].U=Ust[i]+.5*hf*eprev[i];for(int d=0;d<2;d++)cur[i].v[d]=vh[i][d]+.5*hf*ah[i][d];
  if(!(cur[i].U>0))return 3;}
 return 0;
}
/* v215: a lazy held cell whose ticks 1..N-1 cannot wrap (periodic), bounce (reflecting wall) or touch the body (the
 * travel H|v| plus a slack of 1e-9 for the rounding of the N additions keeps it inside [0, 0.999 L), (0, L) and outside
 * the circle of the contact skip) replays only the additions of its drift and the checks of its predicted U and W */
static int gfs_vp_replay_fast(const GfsVarPressureConfig*c,int cyl,const double x[2],const double v[2],double H,double del){      /* del: shell of GFS_VAR_WALL_REFLECT (0 = off) */
 if(!isfinite(v[0])||!isfinite(v[1])||!isfinite(x[0])||!isfinite(x[1]))return 0;
 for(int d=0;d<2;d++){const double r=H*fabs(v[d])+1e-9,L=c->L[d];
  if(c->bc[d]==0){if(!(x[d]-r>=0&&x[d]+r<.999*L))return 0;}
  else if(c->bc[d]==1){if(!(x[d]-r>0&&x[d]+r<L))return 0;}}
 if(cyl){const double dx=x[0]-2.5,dy=x[1]-2.;if(!(sqrt(dx*dx+dy*dy)-H*hypot(v[0],v[1])-1e-9>.5+2e-9+del))return 0;}
 return 1;
}
static int gfs_vp_block_levels(void){static int v=-2;if(v==-2){const char*e=getenv("GFS_VAR_BLOCK_KDK");v=e?atoi(e):-1;if(v>12)v=12;}return v;}
static int gfs_vp_block_kdk(treevorostressrk4particletype*p,GfsVarPressureWorkspace*w,const GfsVarPressureConfig*c,int n,int Lreq,double cap,double shrink,
 const GfsVarPressureState*b,const GfsVarPressureRate*r0,const GfsVarPressureAudit*a0,double (*grav0)[2],int has_gravity,const unsigned char*skip,
 GfsVarPressureState*cur,GfsVarPressureRate*rk,GfsVarPressureAudit*ak,double (*gk)[2],GfsVarPressureState*out,double*Hout,
 int scalar,const double*dye0,double*dc,double*dye_stage,const double*vtarget,SimParameters*cyl,double cyl_power0,double*cyl_work){
 /* cyl != NULL (flow past the solid body, exterior samples): no patch; after every drift a generator that reached
  * the solid is stopped there (its lost kinetic energy becomes heat of the cell) and the exterior samples are set
  * for the time of the tick; the power of the exterior of every evaluation is integrated with the tick weights
  * into *cyl_work (cyl_power0 = that power at the start state). */
 /* passive scalar (dye): a first-order variable; every cell takes the rate of every tick (trapezoid in time), the
  * value handed to the operator is predicted to the tick; dc returns the mean rate of the macro step */
 static double eta=-1,gm=0,cx=0,cy=0,eps=0;
 if(eta<0){
  const char*e=getenv("GFS_VAR_BLOCK_KDK_ETA"),*g=getenv("GFS_VAR_CENTRAL_GM"),*x=getenv("GFS_VAR_CENTRAL_CX"),*y=getenv("GFS_VAR_CENTRAL_CY"),*q=getenv("GFS_VAR_CENTRAL_EPS");
  eta=e?atof(e):.003;gm=g?atof(g):0;cx=x?atof(x):0;cy=y?atof(y):0;eps=q?atof(q):0;
 }
 double *bound=malloc((size_t)n*sizeof(double)),*Ust=malloc((size_t)n*sizeof(double)),*eprev=malloc((size_t)n*sizeof(double));
 double *hi=malloc((size_t)n*sizeof(double));
 double (*vh)[2]=malloc((size_t)n*sizeof(*vh)),(*ah)[2]=malloc((size_t)n*sizeof(*ah));
 int *lev=malloc((size_t)n*sizeof(int));
 double *bg=malloc((size_t)n*sizeof(double)),*pend=calloc((size_t)n,sizeof(double));
 static int vp=-1;if(vp<0){const char*e=getenv("GFS_VAR_VOLUME_PROJECT");vp=e?atoi(e):0;}
 extern double gfs_var_volume_projection(GfsVarPressureWorkspace*,GfsVarPressureState*,const double*,const unsigned char*,int);
 static int gen=-1;if(gen<0){const char*e=getenv("GFS_VAR_GRAVITY_AT_GENERATOR");gen=e&&!strcmp(e,"1");}
 const int dg=has_gravity&&gen;   /* gravity integrated in the drift */
 double (*gacc)[2]=calloc((size_t)n,sizeof(*gacc));   /* uniform-field acceleration of each generator (the operator's own, wall leverage included) */
 if(!gacc){if(gfs_vp_dist_sim)MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);return 0;}      /* dist: no rank may leave alone */
 /* cells on a prescribed analytic orbit (kind 1): position and velocity are prescribed, but their weights follow
  * the rate the operator gives them, like every other cell; frozen weights next to evolving ones built a
  * mismatch layer at the edge of the evolved region (Kepler, 2026-11-27). Static padding (kind 2) stays fixed. */
 /* Weights are first-order variables of the faces, not inertial variables of a cell: every cell takes the fresh rate
  * of every tick with the same trapezoid weights that book -P dV into the thermal energy (booked = applied); the value
  * handed to the operator is predicted half a tick ahead, like U. */
 double *Wst=malloc((size_t)n*sizeof(double)),*wfresh=malloc((size_t)n*sizeof(double));
 if(!Wst||!wfresh){if(gfs_vp_dist_sim)MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);return 0;}
 double *Wp=skip?malloc((size_t)n*sizeof(double)):NULL,*wdp=skip?malloc((size_t)n*sizeof(double)):NULL;
 if(skip&&(!Wp||!wdp)){if(gfs_vp_dist_sim)MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);return 0;}
 if(skip)for(int i=0;i<n;i++){Wp[i]=b[i].W;wdp[i]=skip[i]==1?r0[i].Wdot*gfs_vp_ring_factor(b+i):0;}
 double *dacc=scalar?calloc((size_t)n,sizeof(double)):NULL,*dprev=scalar?malloc((size_t)n*sizeof(double)):NULL;
 if(scalar&&(!dacc||!dprev||!gfs_var_pressure_get_dye_rate(w,dprev))){free(dacc);free(dprev);if(gfs_vp_dist_sim)MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);return 0;}
 int ok=bound&&Ust&&eprev&&hi&&vh&&ah&&lev&&bg&&pend&&gfs_var_cell_bounds(w,bound);
 ok=gfs_vp_dist_and(ok);
 double H=0,worst=0;int N=1,Lmax=0,ticks=0;long nfine=0;
 gfs_vp_contact_imp[0]=gfs_vp_contact_imp[1]=0;gfs_vp_contact_n=0;
 /* GFS_VAR_BLOCK_REGION=K: local ticks. Patch = cells with a finer level + K rings; the cells within K - G rings
  * (GFS_VAR_BLOCK_GUARD=G, default 2 as in 1D and 3D) take the ticks, the outer G rings are evaluated with the patch but held. */
 static int rreq=-1,guard=-1,ron=0,pair=0;
 if(rreq<0){const char*e=getenv("GFS_VAR_BLOCK_REGION"),*q=getenv("GFS_VAR_BLOCK_GUARD"),*pp=getenv("GFS_VAR_BLOCK_PAIR");rreq=e?atoi(e):0;guard=q?atoi(q):2;if(guard<0)guard=0;if(guard>rreq)guard=rreq;
  /* GFS_VAR_BLOCK_PAIR=1 (EXPERIMENT, user 2026-12-04: "not the whole patch, only the pair"): the cells whose own
   * bound is below the macro step are the only ones evaluated and ticked (no rings, no reach, no level limit); what
   * their neighbours give them beyond the pair operator is the slow part (whole - patch), held over the macro step. */
  ron=rreq>=1;pair=ron&&pp&&!strcmp(pp,"1");if(pair){rreq=0;guard=0;}}
 int sel=0,seljump=0;double selcost=1;
 /* v230: patches across ranks (gfs_variational_pressure_dist.inc, design B) */
 const int distB=gfs_vp_dist_sim&&gfs_vp_dist_pb_on()&&ron&&!pair&&!skip;
 const int dRr=rreq+2,dpm=3,dptick=3+guard;      /* psi: seeds > dRr, evaluated cells >= dpm, ticked cells >= dptick */
 GfsVpDistPatch DP;memset(&DP,0,sizeof(DP));int*dpsi=NULL;
 if(distB){dpsi=malloc((size_t)(gfs_vp_db.n+gfs_vp_db.npad+1)*sizeof(int));if(!dpsi||gfs_vp_db.n!=n)MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);}
 /* The slow part is evaluated when the whole-mesh operator has physics that the patch operator has not: physical
  * viscosity / conduction / dye (scalar) or gravity in the kicks. Otherwise whole - patch is only the truncation of
  * the patch at its guard rings, which the guard rings make negligible, and the two extra patch evaluations are not
  * spent (GFS_VAR_BLOCK_SLOW=1 forces them). Same rule in 3D. */
 static int slow_env=-2;if(slow_env==-2){const char*z=getenv("GFS_VAR_BLOCK_SLOW");slow_env=z?(atoi(z)!=0):-1;}
 const int slow_on=slow_env>=0?slow_env:(pair||scalar||(has_gravity&&!dg));
 if(ok){
  for(int i=0;i<n;i++){bg[i]=HUGE_VAL;if(gm>0&&!dg&&!(skip&&skip[i])){
   const double dx=b[i].x[0]-cx,dy=b[i].x[1]-cy,q=dx*dx+dy*dy+eps*eps;bg[i]=eta/sqrt(gm/(q*sqrt(q)));}
   bound[i]=fmin(bound[i],bg[i]);}
  double hb=a0->dt;for(int i=0;i<n;i++)if(!(skip&&skip[i]))hb=fmin(hb,bound[i]);
  hb=gfs_vp_dist_min(hb);      /* distributed runner: the smallest bound of all ranks */
  hb*=shrink;
  H=ldexp(hb,Lreq);if(cap>0)H=fmin(H,cap);if(gfs_rk4_step_ceiling>0)H=fmin(H,gfs_rk4_step_ceiling);
  /* physics that only the whole-mesh operator has (viscosity) is held over the macro step: its bound limits H */
  {extern double gfs_var_slow_bound(void);const double sb=gfs_var_slow_bound()*shrink;if(sb>0&&H>sb)H=sb;}
  if(gfs_vp_dh_macro>0&&H>gfs_vp_dh_macro)H=gfs_vp_dh_macro;      /* the rates r0 hold a conductance limit for this step at most */
  while(Lmax<Lreq&&ldexp(H,-Lmax)>hb)Lmax++;
  if(ldexp(H,-Lmax)>hb)H=ldexp(hb,Lmax);
  N=1<<Lmax;
  for(int i=0;i<n;i++){int L=0;if(!(skip&&skip[i]))while(L<Lmax&&ldexp(H,-L)>bound[i]*shrink)L++;lev[i]=L;}
  if(gfs_vp_dist_sim)gfs_vp_cost_add(n,lev);      /* v262: work of the own cells for the work-weighted decomposition */
  {static int hist=-1;if(hist<0)hist=getenv("GFS_VAR_BLOCK_HIST")!=NULL;      /* DIAGNOSTIC: cells per level of the top step */
   if(hist){long hc[13]={0};for(int i=0;i<n;i++)if(!(skip&&skip[i]))hc[lev[i]<12?lev[i]:12]++;
    fprintf(stderr,"[BLOCK_HIST] top step %.6g tick %.6g levels %d cells",H,ldexp(H,-Lmax),Lmax);for(int L=0;L<=Lmax&&L<13;L++)fprintf(stderr," %ld",hc[L]);fprintf(stderr,"\n");}}
  /* CHOICE OF THE MACRO STEP (2026-11-30; one rule in 1D, 2D and 3D). Candidates H_j = H/2^j, j = 0..Lmax-1, all
   * with the same finest tick h_f. With a patch, a macro step H_j costs one whole-mesh evaluation and N_j - 1 patch
   * evaluations (N_j = 2^(Lmax-j)); whole-mesh ticks cost N_j evaluations for any j. The candidate with the least
   * work per unit time is taken, and a patch is used only if it saves at least 10 % against whole-mesh ticks. */
  /* gravity and prescribed cells are allowed (2026-11-30): the patch operator is the hydrodynamic operator, gravity
   * stays in the drift or, if it is in the kicks, belongs to the slow part; a patch is not built where it would
   * contain a prescribed cell, a wall or an exterior slot */
  /* 2026-12-04, GFS_VAR_BLOCK_SOLID=1: a patch may contain cells at the solid body (their wall faces are part of the
   * patch operator); without the switch a mesh with the solid body takes whole-mesh steps as before */
  static int solid=-1;if(solid<0){const char*e=getenv("GFS_VAR_BLOCK_SOLID");solid=e&&!strcmp(e,"1");}
  gfs_vp_region_solid=cyl&&solid;
  if(ron&&Lmax>0&&!(vp>0)&&(!cyl||solid)){
   int *lv=malloc((size_t)n*sizeof(int)),*dq=malloc((size_t)2*n*sizeof(int));unsigned char*sd=malloc((size_t)n);
   double *sig=malloc((size_t)n*sizeof(double));
   if(gfs_vp_dist_sim&&!(lv&&dq&&sd))MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);      /* dist: the candidate loop below is collective */
   double best=.9*N;int bj=-1;
   /* REACH: in a macro step H_j a signal from a cell crosses cfl H_j / (its signal bound) cells. A cell that needs
    * finer steps makes the cells within that many rings tick with it (a held cell must not be reached by a front
    * inside the macro step); together with the level limit this is one integer field that falls by one per ring. */
   const int have_sig=sig&&gfs_var_cell_signal(w,sig);
   #define GFS_VP_SEED(J,OUT) do{const double Hj=ldexp(H,-(J));for(int i=0;i<n;i++){int v=lev[i]>(J)?lev[i]-(J):0;\
     if(v>0&&!pair&&have_sig&&sig[i]>0){const double rr=c->cfl*Hj/(sig[i]*shrink);const int q=1+(rr<64?(int)rr:64);if(q>v)v=q;}(OUT)[i]=v;}\
     if(!pair&&!distB)gfs_var_level_limit(w,(OUT));\
     if(distB){gfs_vp_dist_psi(&gfs_vp_db,MPI_COMM(gfs_vp_dist_sim),(OUT),dRr,dpsi);for(int i=0;i<n;i++)(OUT)[i]=dpsi[i]>dRr?dpsi[i]-dRr:0;}}while(0)
   if(lv&&dq&&sd)for(int j=0;j<Lmax;j++){
    long ns=0;GFS_VP_SEED(j,lv);
    for(int i=0;i<n;i++){sd[i]=lv[i]>0;ns+=sd[i];}
    if(gfs_vp_dist_sim){long g=ns;MPI_Allreduce(MPI_IN_PLACE,&g,1,MPI_LONG,MPI_SUM,MPI_COMM(gfs_vp_dist_sim));if(!g)continue;}
    else if(!ns)continue;
    long nt=0;
    if(distB){for(int i=0;i<n;i++)nt+=dpsi[i]>=dpm;}      /* the evaluated cells of this rank; the patch may cross the ranks */
    else nt=gfs_vp_region_count(w,n,sd,rreq,dq,dq+n,skip);
    double ntd=(double)nt,nd=(double)n;
    if(gfs_vp_dist_sim){      /* distributed runner, stage 4.1: a patch must stay inside every rank (no halo cell in it) */
     double v[3]={nt<0?1.:0.,nt<0?0.:(double)nt,(double)n};MPI_Allreduce(MPI_IN_PLACE,v,3,MPI_DOUBLE,MPI_SUM,MPI_COMM(gfs_vp_dist_sim));
     if(v[0]>0)continue;ntd=v[1];nd=v[2];}
    else if(nt<0)continue;      /* evaluated cells (K rings), as in 1D and 3D */
    const double Nj=ldexp(1.,Lmax-j),cost=(1+(Nj+(slow_on?1:-1))*ntd/nd)*ldexp(1.,j);      /* N_j - 1 ticks and, if needed, the two values of the slow part */
    if(cost<best){best=cost;bj=j;}
   }
   if(bj>=0&&lv){GFS_VP_SEED(bj,lv);for(int i=0;i<n;i++)lev[i]=lv[i];H=ldexp(H,-bj);Lmax-=bj;N=1<<Lmax;sel=1;seljump=bj;selcost=best/ldexp(1.,Lmax+bj);}
   #undef GFS_VP_SEED
   free(lv);free(dq);free(sd);free(sig);
  }
  /* NO PATCH (2026-11-30, as in 1D and 3D): with local ticks switched on and no patch chosen (none saves 10 %, or the
   * mesh has a wall, a solid body or prescribed cells), the whole mesh takes ONE step of the smallest bound. The
   * bound is then measured again before the next step. GFS_VAR_BLOCK_FALLBACK_TICKS=1 keeps the earlier form (the
   * whole mesh evaluated at 2^Lmax ticks of one macro step with the bounds of its start). */
  static int oldfb=-1;if(oldfb<0){const char*e=getenv("GFS_VAR_BLOCK_FALLBACK_TICKS");oldfb=e&&!strcmp(e,"1");}
  if(!sel&&ron&&!oldfb){
   H=hb;if(cap>0)H=fmin(H,cap);if(gfs_rk4_step_ceiling>0)H=fmin(H,gfs_rk4_step_ceiling);
   Lmax=0;N=1;for(int i=0;i<n;i++)lev[i]=0;
  }else if(!sel)gfs_var_level_limit(w,lev);
 }
 const double hf=H/N;
 /* GFS_VAR_BLOCK_REGION=K (2026-11-28): the ticks between the synchronised ends evaluate only a PATCH: the cells with
  * a finer level + K rings (gfs_variational_pressure_region_native.inc). The cells of the patch that are at least 4
  * rings inside its edge take the fresh rates of every tick as before; every other cell is HELD: one kick-drift-kick
  * step H with the forces of the two whole-mesh evaluations, U and W by the trapezoid of the same two, and a linear
  * prediction in between for its role as neighbour. The identity sum(Udot + F.v) = 0 holds for a whole evaluation
  * with one time weight; with the two time weights its remainder (energy crossing the patch edge, second order) is
  * collected and returned as heat to the guard rings of the patch, so total energy stays exact. */
 GfsVpRegion R;memset(&R,0,sizeof(R));int patch=0;unsigned char*held=NULL;long double defect=0;long nfresh=0;
 double (*slow)[7]=NULL;long double dpin[2]={0,0};      /* slow: kick force (2), thermal rate, work rate, weight rate, hydrodynamic force (2) */
 if(cyl_work)*cyl_work=.5*hf*cyl_power0;
 if(ok&&sel&&Lmax>0){
  unsigned char*seed=calloc((size_t)n,1);long ns=0;
  if(distB&&!seed)MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);      /* the build below is collective */
  if(seed){for(int i=0;i<n;i++)if(lev[i]>0){seed[i]=1;ns++;}
   int dbuilt=0;
   if(distB){      /* every rank builds its region of the patch (or a stand-in), then the exchange plan; all or none */
    gfs_vp_dist_psi(&gfs_vp_db,MPI_COMM(gfs_vp_dist_sim),lev,dRr,dpsi);
    dbuilt=gfs_vp_dist_and(gfs_vp_dist_patch_build(&R,&DP,&gfs_vp_db,c,dpsi,dpm,dRr,gfs_vp_dist_pb_depth()));
    if(dbuilt&&gfs_vp_dist_patch_plan(&DP.plan,MPI_COMM(gfs_vp_dist_sim),&R,&gfs_vp_db)!=0)dbuilt=0;
    {static long used=0,refused=0;if(dbuilt)used++;else refused++;
     int why=dbuilt?0:gfs_vp_region_why;if(!dbuilt)MPI_Allreduce(MPI_IN_PLACE,&why,1,MPI_INT,MPI_MAX,MPI_COMM(gfs_vp_dist_sim));
     if(((used+refused)%20==1||(!dbuilt&&refused<=5))&&MYID(gfs_vp_dist_sim)==0)fprintf(stderr,"[DIST] macro steps with a patch across the ranks %ld, refused (region of a rank not built: whole-mesh ticks) %ld; last reason %d (41-44: the halo of a block is not deep enough)\n",used,refused,why);}
   }
   if(distB?dbuilt:(ns>0&&gfs_vp_region_build(&R,w,c,n,b,seed,rreq,gfs_vp_dist_sim?gfs_vp_db.h:sqrt(c->L[0]*c->L[1]/n)))){      /* distributed: spacing of the whole mesh */
    held=malloc((size_t)n);
    if(distB&&!held)MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);
    /* every inner cell of the patch runs at the finest step: the patch is evaluated at every tick anyway, and steps
     * of different length inside it would sample the stiff pair forces with different quadratures (momentum) */
    if(held&&distB){patch=1;      /* the same classes from psi of the own cells (rings from the seeds = dRr + 1 - psi) */
     for(int i=0;i<n;i++){held[i]=1;lev[i]=0;if(dpsi[i]>=dptick){held[i]=0;lev[i]=Lmax;nfresh++;}else if(dpsi[i]>=1)held[i]=2;}}
    else
    if(held){patch=1;for(int i=0;i<n;i++){held[i]=1;lev[i]=0;}for(int q=0;q<R.nr;q++)if(R.depth[q]<=rreq-guard){held[R.cell[q]]=0;lev[R.cell[q]]=Lmax;nfresh++;}
     /* held[i] = 2: a held cell of the patch (guard rings and samples), the recipients of the remainders (as in 1D and 3D) */
     for(int q=0;q<R.nt;q++)if(held[R.cell[q]])held[R.cell[q]]=2;}
    /* SLOW PART (2026-11-30). Whatever the whole-mesh operator has and the patch operator has not (physical
     * viscosity, conduction, dye feedback; the reach of the weight closure beyond the patch) is their difference
     * at the same state. The inner cells take it as an impulse at the two ends of the macro step, with the weights
     * H/2 that the held cells give to their whole rates; the patch operator alone is integrated with the ticks.
     * slow[i] = force x, force y, thermal rate, mechanical work rate, weight rate (whole - patch). */
    if(patch){
     slow=calloc((size_t)n,sizeof(*slow));
     if(distB&&!slow)MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);
     const int cs=gfs_vp_carry_on&&gfs_vp_carry_n==n&&gfs_vp_carry_state&&gfs_vp_carry_state_n==n;
     if(slow&&slow_on)memcpy(out,cs?gfs_vp_carry_state:b,(size_t)n*sizeof(*out));
     if(slow&&!slow_on){      /* same physics in both operators: the slow part is not evaluated (zero) */
     }else if(slow&&(gfs_var_diffusion_horizon(gfs_vp_dh_macro),distB?gfs_vp_dist_patch_evaluate(&R,&DP,c,out,hf,0):gfs_vp_region_evaluate(&R,c,out,hf))){
      for(int q=0;q<R.nr;q++){const int i=R.cell[q];if(i>=n||held[i])continue;
       const GfsVarPressureState*st=out+i;const GfsVarPressureRate*rp=R.r+q;
       const double fh[2]={r0[i].force[0]-(has_gravity?grav0[i][0]:0),r0[i].force[1]-(has_gravity?grav0[i][1]:0)};      /* hydrodynamic force of the whole mesh */
       double ew=-b[i].P*r0[i].Vdot+(b[i].U/b[i].K)*r0[i].Kdot,fw=fh[0]*b[i].v[0]+fh[1]*b[i].v[1];
       if(cs){ew=gfs_vp_carry_e[i];fw=gfs_vp_carry_fv[i];}
       for(int d=0;d<2;d++){slow[i][d]=(dg?fh[d]:r0[i].force[d])-rp->force[d];slow[i][5+d]=fh[d]-rp->force[d];}
       slow[i][2]=ew-(-st->P*rp->Vdot+(st->U/st->K)*rp->Kdot);slow[i][3]=fw-(rp->force[0]*st->v[0]+rp->force[1]*st->v[1]);
       slow[i][4]=r0[i].Wdot-rp->Wdot;}
      if(getenv("GFS_VAR_BLOCK_SLOW_DIAG")){      /* DIAGNOSTIC: size of whole - patch on the ticked cells, by ring from the seeds */
       static long sdc=0;
       if(sdc++%5==0){
        double fm=0,em=0,wm=0;for(int i=0;i<n;i++){fm=fmax(fm,hypot(r0[i].force[0],r0[i].force[1]));em=fmax(em,fabs(-b[i].P*r0[i].Vdot+(b[i].U/b[i].K)*r0[i].Kdot));wm=fmax(wm,fabs(r0[i].Wdot));}
        for(int dq=0;dq<=rreq-guard;dq++){double df=0,de=0,dw=0,sf=0,se=0,sfa=0,sea=0;int cnt=0,arg=-1;
         for(int q=0;q<R.nr;q++)if(R.depth[q]==dq&&R.cell[q]<n&&!held[R.cell[q]]){const int i=R.cell[q];cnt++;
          const double ff=hypot(slow[i][5],slow[i][6]);if(ff>df){df=ff;arg=i;}de=fmax(de,fabs(slow[i][2]));dw=fmax(dw,fabs(slow[i][4]));
          sf+=ff;se+=fabs(slow[i][2]);sfa+=hypot(r0[i].force[0],r0[i].force[1]);sea+=fabs(-b[i].P*r0[i].Vdot+(b[i].U/b[i].K)*r0[i].Kdot);}
         fprintf(stderr,"[SLOW_DIAG] t=%.6g ring %d cells %d: max |dF|/Fmax %.3e, sum|dF|/sum|F| %.3e; max |de|/emax %.3e, sum|de|/sum|e| %.3e; max |dWdot|/Wdotmax %.3e (largest dF at cell %d, rho %.3g)\n",
          gfs_rk4_context_time,dq,cnt,fm>0?df/fm:0,sfa>0?sf/sfa:0,em>0?de/em:0,sea>0?se/sea:0,wm>0?dw/wm:0,arg,arg>=0?b[arg].m/b[arg].V:0);}}}
      gfs_var_cell_bounds_set(w,bound);
     }else{fprintf(stderr,"[BLOCK_REGION] slow part: patch evaluation failed, failure %d\n",R.audit.failure);patch=0;nfresh=0;free(held);held=NULL;free(slow);slow=NULL;for(int i=0;i<n;i++)lev[i]=0;gfs_var_cell_bounds_set(w,bound);gfs_vp_region_why=98;}
    }
   }
   if(!patch)gfs_vp_region_free(&R);
  }
  if(distB&&!patch){gfs_vp_dist_patch_free(&DP);for(int i=0;i<n;i++)lev[i]=0;}      /* refused or failed on every rank alike */
  if(gfs_vp_dist_sim&&!distB){      /* distributed runner: patches only if every rank built its own or has no seed */
   int st[2]={ns==0||patch,patch},g[2];MPI_Allreduce(st,g,1,MPI_INT,MPI_MIN,MPI_COMM(gfs_vp_dist_sim));MPI_Allreduce(st+1,g+1,1,MPI_INT,MPI_MAX,MPI_COMM(gfs_vp_dist_sim));
   {static long used=0,across=0;if(g[0]&&g[1])used++;else if(g[1])across++;
    if((used+across)%20==1&&g[1]){int rk=0;MPI_Comm_rank(MPI_COMM(gfs_vp_dist_sim),&rk);if(rk==0)fprintf(stderr,"[DIST] macro steps with patches inside the ranks %ld, with a patch across ranks (whole-mesh ticks) %ld\n",used,across);}}
   if(!(g[0]&&g[1])){if(patch){gfs_vp_region_free(&R);free(held);held=NULL;free(slow);slow=NULL;nfresh=0;gfs_var_cell_bounds_set(w,bound);}patch=0;for(int i=0;i<n;i++)lev[i]=0;}
   else if(!patch){held=malloc((size_t)n);slow=calloc((size_t)n,sizeof(*slow));if(!held||!slow){fprintf(stderr,"[DIST] memory\n");MPI_Abort(MPI_COMM(gfs_vp_dist_sim),99);}
    for(int i=0;i<n;i++){held[i]=1;lev[i]=0;}memset(&R,0,sizeof(R));patch=1;}      /* no seed here: every cell held, empty patch */
  }
  free(seed);
 }
 #define HELD(i) (patch&&held[i])
 /* the exterior (inflow / outflow samples) touches held cells only when a patch is used: its power takes the weights
  * of their one step H, the two whole-mesh evaluations */
 if(cyl_work&&patch)*cyl_work=.5*H*cyl_power0;
 if(ok)for(int i=0;i<n;i++)if(lev[i]>0)nfine++;
 for(int i=0;i<n;i++){wfresh[i]=r0[i].Wdot;Wst[i]=b[i].W+(HELD(i)?.5*H:.5*hf)*r0[i].Wdot;}
 if(ok)for(int i=0;i<n;i++){
  hi[i]=HELD(i)?H:hf;      /* two classes: held cells take one step H, all others the tick */
  cur[i]=b[i];Ust[i]=b[i].U;eprev[i]=0;
  if(has_gravity&&!(gm>0))for(int d=0;d<2;d++)gacc[i][d]=grav0[i][d]/b[i].m;
  for(int d=0;d<2;d++)vh[i][d]=ah[i][d]=0;
  if(skip&&skip[i])continue;
  const double m=b[i].m;double Fh[2],e=-b[i].P*r0[i].Vdot+(b[i].U/b[i].K)*r0[i].Kdot,fv=0;
  for(int d=0;d<2;d++){Fh[d]=r0[i].force[d]-(has_gravity?grav0[i][d]:0);fv+=Fh[d]*b[i].v[d];}
  if(gfs_vp_carry_on&&gfs_vp_carry_n==n){e=gfs_vp_carry_e[i];fv=gfs_vp_carry_fv[i];}
  {const double wq=HELD(i)?.5*H:.5*hf;Ust[i]+=wq*e;eprev[i]=e;pend[i]=wq*fv;}
  /* remainders = (what the inner cells received with the tick weights) - (what one step H with the two whole
   * evaluations would have given them): sums over the inner cells only, valid with walls and body forces too */
  if(patch&&!held[i]){defect+=(.5*hf-.5*H)*(e+fv);for(int d=0;d<2;d++)dpin[d]-=.5*H*(dg?Fh[d]:r0[i].force[d]);}
  for(int d=0;d<2;d++){
   const double F=dg?Fh[d]:r0[i].force[d],dv=.5*hi[i]*F/m,dvh=.5*hi[i]*Fh[d]/m;
   pend[i]-=m*dvh*(b[i].v[d]+.5*dv);vh[i][d]=b[i].v[d]+dv;ah[i][d]=F/m;
  }
  if(patch&&!held[i]){      /* opening impulse of the slow part */
   const double ws=.5*(H-hf);
   Ust[i]+=ws*slow[i][2];Wst[i]+=ws*slow[i][4];pend[i]+=ws*slow[i][3];defect+=ws*(slow[i][2]+slow[i][3]);
   for(int d=0;d<2;d++){const double dv=ws*slow[i][d]/m,dvh=ws*slow[i][5+d]/m;pend[i]-=m*dvh*(vh[i][d]+.5*dv);vh[i][d]+=dv;}
  }
 }
 int bad=-1,why=0;
 gfs_vp_carry_on=0;
 if(gfs_vp_carry_n!=n){free(gfs_vp_carry_e);free(gfs_vp_carry_fv);gfs_vp_carry_e=malloc((size_t)n*sizeof(double));gfs_vp_carry_fv=malloc((size_t)n*sizeof(double));gfs_vp_carry_n=gfs_vp_carry_e&&gfs_vp_carry_fv?n:0;}
 if(ok&&scalar)for(int i=0;i<n;i++)dacc[i]=.5*hf*dprev[i];
 /* LAZY HELD CELLS (2026-12-06, v214). At a patch tick the patch evaluation reads only the slots of the patch and the
  * kicks change only its inner cells, so a held cell outside the slots is not read before the last tick. Its drift
  * (and contact) of the ticks 1..N-1 is replayed at the last tick, cell by cell, with the same operations in the same
  * order: the state is bit-identical and a patch tick no longer passes over the whole mesh (the Re 20 cylinder spent
  * 25-30 % of its time in these passes). GFS_VAR_BLOCK_LAZY=0: every tick passes over all cells as before. */
 unsigned char*act=NULL;int lazy=0;
 {static int lz=-1;if(lz<0){const char*e=getenv("GFS_VAR_BLOCK_LAZY"),*v=getenv("GFS_VAR_CYL_BOUNDARY_EVERY_TICK");
   lz=!(e&&!strcmp(e,"0"))&&!(v&&!strcmp(v,"1"))&&!getenv("GFS_VAR_BLOCK_TICK_DIAG")&&!getenv("GFS_VAR_BLOCK_TICK_SUM");}
  if(lz&&ok&&patch&&N>1&&R.nt>0&&!gfs_vp_dist_sim&&(act=calloc((size_t)n,1))){for(int q=0;q<R.nt;q++)act[R.cell[q]]=1;lazy=1;}}
 /* v215: at a patch tick the loops run over the ascending lists of the slot cells (drift, contact) and of the inner
  * cells (kicks), the same cells in the same order as the full loops with their skips */
 int*alist=NULL,*flist=NULL,nal=0,nfl=0;
 if(lazy){alist=malloc((size_t)n*sizeof(int));flist=malloc((size_t)n*sizeof(int));
  if(alist&&flist){for(int i=0;i<n;i++){if(act[i])alist[nal++]=i;if(!held[i])flist[nfl++]=i;}}
  else{free(alist);free(flist);alist=flist=NULL;free(act);act=NULL;lazy=0;}}
 /* STAGE 0 OF MPI 4.2 (2026-12-06, distributed runner only; the single-rank path is unchanged): a failure that only
  * one rank sees inside the ticks (a patch evaluation, the closing slow part, the dye rate) no longer breaks the tick loop
  * on that rank alone, which left the ranks in different collectives. The failed rank goes on to the next status
  * reduction (the drift status of the next tick, or the one after the loop), so every rank stops at the same point; a
  * failed dye stage before a whole evaluation enters that collective evaluation as failed. GFS_VAR_DIST_FAIL_PATCH=r,k
  * and GFS_VAR_DIST_FAIL_DYE=r,k (DIAGNOSTIC) make rank r fail its k-th patch evaluation / dye stage of the run. */
 gfs_vp_dist_prefail=0;
 const int entered=ok;      /* the same on every rank (after the first status reduction) */
 for(int k=1;k<=N&&(ok||(gfs_vp_dist_sim&&entered));k++){
  const double wk=k==N?.5*hf:hf;
  const int dlist=lazy&&k<N,dn=dlist?nal:n;
  for(int li=0;li<dn;li++){
   const int i=dlist?alist[li]:li;
   if(skip&&skip[i])continue;
   int kk=k;
   if(lazy&&!act[i]){      /* lazy held cell (k == N here): ticks 1..N now */
    kk=1;
    if(!dg&&gfs_vp_replay_fast(c,cyl!=NULL,cur[i].x,vh[i],H,gfs_vp_wall_reflect()>0&&cur[i].V>0?gfs_vp_wall_reflect()*sqrt(cur[i].V):0)){
     double xr[2]={cur[i].x[0],cur[i].x[1]};
     for(;kk<N;kk++){
      double xn[2]={xr[0],xr[1]};
      for(int d=0;d<2;d++)xn[d]+=hf*(vh[i][d]+(gfs_vp_gd_on()&&i<gfs_vp_gd_n?gfs_vp_gd[i][d]:0));
      for(int d=0;d<2;d++){const double dq=xn[d]-xr[d];if(fabs(dq)>=.5*c->L[d]){ok=0;bad=i;why=1;}xr[d]=xn[d];}
      const double f=kk*hf,Wk=b[i].W+f*wfresh[i],Uk=b[i].U+f*eprev[i];
      if(!(Uk>0)||!isfinite(Uk)||!isfinite(Wk)){ok=0;bad=i;why=3;}
      if(!ok)break;
     }
     cur[i].x[0]=xr[0];cur[i].x[1]=xr[1];
    }
   }
   for(;kk<=k;kk++){
   const double tau=(HELD(i)?kk:1)*hf-.5*hi[i];      /* from the middle of the cell's step to the tick */
   double xn[2]={cur[i].x[0],cur[i].x[1]};
   if(dg){
    const double vg0[2]={vh[i][0],vh[i][1]};
    int ns=1;
    if(gm>0){const double dx=xn[0]-cx,dy=xn[1]-cy,q=dx*dx+dy*dy+eps*eps;ns=(int)ceil(hf*sqrt(gm/(q*sqrt(q)))/eta);if(ns<1)ns=1;if(ns>100000){ok=0;bad=i;why=6;ns=1;}}
    const double hs=hf/ns;
    for(int u=0;u<ns;u++){
     double g[2]={gm>0?c->gravity[0]:gacc[i][0],gm>0?c->gravity[1]:gacc[i][1]};
     if(gm>0){const double dx=xn[0]-cx,dy=xn[1]-cy,q=dx*dx+dy*dy+eps*eps,f=-gm/(q*sqrt(q));g[0]+=f*dx;g[1]+=f*dy;}
     for(int d=0;d<2;d++){vh[i][d]+=.5*hs*g[d];xn[d]+=hs*vh[i][d];}
     g[0]=gm>0?c->gravity[0]:gacc[i][0];g[1]=gm>0?c->gravity[1]:gacc[i][1];
     if(gm>0){const double dx=xn[0]-cx,dy=xn[1]-cy,q=dx*dx+dy*dy+eps*eps,f=-gm/(q*sqrt(q));g[0]+=f*dx;g[1]+=f*dy;}
     for(int d=0;d<2;d++)vh[i][d]+=.5*hs*g[d];
    }
    if(patch&&!held[i])for(int d=0;d<2;d++)dpin[d]-=cur[i].m*(vh[i][d]-vg0[d]);      /* impulse of gravity in the drift: not part of the momentum remainder */
   }else for(int d=0;d<2;d++)xn[d]+=hf*(vh[i][d]+(gfs_vp_gd_on()&&i<gfs_vp_gd_n?gfs_vp_gd[i][d]:0));      /* GFS_VAR_GEN_DRIFT (test) */
   for(int d=0;d<2;d++){
    const double dq=xn[d]-cur[i].x[d];double q=xn[d];
    if(fabs(dq)>=.5*c->L[d]){ok=0;bad=i;why=1;}
    if(c->bc[d]==0){const double fl=floor(q/c->L[d]);if(fl!=0){q-=c->L[d]*fl;if(patch&&!distB)gfs_vp_region_wrapped(&R,c,i,d,-c->L[d]*fl);      /* design B: the slots follow the block's images */}}
    else if(c->bc[d]==1&&!(q>0&&q<c->L[d])){
     /* reflecting wall: the generator bounces (normal velocity reversed at the wall, held normal accelerations
      * mirrored). With uniform gravity in the drift the instant of contact is solved, so kinetic + potential
      * energy is unchanged; otherwise the end point is mirrored. */
     const double wall=q<=0?0:c->L[d],gd=dg&&!(gm>0)?gacc[i][d]:0;
     double qr=2*wall-q,vr=-vh[i][d];
     if(dg&&!(gm>0)){
      const double y0=cur[i].x[d]-wall,v0=vh[i][d]-gd*hf;double ts=-1;
      if(gd!=0){const double disc=v0*v0-2*gd*y0;
       if(disc>=0){const double r1=(-v0-sqrt(disc))/gd,r2=(-v0+sqrt(disc))/gd;
        if(r1>0&&r1<=hf)ts=r1;if(r2>0&&r2<=hf&&(ts<0||r2<ts))ts=r2;}
      }else if(v0!=0){const double r=-y0/v0;if(r>0&&r<=hf)ts=r;}
      if(ts>0){const double vs=-(v0+gd*ts),rem=hf-ts;qr=wall+vs*rem+.5*gd*rem*rem;vr=vs+gd*rem;}
     }
     if(qr>0&&qr<c->L[d]){q=qr;vh[i][d]=vr;ah[i][d]=-ah[i][d];}
     else{ok=0;bad=i;why=2;}
    }
    cur[i].x[d]=q;
    const double vpr=vh[i][d]+ah[i][d]*tau;cur[i].v[d]=vpr;
   }
   if(HELD(i)){const double f=kk==N?.5*H:kk*hf;cur[i].W=(kk==N?Wst[i]:b[i].W)+f*wfresh[i];cur[i].U=(kk==N?Ust[i]:b[i].U)+f*eprev[i];}
   else{
   cur[i].W=Wst[i]+.5*hf*wfresh[i];
   cur[i].U=Ust[i]+.5*hf*eprev[i];
   }
   cur[i].fraction=cur[i].W;cur[i].fraction_valid=1;
   if(!(cur[i].U>0)||!isfinite(cur[i].U)||!isfinite(cur[i].W)){ok=0;bad=i;why=3;}
   if(kk<k){      /* a replayed tick: its contact, as the contact loop of that tick did */
    if(!ok)break;
    if(cyl){const int cw=gfs_vp_tick_contact(gfs_vp_contact_elastic(),i,kk,HELD(i),hf,hi,cur,vh,ah,Ust,eprev);if(cw){ok=0;bad=i;why=cw;break;}}
   }
   }
  }
  ok=gfs_vp_dist_and(ok);      /* distributed runner: every rank stops if one does (the evaluation below is collective) */
  if(!ok)break;
  if(cyl){
   const int elastic=gfs_vp_contact_elastic();
   const int clist=lazy&&k<N,cn=clist?nal:n;
   for(int li=0;li<cn;li++){
    const int i=clist?alist[li]:li;
    if(lazy&&k<N&&!act[i])continue;      /* lazy held cell: its contacts are replayed with its drift at the last tick */
    const int cw=gfs_vp_tick_contact(elastic,i,k,HELD(i),hf,hi,cur,vh,ah,Ust,eprev);
    if(cw){ok=0;bad=i;why=cw;break;}
   }
   /* 2026-12-05: the boundary samples of the whole mesh are rebuilt only when the whole mesh is evaluated next (or the
    * step ends). A patch has no exterior slots, so the rebuild at every patch tick (a serial pass over all cells, 24 %
    * of the wall time of the Re 20 cylinder) changed nothing that was used. GFS_VAR_CYL_BOUNDARY_EVERY_TICK=1: as before. */
   {static int every=-1;if(every<0){const char*e=getenv("GFS_VAR_CYL_BOUNDARY_EVERY_TICK");every=e&&!strcmp(e,"1");}
    if(ok&&(every||!(patch&&k<N))&&!gfs_vp_cylinder_boundary(cyl,w,cur,gfs_rk4_context_time+k*hf)){ok=0;why=8;}}
   if(!ok)break;
  }
  gfs_vp_prescribe(n,skip,b,cur,k*hf);
  if(skip)for(int i=0;i<n;i++)if(skip[i]==1){Wp[i]+=hf*wdp[i];cur[i].W=Wp[i];cur[i].fraction=Wp[i];cur[i].fraction_valid=1;}
  gfs_var_face_horizon(w,hf);
  const int sub=patch&&k<N;
  gfs_var_diffusion_horizon(sub?hf:2*H);      /* patch tick: the tick; whole mesh: the ceiling of the next macro step */      /* patch tick: fresh rates for the inner cells of the patch only */
  if(sub){
   if(distB){if(!gfs_vp_dist_patch_evaluate(&R,&DP,c,cur,hf,gfs_vp_dist_inject(0))){ok=0;why=100+R.audit.failure;continue;}}
   else
   if(R.nr>0&&(gfs_vp_dist_inject(0)||!gfs_vp_region_evaluate(&R,c,cur,hf))){ok=0;why=100+R.audit.failure;if(gfs_vp_dist_sim)continue;break;}
   for(int q=0;q<R.nr;q++)if(R.cell[q]<n&&!held[R.cell[q]])rk[R.cell[q]]=R.r[q];
   if(getenv("GFS_VAR_BLOCK_TICK_DIAG")){      /* DIAGNOSTIC: whole-mesh rates at the same predicted state, against the patch rates of the ticked cells */
    GfsVarPressureState*tc=malloc((size_t)n*sizeof(*tc));GfsVarPressureRate*tr=malloc((size_t)n*sizeof(*tr));GfsVarPressureAudit ta;
    if(tc&&tr){memcpy(tc,cur,(size_t)n*sizeof(*tc));
     if(gfs_var_pressure_evaluate(w,tc,tr,&ta)){
      double fm=0,df=0,dw=0,wm=0,dvol=0;int arg=-1,dep=-1;
      for(int i=0;i<n;i++){fm=fmax(fm,hypot(tr[i].force[0],tr[i].force[1]));wm=fmax(wm,fabs(tr[i].Wdot));}
      for(int q=0;q<R.nr;q++){const int i=R.cell[q];if(i>=n||held[i])continue;
       const double ff=hypot(tr[i].force[0]-R.r[q].force[0],tr[i].force[1]-R.r[q].force[1]);if(ff>df){df=ff;arg=i;dep=R.depth[q];}
       dw=fmax(dw,fabs(tr[i].Wdot-R.r[q].Wdot));dvol=fmax(dvol,fabs(tc[i].V-cur[i].V)/tc[i].V);}
      fprintf(stderr,"[TICK_DIAG] tick %d of %d: max |dF|/Fmax %.3e (cell %d, ring %d, x %.4f %.4f, rho %.3g), max |dWdot|/Wdotmax %.3e, max |dV|/V %.3e\n",
       k,N,fm>0?df/fm:0,arg,dep,arg>=0?cur[arg].x[0]:0,arg>=0?cur[arg].x[1]:0,arg>=0?cur[arg].m/tc[arg].V:0,wm>0?dw/wm:0,dvol);
     }
     gfs_var_cell_bounds_set(w,bound);}
    free(tc);free(tr);}
   if(scalar)for(int i=0;i<n;i++)dacc[i]+=wk*dprev[i];      /* passive scalar: rate held between whole evaluations */
  }else{
  if(scalar){for(int i=0;i<n;i++)dye_stage[i]=dye0[i]+(dacc[i]+.5*hf*dprev[i])/b[i].m;
   if(gfs_vp_dist_inject(1)||!gfs_var_pressure_set_dye(w,dye_stage)){ok=0;why=5;if(!gfs_vp_dist_sim)break;gfs_vp_dist_prefail=1;}}
  if(!gfs_vp_whole_evaluate(w,cur,rk,ak)){if(ok)why=10+ak->failure;ok=0;break;}      /* collective: every rank fails together */
  if(scalar){if(!gfs_var_pressure_get_dye_rate(w,dprev)){ok=0;why=5;if(gfs_vp_dist_sim)continue;break;}for(int i=0;i<n;i++)dacc[i]+=wk*dprev[i];}
  }
  ticks++;
  if(getenv("GFS_VAR_BLOCK_TICK_SUM")){      /* DIAGNOSTIC: state summary at the tick (same line with and without a patch) */
   double rm=0,ke=0,us=0,ws=0,fs=0,es=0;int arg=-1;
   for(int i=0;i<n;i++){const double rho=cur[i].m/cur[i].V;if(rho>rm){rm=rho;arg=i;}
    ke+=.5*cur[i].m*(cur[i].v[0]*cur[i].v[0]+cur[i].v[1]*cur[i].v[1]);us+=cur[i].U;ws+=fabs(cur[i].W);
    if(!(sub&&held[i])){fs+=hypot(rk[i].force[0],rk[i].force[1]);es+=fabs(-cur[i].P*rk[i].Vdot+(cur[i].U/cur[i].K)*rk[i].Kdot);}}
   fprintf(stderr,"[TICK_SUM] tick %d of %d (%s): max rho %.9g at cell %d, KE %.12g, U %.12g, sum|W| %.9g, sum|F| %.9g, sum|e| %.9g\n",k,N,sub?"patch":"whole",rm,arg,ke,us,ws,fs,es);}
  if(cyl&&!sub){GfsVarPressureBoundaryAudit ba={0};gfs_var_pressure_boundary_audit(w,&ba);*cyl_work+=(patch?.5*H:wk)*ba.external_power;}
  if(has_gravity)gfs_var_gravity_force(w,gk);
  if(skip&&!sub)for(int i=0;i<n;i++)if(skip[i]==1)wdp[i]=rk[i].Wdot*gfs_vp_ring_factor(cur+i);      /* a patch tick has no rates for prescribed cells */
  if(vp>0&&vtarget&&k<N)gfs_var_volume_projection(w,cur,vtarget,skip,vp);
  /* bounds measured at the tick (report only: steps are not changed inside a macro step) */
  if(sub){
   double*pb=R.nr>0?malloc((size_t)R.nr*sizeof(double)):NULL;
   if(pb&&gfs_var_cell_bounds(R.w,pb))for(int q=0;q<R.nr;q++){const int i=R.cell[q];if(i<n&&!held[i])bound[i]=pb[q];}
   free(pb);
  }else if(gfs_var_cell_bounds(w,bound))for(int i=0;i<n;i++)if(!(skip&&skip[i]))bound[i]=fmin(bound[i],bg[i]);
  if(k==N){      /* state of the closing evaluation: start of the slow part of the next patch step */
   if(gfs_vp_carry_state_n!=n){free(gfs_vp_carry_state);gfs_vp_carry_state=malloc((size_t)n*sizeof(*gfs_vp_carry_state));gfs_vp_carry_state_n=gfs_vp_carry_state?n:0;}
   if(gfs_vp_carry_state)memcpy(gfs_vp_carry_state,cur,(size_t)n*sizeof(*cur));
  }
  if(patch&&slow_on&&k==N&&R.nr>0){      /* closing value of the slow part: whole - patch at the closing state */
   memcpy(out,cur,(size_t)n*sizeof(*out));
   if(!(gfs_var_diffusion_horizon(2*H),distB?gfs_vp_dist_patch_evaluate(&R,&DP,c,out,hf,gfs_vp_dist_inject(0)):(!gfs_vp_dist_inject(0)&&gfs_vp_region_evaluate(&R,c,out,hf)))){ok=0;why=100+R.audit.failure;if(gfs_vp_dist_sim)continue;break;}
   gfs_var_cell_bounds_set(w,bound);
   for(int q=0;q<R.nr;q++){const int i=R.cell[q];if(i>=n||held[i])continue;
    const GfsVarPressureState*st=out+i;const GfsVarPressureRate*rp=R.r+q;
    const double fh[2]={rk[i].force[0]-(has_gravity?gk[i][0]:0),rk[i].force[1]-(has_gravity?gk[i][1]:0)};
    for(int d=0;d<2;d++){slow[i][d]=(dg?fh[d]:rk[i].force[d])-rp->force[d];slow[i][5+d]=fh[d]-rp->force[d];}
    slow[i][2]=(-cur[i].P*rk[i].Vdot+(cur[i].U/cur[i].K)*rk[i].Kdot)-(-st->P*rp->Vdot+(st->U/st->K)*rp->Kdot);
    slow[i][3]=(fh[0]*cur[i].v[0]+fh[1]*cur[i].v[1])-(rp->force[0]*st->v[0]+rp->force[1]*st->v[1]);
    slow[i][4]=rk[i].Wdot-rp->Wdot;}
  }
  const int klist=lazy&&sub,kn=klist?nfl:n;
  for(int li=0;li<kn;li++){
   const int i=klist?flist[li]:li;
   if(skip&&skip[i])continue;
   if(sub&&held[i])continue;
   const double m=cur[i].m;double Fh[2],e=-cur[i].P*rk[i].Vdot+(cur[i].U/cur[i].K)*rk[i].Kdot,fv=0;
   for(int d=0;d<2;d++){Fh[d]=rk[i].force[d]-(has_gravity&&!sub?gk[i][d]:0);fv+=Fh[d]*cur[i].v[d];}      /* patch rates carry no gravity */
   if(has_gravity&&!(gm>0))for(int d=0;d<2;d++)gacc[i][d]=gk[i][d]/m;
   const double wq=HELD(i)?.5*H:wk,wp=HELD(i)?.5*H:.5*hf;      /* held cell: the closing half of its one step H */
   if(k==N&&gfs_vp_carry_n==n){gfs_vp_carry_e[i]=e;gfs_vp_carry_fv[i]=fv;}
   Ust[i]+=wq*e;eprev[i]=e;
   if(patch&&!held[i]){defect+=(k==N?wq-.5*H:wq)*(e+fv);if(k==N)for(int d=0;d<2;d++)dpin[d]-=.5*H*(dg?Fh[d]:rk[i].force[d]);}
   Wst[i]+=wq*rk[i].Wdot;wfresh[i]=rk[i].Wdot;
   double vs[2];
   pend[i]+=wp*fv;            /* the half of this tick that belongs to the step that ends */
   const double wF=.5*hi[i];      /* closing half kick of the cell's step */
   for(int d=0;d<2;d++){const double F=dg?Fh[d]:rk[i].force[d],dv=wF*F/m,dvh=wF*Fh[d]/m;pend[i]-=m*dvh*(vh[i][d]+.5*dv);vs[d]=vh[i][d]+dv;}
   Ust[i]+=pend[i];pend[i]=0;
   if(patch&&k==N&&!held[i]){      /* closing impulse of the slow part */
    const double ws=.5*(H-hf);double ke=0;
    for(int d=0;d<2;d++){const double dv=ws*slow[i][d]/m,dvh=ws*slow[i][5+d]/m;ke+=m*dvh*(vs[d]+.5*dv);vs[d]+=dv;}
    Ust[i]+=ws*(slow[i][2]+slow[i][3])-ke;Wst[i]+=ws*slow[i][4];defect+=ws*(slow[i][2]+slow[i][3]);
   }
   if(hi[i]/bound[i]>worst){double*q=gfs_vp_worst_info;q[0]=i;q[1]=cur[i].x[0];q[2]=cur[i].x[1];q[3]=cur[i].V;q[4]=cur[i].m;q[5]=hi[i];q[6]=bound[i];q[7]=HELD(i);}
   worst=fmax(worst,hi[i]/bound[i]);
   if(k<N){
    pend[i]=.5*hf*fv;
    for(int d=0;d<2;d++){const double F=dg?Fh[d]:rk[i].force[d],dv=.5*hi[i]*F/m,dvh=.5*hi[i]*Fh[d]/m;pend[i]-=m*dvh*(vs[d]+.5*dv);vh[i][d]=vs[d]+dv;ah[i][d]=F/m;}
   }else for(int d=0;d<2;d++)vh[i][d]=vs[d];
  }
 }
 free(act);free(alist);free(flist);
 if(gfs_vp_dist_sim&&patch)ok=gfs_vp_dist_and(ok);      /* stage 0: every rank enters the remainder sums below, or none (patch is the same on every rank) */
 if(ok&&patch){
  /* remainder of the energy identity (two time weights): heat of the held cells of the patch (guard rings and
   * samples) */
  /* The energy remainder is shared in proportion to the THERMAL ENERGY of the recipients (one common factor), not
   * their mass: next to a strong shock the held cells differ by many orders of magnitude in energy, and the exchange
   * that the two quadratures disagree about belongs to the cells that carry it; a cold cell cannot be driven to a
   * negative energy by its neighbours' share. The momentum remainder stays a uniform velocity change (by mass). */
  long double mg=0,uh=0;for(int i=0;i<n;i++)if(held[i]==2){mg+=b[i].m;uh+=Ust[i];}
  if(gfs_vp_dist_sim){long double v[3]={mg,uh,defect};MPI_Allreduce(MPI_IN_PLACE,v,3,MPI_LONG_DOUBLE,MPI_SUM,MPI_COMM(gfs_vp_dist_sim));mg=v[0];uh=v[1];defect=v[2];}
  if(mg>0&&uh>0&&defect<uh){const double fe=(double)(1-defect/uh);for(int i=0;i<n;i++)if(held[i]==2)Ust[i]*=fe;}
  else{ok=0;why=9;}
  /* momentum: every whole evaluation has zero total force, so the momentum change of the macro step is the
   * difference between the fine and the one-step quadrature of the traction between the inner patch and the held
   * cells; the guard rings take the missing impulse (uniform velocity change, its kinetic energy from their heat) */
  long double dp[2]={dpin[0],dpin[1]};for(int q=0;q<R.nr;q++){const int i=R.cell[q];if(i<n&&!held[i])for(int d=0;d<2;d++)dp[d]+=(long double)b[i].m*(vh[i][d]-b[i].v[d]);}      /* i >= n: a cell of another rank (design B), summed by its owner */
  if(gfs_vp_dist_sim)MPI_Allreduce(MPI_IN_PLACE,dp,2,MPI_LONG_DOUBLE,MPI_SUM,MPI_COMM(gfs_vp_dist_sim));
  if(mg>0){const double dv[2]={(double)(-dp[0]/mg),(double)(-dp[1]/mg)};
   for(int i=0;i<n;i++){if(held[i]!=2)continue;
    Ust[i]-=b[i].m*(vh[i][0]*dv[0]+vh[i][1]*dv[1]+.5*(dv[0]*dv[0]+dv[1]*dv[1]));vh[i][0]+=dv[0];vh[i][1]+=dv[1];}
   static long mc=0;if(mc++%50==0)fprintf(stderr,"[BLOCK_REGION] momentum remainder of the step %.3e %.3e -> guard velocity change %.3e %.3e\n",(double)dp[0],(double)dp[1],dv[0],dv[1]);}
  static long pc=0;
  if(pc++%50==0){long double ug=0;for(int i=0;i<n;i++)if(held[i]==2)ug+=b[i].U;
   fprintf(stderr,"[BLOCK_REGION] t=%.9g H=%.6g ticks %d patch cells %d (fresh %ld) slots %d of %d | identity remainder %.3e = %.3e of the guard thermal energy\n",gfs_rk4_context_time+H,H,N,R.nr,nfresh,R.nt,n,(double)defect,ug>0?(double)(defect/ug):0);}
 }
 if(ok)for(int i=0;i<n;i++){
  out[i]=cur[i];
  if(skip&&skip[i])continue;
  out[i].W=Wst[i];
  out[i].v[0]=vh[i][0];out[i].v[1]=vh[i][1];out[i].U=Ust[i];out[i].fraction=out[i].W;out[i].fraction_valid=1;
  if(!(out[i].U>0)||!isfinite(out[i].U)){ok=0;bad=i;why=4;break;}
 }
 if(ok&&scalar){for(int i=0;i<n;i++){dc[i]=dacc[i]/H;dye_stage[i]=dye0[i]+H*dc[i]/b[i].m;}ok=!gfs_vp_dist_inject(1)&&gfs_var_pressure_set_dye(w,dye_stage);if(!ok&&gfs_vp_dist_sim)why=5;}
 ok=gfs_vp_dist_and(ok);      /* stage 0: the dye stage is inside the last status reduction (a rejected step resets the dye) */
 free(dacc);free(dprev);
 if(ok){
  static long calls=0;
  if(calls++%50==0||worst>1.5){
   fprintf(stderr,"[BLOCK_KDK] t=%.9g H=%.6g ticks=%d cells with a bound below H: %ld of %d, at the tick: %ld%s worst step/bound %.3f\n",
    gfs_rk4_context_time+H,H,N,nfine,n,patch?nfresh:(long)(N>1?n:0),patch?" (patch)":"",worst);
   if(sel)fprintf(stderr,"[BLOCK_KDK] macro step = (top step)/2^%d, estimated work %.3f of whole-mesh ticks%s\n",seljump,selcost,patch?"":" (patch could not be built: whole-mesh ticks)");
   if(sel&&!patch)fprintf(stderr,"[BLOCK_KDK] patch build failed at point %d\n",gfs_vp_region_why);
  }
  *Hout=H;gfs_vp_step_worst=gfs_vp_dist_max(worst);
  if(cyl){static int wf=-1;if(wf<0){const char*e=getenv("GFS_VAR_WALL_FORCE");wf=e?atoi(e):0;}
   if(wf>0)fprintf(stderr,"[WALL_CONTACT] t=%.9g H=%.6g contacts %ld impulse on the wall %.9e %.9e (mean force %.6e %.6e) rule %s\n",
    gfs_rk4_context_time+H,H,gfs_vp_contact_n,gfs_vp_contact_imp[0],gfs_vp_contact_imp[1],gfs_vp_contact_imp[0]/H,gfs_vp_contact_imp[1]/H,gfs_vp_contact_elastic()?"elastic":"inelastic");}
 }else fprintf(stderr,"[BLOCK_KDK_FAIL] t=%.9g H=%.6g ticks done %d of %d reason %d cell %d%s\n",gfs_rk4_context_time,H,ticks,N,why,bad,
   why==3?" (predicted thermal energy not positive)":why==4?" (final thermal energy not positive)":why>=10?" (operator failure code = reason-10)":"");
 if(!ok&&bad>=0)fprintf(stderr,"[BLOCK_KDK_FAIL] cell %d at (%.6g,%.6g) U %.6g -> %.6g\n",bad,cur[bad].x[0],cur[bad].x[1],b[bad].U,cur[bad].U);
 if(ok)gfs_vp_dh_macro=2*H;
 gfs_var_diffusion_horizon(gfs_vp_dh_macro);
 gfs_vp_region_free(&R);free(held);free(slow);gfs_vp_dist_patch_free(&DP);free(dpsi);
 #undef HELD
 free(bound);free(Ust);free(eprev);free(hi);free(vh);free(ah);free(lev);free(bg);free(pend);free(gacc);free(Wp);free(wdp);free(Wst);free(wfresh);
 return ok;
}
/* ADOPTED CONFIGURATION AS THE DEFAULT (user decision 2026-11-30: local ticks + metric split, on top of the unified
 * rules of 2026-11-29). A switch that the environment does not set takes the adopted value, so the program without
 * any of these variables runs the adopted algorithm in two dimensions. A variable that is set wins: an earlier configuration is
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
  {"GFS_VAR_AV_SYMMETRIC","1"},{"GFS_VAR_FACE_BOUND_HESSIAN","1"},{"GFS_VAR_AV_BOUND_IMPEDANCE","1"},
  {"GFS_VAR_CONTACT_DISCRETE","1"},{"GFS_VAR_AV_PAIR_SIGNAL","1"},{"GFS_VAR_AV_IMPEDANCE_SPLIT","1"},
  {"GFS_VAR_AV_FIT","1"},{"GFS_VAR_AV_NATIVE_FLOOR","0"},{"GFS_VAR_AV_STRAIN_SWITCH","0"},
  {"GFS_VAR_VOLUME_MATCH","2"},{"GFS_VAR_WEIGHT_PAIR_IMPEDANCE","1"},{"GFS_VAR_OWNERSHIP_SCALE","1e9"},
  {"GFS_VAR_WEIGHT_LOCAL","8"},{"GFS_VAR_NO_CFL_RETRY","1"},{"GFS_VAR_BOUND_COUPLED","1"},
  {"GFS_VAR_PAIR_BLOCK","1"},{"GFS_VAR_WALL_APPROACH","0"},
  {"GFS_VAR_METRIC_SPLIT","2"},{"GFS_VAR_BLOCK_KDK","6"},{"GFS_VAR_BLOCK_REGION","3"},{"GFS_VAR_BLOCK_REJECT","1"},{"GFS_VAR_KIN_GEOM","1"},{"GFS_VAR_HEAT_EXACT","1"},
  {"GFS_VAR_AV_SQUEEZE","2"},{"GFS_FV_CELL_SEARCH_BALL","1"},{"GFS_FV_CELL_SEARCH_LOCALW","1"}};
 for(size_t q=0;q<sizeof(kv)/sizeof(kv[0]);q++)setenv(kv[q][0],kv[q][1],0);
}
static double gfs_variational_pressure_native_body(SimParameters*s){
 gfs_var_adopted_defaults();
 double total_begin=MPI_Wtime();
 const char*ic=getenv("EUNHA_IC"),*dt_env=getenv("GFS_MATERIAL_DT");
 double cap=dt_env?strtod(dt_env,NULL):0;
 int rt=ic&&!strcmp(ic,"rt"),kh=ic&&!strcmp(ic,"kh"),sedov=ic&&!strcmp(ic,"sedov2d");
 int cylinder=gfs_material_cylinder_mode();
 const int gresho=ic && !strcmp(ic,"gresho");
 /* distributed runner (gfs_variational_pressure_dist.inc): every rank runs this with its own particles */
 gfs_vp_dist_sim=gfs_vp_dist_mode()&&NID(s)>1?s:NULL;
 if(gfs_vp_dist_sim){if(!gfs_vp_dist_hold)gfs_vp_dist_block_free(&gfs_vp_db);gfs_vp_dist_hold=0;
  if(!kh||cylinder){
   fprintf(stderr,"[DIST] the distributed runner supports the periodic KH box (stage 5)\n");MPI_Abort(MPI_COMM(s),99);}
  {const char*ol=getenv("GFS_VAR_OWNERSHIP_LOCAL"),*vpj=getenv("GFS_VAR_VOLUME_PROJECT");      /* per-rank sweep counts / per-rank projections */
   if((ol&&!strcmp(ol,"1"))||(vpj&&atoi(vpj)>0)){fprintf(stderr,"[DIST] GFS_VAR_OWNERSHIP_LOCAL=1 and GFS_VAR_VOLUME_PROJECT>0 are not supported by the distributed runner\n");MPI_Abort(MPI_COMM(s),99);}}}
 if(!(rt||kh||sedov||gresho||cylinder)||!(cap>0)||(NID(s)!=1&&!gfs_vp_dist_sim)||GAS_EVOLMETHOD(s)!=3||
    Xmin_HydroExam(s)!=0||Ymin_HydroExam(s)!=0){
  fprintf(stderr,"[VAR_PRESSURE] unsupported native execution settings\n");MPI_Abort(MPI_COMM(s),99);
 }
 ptrdiff_t nn=VORO_NP(s);if(nn<=0||nn>INT_MAX)MPI_Abort(MPI_COMM(s),99);int n=(int)nn;
 treevorostressrk4particletype*p=(void*)VORORK4_TBP(s);
 if(gfs_vp_dist_sim){      /* a kept block addresses the own particles by their place: same particles, same order, on every rank */
  int same=!gfs_vp_db.active||gfs_vp_db.n==n;
  if(gfs_vp_db.active&&same)for(int i=0;i<n&&same;i++)same=gfs_vp_db.lid[i]==(long long)PINDX(p+i);
  if(!gfs_vp_dist_and(same)){fprintf(stderr,"[DIST] rank %d: the particles changed their order while the block was kept\n",MYID(s));MPI_Abort(MPI_COMM(s),99);}}
 int scalar=gfs_material_diff_enabled();
 int64_t *ids=NULL;double *data=NULL,*dc=NULL,*dye_stage=NULL,*dye_initial=NULL;
 if(scalar){
    if(!kh)MPI_Abort(MPI_COMM(s),99);
    ids=malloc(n*sizeof(*ids));data=malloc(5*(size_t)n*sizeof(*data));
    if(!data||!ids)MPI_Abort(MPI_COMM(s),99);
    double *m=data,*y=m+n;dye_initial=y+n;dc=dye_initial+n;dye_stage=dc+n;
    for(int i=0;i<n;i++){ids[i]=PINDX(p+i);m[i]=p[i].mass;y[i]=p[i].y;}
    if(gfs_vp_dist_mode()&&NID(s)>1){      /* distributed runner: the dye table of the module holds every particle on every rank
                                             * (as with the replicated view; the snapshot of the host reads it by id); begun once */
     static int begun=0;
     if(!begun){begun=1;int nr=NID(s),*cnt=malloc((size_t)nr*sizeof(int)),*off=malloc((size_t)nr*sizeof(int));long tot=0;
      MPI_Allgather(&n,1,MPI_INT,cnt,1,MPI_INT,MPI_COMM(s));for(int r=0;r<nr;r++){off[r]=(int)tot;tot+=cnt[r];}
      int64_t*ai=malloc((size_t)tot*sizeof(int64_t));double*am=malloc((size_t)tot*sizeof(double)),*ay=malloc((size_t)tot*sizeof(double));
      if(!cnt||!off||!ai||!am||!ay)MPI_Abort(MPI_COMM(s),99);
      MPI_Allgatherv(ids,n,MPI_INT64_T,ai,cnt,off,MPI_INT64_T,MPI_COMM(s));MPI_Allgatherv(m,n,MPI_DOUBLE,am,cnt,off,MPI_DOUBLE,MPI_COMM(s));MPI_Allgatherv(y,n,MPI_DOUBLE,ay,cnt,off,MPI_DOUBLE,MPI_COMM(s));
      if(!gfs_material_dye_begin((int)tot,ai,am,ay,gfs_rk4_context_time))MPI_Abort(MPI_COMM(s),99);
      free(cnt);free(off);free(ai);free(am);free(ay);}
    }else
    if(!gfs_material_dye_begin(n,ids,m,y,gfs_rk4_context_time))MPI_Abort(MPI_COMM(s),99);
    {int bad=0;
     #pragma omp parallel for schedule(static) reduction(|:bad) if(n>4096)
     for(int i=0;i<n;i++)if(!gfs_material_dye_get(ids[i],m[i],y[i],gfs_rk4_context_time,dye_initial+i))bad=1;
     if(bad)MPI_Abort(MPI_COMM(s),99);}
 }
 GfsVarPressureConfig c={0};c.n=n;c.bc[0]=cylinder?2:0;c.bc[1]=rt?1:0;
 c.L[0]=Xmax_HydroExam(s);c.L[1]=Ymax_HydroExam(s);c.gamma=GAS_GAMMA(s);
 c.kappa=.4;c.power=.2;c.pref=2.5;c.pair_limit=.9;c.cfl=.2;
 c.gravity[0]=GAS_ACCX(s);c.gravity[1]=GAS_ACCY(s);
 const char*frozen=getenv("GFS_VAR_PRESSURE_FROZEN"),*cf=getenv("GFS_VAR_PRESSURE_CFL");
 c.dynamic=!(frozen&&!strcmp(frozen,"1"));if(cf)c.cfl=strtod(cf,NULL);
 /* cfl: the bounds are cfl x (linear stability limit 2/omega) and cfl x h/(c_i + c_j + ...), i.e. a Courant number
  * of cfl/2 in the usual h/c sense. Up to v169 the cap was 0.2 (Courant 0.1); v170 (2026-12-03, user: raise the CFL)
  * allows up to 0.5 (Courant 0.25, half the linear limit) for tests through GFS_VAR_PRESSURE_CFL. */
 if(!(c.cfl>0&&c.cfl<=.5)||(!rt&&(c.gravity[0]!=0||c.gravity[1]!=0)))MPI_Abort(MPI_COMM(s),99);
 const int root=gfs_material_mpi_rank()<=0;
 gfs_vp_mb_c=&c;gfs_vp_mb_n=n;gfs_vp_mb_scalar=scalar;
 if(getenv("GFS_VAR_DIST_TEST"))gfs_vp_dist_test(&c,n,p,scalar,dye_initial);      /* DIAGNOSTIC, all ranks, first call */
 if(gfs_vp_mb_on()&&(cylinder||rt||sedov||gresho||c.gravity[0]!=0||c.gravity[1]!=0)){fprintf(stderr,"[MPI_BLOCKS] only the periodic box is supported\n");MPI_Abort(MPI_COMM(s),99);}
 /* v260 (parallel efficiency): the six state arrays are kept between steps and zeroed in parallel (they were calloc'ed
  * and page-faulted by the main thread every step, ~4 % of the KH wall time at 16 threads) */
 static GfsVarPressureState*kb=NULL,*ka=NULL,*kout=NULL;static GfsVarPressureRate*kr0=NULL,*kr1=NULL,*krend=NULL;static int kcap=0;
 if(n>kcap){free(kb);free(ka);free(kout);free(kr0);free(kr1);free(krend);kcap=n+n/8+16;
  kb=malloc((size_t)kcap*sizeof(*kb));ka=malloc((size_t)kcap*sizeof(*ka));kout=malloc((size_t)kcap*sizeof(*kout));
  kr0=malloc((size_t)kcap*sizeof(*kr0));kr1=malloc((size_t)kcap*sizeof(*kr1));krend=malloc((size_t)kcap*sizeof(*krend));
  if(!kb||!ka||!kout||!kr0||!kr1||!krend)MPI_Abort(MPI_COMM(s),99);}
 GfsVarPressureState*b=kb,*a=ka,*out=kout;GfsVarPressureRate*r0=kr0,*r1=kr1,*rend=krend;
 #pragma omp parallel for schedule(static) if(n>4096)
 for(int i=0;i<n;i++){memset(b+i,0,sizeof(*b));memset(a+i,0,sizeof(*a));memset(out+i,0,sizeof(*out));
  memset(r0+i,0,sizeof(*r0));memset(r1+i,0,sizeof(*r1));memset(rend+i,0,sizeof(*rend));}
 unsigned char*prescribed=NULL;
 double h=0;GfsVarPressureAudit audit[3]={{0}};int success=0,attempt=0;
 if(root){
  static GfsVarPressureWorkspace*saved=NULL;
  static GfsVarPressureConfig saved_config;
  static double saved_time=-HUGE_VAL;
  static double previous_cfl_drop_rate=0, drop_rate_trend=0, previous_h=0;
  const char*reuse_env=getenv("GFS_VAR_PRESSURE_REUSE"),*predict_env=getenv("GFS_VAR_PRESSURE_RETRY_PREDICT"),*early_env=getenv("GFS_VAR_PRESSURE_EARLY_CFL");
  int reuse=!(reuse_env&&!strcmp(reuse_env,"0"));
  int predict=predict_env&&!strcmp(predict_env,"1");
  int early=!(early_env&&!strcmp(early_env,"0"));
  /* GFS_VAR_NO_CFL_RETRY=1: a step chosen from the bound of its start state is not repeated when the
   * bound measured at the half-step state is smaller (no trial-and-reject on the step size; the largest
   * ratio is reported). Real failures (negative volume or energy, power defect) still halve the step. */
  static int no_cfl_retry=-1;static double worst_stage_ratio=1;static long stage_exceeded=0;
  if(no_cfl_retry<0){const char*e=getenv("GFS_VAR_NO_CFL_RETRY");no_cfl_retry=e&&!strcmp(e,"1");}
  if(no_cfl_retry)early=0;
  if(saved&&(!reuse||memcmp(&saved_config,&c,sizeof(c)))){gfs_var_pressure_destroy(saved);saved=NULL;previous_cfl_drop_rate=0;drop_rate_trend=0;previous_h=0;}
  if(!saved){saved=gfs_var_pressure_create(&c);saved_config=c;saved_time=-HUGE_VAL;}
  GfsVarPressureWorkspace*w=saved;gfs_vp_centred_w=w;
  const char *coord=getenv("LAG_VAR_EXTENSIVE_ENERGY");
  int extensive=coord && !strcmp(coord,"1");
  if(!w || !gfs_var_set_extensive(w,extensive))MPI_Abort(MPI_COMM(s),99);
  if(!w)MPI_Abort(MPI_COMM(s),99);
  GfsVarPressurePerformance perf0,perf1;gfs_var_pressure_performance(w,&perf0);
  long double inputE=0;
  #pragma omp parallel for schedule(static) if(n>4096)
  for(int i=0;i<n;i++){
   b[i]=(GfsVarPressureState){{p[i].x,p[i].y},{p[i].vx,p[i].vy},p[i].mass,0,
                            p[i].weight.W,p[i].weight_thermal.V,p[i].weight_thermal.U,0};
   b[i].K=(c.gamma-1)*b[i].U*pow(b[i].V,c.gamma-1)/pow(b[i].m,c.gamma);
  }
  for(int i=0;i<n;i++)inputE+=b[i].U+.5L*b[i].m*(b[i].v[0]*b[i].v[0]+b[i].v[1]*b[i].v[1]);
  GfsVarPressureBoundaryAudit boundary[3]={{0}};double contact[2]={0},block_work=0;
  {int any=0;for(int i=0;i<n&&!any;i++)any=gfs_vp_prescribed_kind((long long)PINDX(p+i));
   if(any){prescribed=malloc((size_t)n);if(!prescribed)MPI_Abort(MPI_COMM(s),99);int count[3]={0};
    for(int i=0;i<n;i++){prescribed[i]=(unsigned char)gfs_vp_prescribed_kind((long long)PINDX(p+i));count[prescribed[i]]++;}
    static int told=0;if(!told){told=1;fprintf(stderr,"[VAR_PRESCRIBED] evolved %d, analytic orbit %d, static %d\n",count[0],count[1],count[2]);}}
   gfs_var_bound_mask(prescribed);gfs_vp_stage_skip=prescribed;}
  /* Measure the acoustic bound at the accepted state before predicting contacts. */
  double face_h=0;
  gfs_var_face_horizon(w,.5*face_h);
  if(scalar && !gfs_var_pressure_set_dye(w,dye_initial))MPI_Abort(MPI_COMM(s),99);
  /* The evaluation that closed the previous block step (state out, no face horizon) is the evaluation this step
   * starts from when the host hands back the same state in the same order: it is then taken over instead of being
   * repeated (GFS_VAR_BLOCK_FSAL=0 switches the reuse off). */
  static GfsVarPressureState*fs_s=NULL;static GfsVarPressureRate*fs_r=NULL;static GfsVarPressureAudit fs_a;
  static int fs_n=0;static double fs_t=0;static GfsVarPressureWorkspace*fs_w=NULL;static long fs_used=0,fs_missed=0;
  static int fs_carry=0;      /* the stored evaluation is the closing tick of the last step (continuous ticks) */
  static double*fs_dye=NULL;  /* tracer values of the stored evaluation (runs with a passive scalar) */
  int fs_hit=0,fs_open=0,fs_stale=0;
  {static int on=-1;if(on<0){const char*e=getenv("GFS_VAR_BLOCK_FSAL");on=!(e&&!strcmp(e,"0"));}
   /* v228: in the distributed runner too, when the block of the ranks was kept (no migration: same particles, same order,
    * same workspaces as at the closing evaluation). Every rank takes part in the decision; one rank that does not
    * recognise its state makes all ranks evaluate (the evaluation is collective). GFS_VAR_DIST_FSAL=0: never. */
   static int dfs=-1;if(dfs<0){const char*e=getenv("GFS_VAR_DIST_FSAL");dfs=!(e&&!strcmp(e,"0"));}
   const int fs_pre=on&&fs_n==n&&fs_w==w&&fs_t==gfs_rk4_context_time&&gfs_vp_block_levels()>=0&&(!scalar||fs_dye)&&(!gfs_vp_dist_sim||(dfs&&gfs_vp_db.active&&gfs_vp_db.n==n));
   if(fs_pre||(on&&gfs_vp_dist_sim&&dfs&&gfs_vp_block_levels()>=0)){
    fs_hit=fs_pre;
    /* passive scalar: the host re-derives the tracer from its own update and agrees with the value the closing
     * evaluation saw to 4 ulp (checked by the host at the end of every step); the stored evaluation is taken
     * over within that tolerance */
    if(scalar)for(int i=0;i<n&&fs_hit;i++)fs_hit=fabs(dye_initial[i]-fs_dye[i])<=8*DBL_EPSILON*(1+fabs(fs_dye[i]));
    if(fs_hit){int miss=0;      /* v260: parallel comparison and copies */
     #pragma omp parallel for schedule(static) reduction(|:miss) if(n>4096)
     for(int i=0;i<n;i++)if(!(b[i].x[0]==fs_s[i].x[0]&&b[i].x[1]==fs_s[i].x[1]&&b[i].v[0]==fs_s[i].v[0]&&b[i].v[1]==fs_s[i].v[1]&&
      b[i].m==fs_s[i].m&&b[i].W==fs_s[i].W&&b[i].V==fs_s[i].V&&b[i].U==fs_s[i].U))miss=1;
     fs_hit=!miss;}
    if(gfs_vp_dist_sim)fs_hit=gfs_vp_dist_and(fs_hit);
    if(fs_hit){
     #pragma omp parallel for schedule(static) if(n>4096)
     for(int i=0;i<n;i++){b[i]=fs_s[i];r0[i]=fs_r[i];}
     audit[0]=fs_a;fs_used++;fs_open=fs_carry;}else fs_missed++;
   }
   /* state returned by a step without a closing evaluation and not recognised (reordered by the host): its stored
    * volumes belong to the predicted weights, so the start evaluation below replaces them */
   if(!fs_hit&&fs_carry&&(fs_n==n||gfs_vp_dist_sim))fs_stale=1;      /* distributed runner: the migration changes n and the order */
   fs_n=0;
  }
  int base_ok=fs_hit||((!cylinder||gfs_vp_cylinder_boundary(s,w,b,gfs_rk4_context_time))&&gfs_vp_whole_evaluate(w,b,r0,audit));
  /* GFS_VAR_DUMP_RATES=<file> (DIAGNOSTIC, frozen-state audit): write id x y vx vy m V U W Vdot Wdot fx fy heat of every cell
   * at the first evaluation, then stop */
  {const char*dr=getenv("GFS_VAR_DUMP_RATES");if(dr&&(base_ok||audit[0].failure==12)){      /* failure 12 = power identity, expected with GFS_VAR_EXACT_GRAD (gradients not from the fit) */FILE*fo=fopen(dr,"w");
    if(fo){for(int i=0;i<n;i++)fprintf(fo,"%lld %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",(long long)PINDX(p+i),b[i].x[0],b[i].x[1],b[i].v[0],b[i].v[1],b[i].m,b[i].V,b[i].U,b[i].W,r0[i].Vdot,r0[i].Wdot,r0[i].force[0],r0[i].force[1],r0[i].heat);fclose(fo);}
    fprintf(stderr,"[DUMP_RATES] wrote %s\n",dr);MPI_Abort(MPI_COMM(s),0);}}
  double (*grav0)[2]=malloc((size_t)n*sizeof(*grav0)),(*grav1)[2]=malloc((size_t)n*sizeof(*grav1));
  if(!grav0||!grav1)MPI_Abort(MPI_COMM(s),99);
  int has_gravity=base_ok&&gfs_var_gravity_force(w,grav0);
  double *vmrate=getenv("GFS_VAR_VOLUME_MATERIAL")||getenv("GFS_VAR_VOLUME_PROJECT")?calloc((size_t)n,sizeof(double)):NULL,*vtarget=vmrate?malloc((size_t)n*sizeof(double)):NULL;
  double *vstrain=vmrate&&getenv("GFS_VAR_WEIGHT_LEAK")?calloc((size_t)n,sizeof(double)):NULL;
  if(cylinder)gfs_var_pressure_boundary_audit(w,boundary);
  double projection=0;
  if(!fs_stale)for(int i=0;i<n;i++)projection=fmax(projection,fabs(b[i].V/p[i].weight_thermal.V-1));
  projection=gfs_vp_dist_max(projection);
  if(!base_ok||projection>1e-8){
   fprintf(stderr,"[VAR_PRESSURE_INITIAL_REJECT] t=%.17g failure=%d V_projection=%.17g E_projection=%.17Lg; use a certified initial projection or matching checkpoint\n",gfs_rk4_context_time,audit[0].failure,projection,(long double)audit[0].energy-audit[0].potential-inputE);
  }else{
   h=fmin(cap,audit[0].dt);if(gfs_rk4_step_ceiling>0)h=fmin(h,gfs_rk4_step_ceiling);
   /* Estimate the bound at the Euler stage from the last accepted
    * local slope.  Solve h <= C0 - rate*h for the first trial only.
    * Each trial still evaluates the geometric and hydrodynamic CFL. */
   int predicted=predict && saved_time==gfs_rk4_context_time &&
                 previous_cfl_drop_rate>0;
   if(predicted){
    /* Each rate is an interval-average, centred on that step. Predict the
     * next centre using the two most recent rates and their true intervals.
     * Use the larger rate when the decline relaxes. Acceptance is unchanged. */
    double span=.5*(previous_h+h);
    double rate=previous_cfl_drop_rate+span*fmax(0.0,drop_rate_trend);
    h=fmin(h,audit[0].dt/(1+rate));
   }
   int retried_stage_bound=0;
   double begin=MPI_Wtime();
   if(gfs_vp_block_levels()>=0){
    if(getenv("GFS_VAR_VOLUME_MATERIAL"))MPI_Abort(MPI_COMM(s),99);
    /* GFS_VAR_VOLUME_PROJECT=m: position-level volume matching towards the stored volumes (first call: the
     * geometric volumes), after every tick inside the macro step and at its synchronised end */
    static int vp=-1;static double*t0=NULL;static long long*tid=NULL;static int tn=0;
    if(vp<0){const char*e=getenv("GFS_VAR_VOLUME_PROJECT");vp=e?atoi(e):0;}
    if(vp>0){
     int same=tn==n;for(int i=0;i<n&&same;i++)same=tid[i]==(long long)PINDX(p+i);
     if(!same){free(t0);free(tid);t0=malloc((size_t)n*sizeof(double));tid=malloc((size_t)n*sizeof(long long));if(!t0||!tid)MPI_Abort(MPI_COMM(s),99);
      for(int i=0;i<n;i++){t0[i]=b[i].V;tid[i]=(long long)PINDX(p+i);}tn=n;}
    }
    if(getenv("GFS_VAR_REGION_TEST")){double*bd=malloc((size_t)n*sizeof(double));
     if(bd&&gfs_var_cell_bounds(w,bd)){gfs_vp_region_test(w,&c,n,b,r0,bd);gfs_var_cell_bounds_set(w,bd);}free(bd);}
    if(getenv("GFS_VAR_BLOCK_TEST")){double*bd=malloc((size_t)n*sizeof(double));
     if(bd&&gfs_var_cell_bounds(w,bd)){gfs_vp_block_test(w,&c,n,b,r0);gfs_var_cell_bounds_set(w,bd);}free(bd);}
    for(attempt=0;attempt<10;attempt++){
     double H=0;
     gfs_vp_carry_on=fs_open&&attempt==0;
     int ok=gfs_vp_block_kdk(p,w,&c,n,gfs_vp_block_levels(),cap,ldexp(1.,-attempt),b,r0,audit,grav0,has_gravity,prescribed,a,r1,audit+1,grav1,out,&H,scalar,dye_initial,dc,dye_stage,vp>0?t0:NULL,
      cylinder?s:NULL,boundary[0].external_power,&block_work);
     /* GFS_VAR_BLOCK_REJECT=1 (2026-11-30, test): the steps of a macro step are chosen from the bounds of its start.
      * If a bound measured at a tick shows that a cell used more than half of its linear stability limit
      * ((step)/(bound) > 1/(2 cfl), the threshold of the closing evaluation below), the macro step is repeated
      * with half the steps, as after a failed evaluation. */
     {static double rej=-1;if(rej<0){const char*e=getenv("GFS_VAR_BLOCK_REJECT");rej=e?atof(e):0;if(rej==1)rej=1/(2*c.cfl);}      /* a value > 1 = the threshold itself (test) */
      if(ok&&rej>1&&attempt<9&&gfs_vp_step_worst>rej){
       static long nrej=0;if(nrej++<20||nrej%100==0)fprintf(stderr,"[BLOCK_REJECT] t=%.9g H=%.6g step/bound %.3f (rejected macro steps so far %ld) cell %d id %lld at (%.6f,%.6f) V %.4e m %.4e own step %.4e bound %.4e held %d\n",gfs_rk4_context_time,H,gfs_vp_step_worst,nrej,(int)gfs_vp_worst_info[0],(long long)PINDX(p+(int)gfs_vp_worst_info[0]),gfs_vp_worst_info[1],gfs_vp_worst_info[2],gfs_vp_worst_info[3],gfs_vp_worst_info[4],gfs_vp_worst_info[5],gfs_vp_worst_info[6],(int)gfs_vp_worst_info[7]);
       ok=0;}}
     gfs_var_face_horizon(w,0);
     static int cont=-1;if(cont<0){const char*e=getenv("GFS_VAR_BLOCK_CONTINUE");cont=!(e&&!strcmp(e,"0"));}
     /* no closing evaluation of the corrected state unless the step ends at a stop / output time */
     /* ... and not after a step whose bound collapsed while it ran: the bounds are c.cfl times the linear
      * stability limit of the tick (2/omega), so (step)/(bound measured at a tick) > 1/(2 cfl) means the step used
      * more than half of that limit; such a step is closed and checked at the corrected state, so that it can still
      * be repeated. A bound that merely drifts below the step (ratio near 1) is not an event: as in the midpoint
      * drivers, a step chosen from the bound of its start state is not repeated for that. */
     /* (a passive scalar continues in the same way: its rate of the closing tick opens the next step) */
     /* GFS_VAR_BLOCK_CONTINUE_CYL=1 (2026-12-04, speed; default off): continuous ticks also with the solid body. The
      * closing tick is a whole-mesh evaluation with the exterior samples of the end time, and its exterior power is
      * what the workspace reports to the next step, exactly as its rates are. */
     static int contc=-1;if(contc<0){const char*e=getenv("GFS_VAR_BLOCK_CONTINUE_CYL");contc=e&&!strcmp(e,"1");}
     const int lazy=ok&&cont&&(!cylinder||contc)&&!(vp>0)&&!(gfs_rk4_step_ceiling>0&&H>=gfs_rk4_step_ceiling*(1-1e-12))&&gfs_vp_step_worst<=1/(2*c.cfl)&&!(gfs_vp_dist_sim&&gfs_vp_dist_close);
     if(lazy){
      long double en=0;for(int i=0;i<n;i++)en+=out[i].U+.5L*out[i].m*(out[i].v[0]*out[i].v[0]+out[i].v[1]*out[i].v[1]);
      en=gfs_vp_dist_sum(en);
      #pragma omp parallel for schedule(static) if(n>4096)
      for(int i=0;i<n;i++)rend[i]=r1[i];
      audit[2]=audit[1];audit[2].energy=(double)en+audit[1].potential;
     }
     fs_carry=lazy;
     int stg=ok?0:1;                                                  /* v241: which stage rejected the step (print only) */
     if(ok&&cylinder){ok=gfs_vp_cylinder_boundary(s,w,out,gfs_rk4_context_time+H);if(!ok)stg=2;}
     if(ok&&!lazy){ok=gfs_vp_whole_evaluate(w,out,rend,audit+2);if(!ok)stg=3;}
     if(ok&&vp>0){
      extern double gfs_var_volume_projection(GfsVarPressureWorkspace*,GfsVarPressureState*,const double*,const unsigned char*,int);
      gfs_var_volume_projection(w,out,t0,prescribed,vp);
      ok=gfs_var_pressure_evaluate(w,out,rend,audit+2);
     }
     if(ok){h=H;success=1;
      if(gfs_vp_dist_sim){double dmx=HUGE_VAL;const GfsVpDistBlock*B=&gfs_vp_db;
       if(B->active&&B->n==n&&B->h>0){dmx=0;
        for(int i=0;i<n;i++)for(int d=0;d<2;d++){double q=out[i].x[d]-B->xb[i][d];q-=c.L[d]*round(q/c.L[d]);if(fabs(q)>dmx)dmx=fabs(q);}
        dmx/=B->h;}
       gfs_vp_dist_disp=dmx;gfs_vp_dist_lazy=lazy;gfs_vp_dist_close=0;}
      fs_s=realloc(fs_s,(size_t)n*sizeof(*fs_s));fs_r=realloc(fs_r,(size_t)n*sizeof(*fs_r));
      if(scalar){fs_dye=realloc(fs_dye,(size_t)n*sizeof(double));if(fs_dye)memcpy(fs_dye,dye_stage,(size_t)n*sizeof(double));}
      if(fs_s&&fs_r&&(!scalar||fs_dye)){memcpy(fs_s,out,(size_t)n*sizeof(*out));memcpy(fs_r,rend,(size_t)n*sizeof(*rend));fs_a=audit[2];fs_n=n;fs_w=w;fs_t=gfs_rk4_context_time+h;}
      {static long told=0;if((fs_used+fs_missed)>=told+1000){told=fs_used+fs_missed;fprintf(stderr,"[BLOCK_FSAL] start evaluations taken over %ld, repeated %ld\n",fs_used,fs_missed);}}
      break;}
     fprintf(stderr,"[VAR_PRESSURE_RETRY] t=%.17g block step attempt=%d failures=%d,%d stage=%d (1 ticks, 2 end boundary, 3 end evaluation) H=%.6g worst=%.3f\n",gfs_rk4_context_time,attempt,audit[1].failure,audit[2].failure,stg,H,gfs_vp_step_worst);
     if(scalar && !gfs_var_pressure_set_dye(w,dye_initial)){if(gfs_vp_dist_sim)MPI_Abort(MPI_COMM(s),99);break;}
     if(cylinder&&!gfs_vp_cylinder_boundary(s,w,b,gfs_rk4_context_time))break;
     if(!gfs_vp_whole_evaluate(w,b,r0,audit))break;
     if(cylinder)gfs_var_pressure_boundary_audit(w,boundary);
     if(has_gravity)gfs_var_gravity_force(w,grav0);
    }
   }else if(gfs_vp_mb_on()){fprintf(stderr,"[MPI_BLOCKS] only the local-tick runner (GFS_VAR_BLOCK_KDK) is supported\n");MPI_Abort(MPI_COMM(s),99);}else
   for(attempt=0;attempt<16;attempt++){
    if(!(h>0)||gfs_rk4_context_time+h==gfs_rk4_context_time)break;
    if(h!=face_h){
     if(scalar && !gfs_var_pressure_set_dye(w,dye_initial))MPI_Abort(MPI_COMM(s),99);
     face_h=h;gfs_var_face_horizon(w,.5*h);
     if(!gfs_var_pressure_evaluate(w,b,r0,audit)){
      fprintf(stderr,"[support trial rejected] dt=%.17g failure=%d\n",h,audit[0].failure);
      h*=.5;continue;
     }
     if(has_gravity)gfs_var_gravity_force(w,grav0);
     if(h>audit[0].dt*(1+1e-12)){h=audit[0].dt;continue;}
    }
    gfs_var_face_horizon(w,h);
    int dye_ok=1;
    if(scalar){
        if(!gfs_var_pressure_get_dye_rate(w,dc))MPI_Abort(MPI_COMM(s),99);
        for(int i=0;i<n;i++)dye_stage[i]=dye_initial[i]+.5*h*dc[i]/b[i].m;
        dye_ok=gfs_var_pressure_set_dye(w,dye_stage);
    }
    gfs_vp_stage_gravity=has_gravity?(const double(*)[2])grav0:NULL;
    int ok=dye_ok&&gfs_vp_stage(n,&c,b,b,r0,.5*h,1,extensive,r0,a);
    if(!ok)fprintf(stderr,"[VAR_STAGE_FAIL] half-step state update\n");
    if(ok&&gfs_vp_prescribe(n,prescribed,b,a,.5*h))for(int i=0;i<n;i++)if(prescribed[i]==1){a[i].W=b[i].W+.5*h*r0[i].Wdot*gfs_vp_ring_factor(b+i);a[i].fraction=a[i].W;}
    if(ok&&cylinder){
     ok=gfs_vp_cylinder_contact(n,a,contact,0);if(!ok)fprintf(stderr,"[VAR_STAGE_FAIL] cylinder contact (half step)\n");
     if(ok){ok=gfs_vp_cylinder_boundary(s,w,a,gfs_rk4_context_time+h);if(!ok)fprintf(stderr,"[VAR_STAGE_FAIL] cylinder boundary (half step)\n");}
    }
    int cfl_rejected=0;
    if(ok){
     if(scalar)gfs_var_dye_origin(w,dye_initial);
     gfs_var_stage_origin(w,b);
     int status=gfs_var_pressure_evaluate_trial(w,a,r1,audit+1,early?h:0);
     gfs_var_stage_origin(w,NULL);
     if(scalar)gfs_var_dye_origin(w,NULL);
     cfl_rejected=status==-1;
     ok=status==1;
     if(ok&&has_gravity)gfs_var_gravity_force(w,grav1);
     if(ok&&vmrate){extern int gfs_var_material_rate(const GfsVarPressureWorkspace*,double*);if(!gfs_var_material_rate(w,vmrate))memset(vmrate,0,(size_t)n*sizeof(double));}
     if(ok&&vstrain){extern int gfs_var_strain_rate(const GfsVarPressureWorkspace*,double*);if(!gfs_var_strain_rate(w,vstrain))memset(vstrain,0,(size_t)n*sizeof(double));}
    }
    if(ok&&cylinder)gfs_var_pressure_boundary_audit(w,boundary+1);
    if(ok&&h>audit[1].dt*(1+1e-12)){
     if(no_cfl_retry){
      ++stage_exceeded;
      if(h/audit[1].dt>worst_stage_ratio){worst_stage_ratio=h/audit[1].dt;fprintf(stderr,"[VAR_STAGE_BOUND] t=%.9g h/stage_bound=%.4g (count %ld)\n",gfs_rk4_context_time,worst_stage_ratio,stage_exceeded);}
     }else{ok=0;cfl_rejected=1;}
    }
    if(ok&&scalar){
        if(!gfs_var_pressure_get_dye_rate(w,dc))MPI_Abort(MPI_COMM(s),99);
        for(int i=0;i<n;i++)dye_stage[i]=dye_initial[i]+h*dc[i]/b[i].m;
        ok=gfs_var_pressure_set_dye(w,dye_stage);
    }
    gfs_vp_stage_gravity=has_gravity?(const double(*)[2])grav1:NULL;
    if(ok)ok=gfs_vp_stage(n,&c,b,a,r1,h,2,extensive,r0,out);
    if(ok&&gfs_vp_prescribe(n,prescribed,b,out,h))for(int i=0;i<n;i++)if(prescribed[i]==1){out[i].W=b[i].W+h*r1[i].Wdot*gfs_vp_ring_factor(a+i);out[i].fraction=out[i].W;}
    if(ok&&gfs_vp_slip())ok=gfs_var_slip_apply(w,out,h);
    if(ok&&cylinder){
     ok=gfs_vp_cylinder_contact(n,out,contact+1,extensive);if(!ok)fprintf(stderr,"[VAR_STAGE_FAIL] cylinder contact (full step)\n");
     if(ok){ok=gfs_vp_cylinder_boundary(s,w,out,gfs_rk4_context_time+h);if(!ok)fprintf(stderr,"[VAR_STAGE_FAIL] cylinder boundary (full step)\n");}
    }
    gfs_var_face_horizon(w,0);
    if(ok)ok=gfs_var_pressure_evaluate(w,out,rend,audit+2);
    /* GFS_VAR_VOLUME_MATERIAL=m (experiment 2026-11-27): position-level volume matching. Every cell carries a
     * material volume, advanced with the fluid flux through its faces at the half-step state
     * (gfs_var_material_rate); at the end of the step m local sweeps move the weights so that the geometric
     * volumes relax towards it (gfs_var_volume_projection: no work, U m v unchanged), and the state is evaluated
     * again. GFS_VAR_VOLUME_PROJECT=m is the earlier form with the initial volume as target (divergence-free
     * flows only). The material volume lives in memory, keyed by particle id (restart: reset to the geometric
     * volume). */
    {static int vproj=-1,vmatm=-1;static double*vm_val=NULL;static long long*vm_id=NULL;static int vm_n=0;
     if(vproj<0){const char*e=getenv("GFS_VAR_VOLUME_PROJECT");vproj=e?atoi(e):0;e=getenv("GFS_VAR_VOLUME_MATERIAL");vmatm=e?atoi(e):0;}
     if(ok&&(vproj>0||vmatm>0)){
      int same=vm_n==n;for(int i=0;i<n&&same;i++)same=vm_id[i]==(long long)PINDX(p+i);
      if(!same){   /* first call or particles exchanged: keep the values of surviving ids, new ones start geometric */
       double*nv=malloc((size_t)n*sizeof(double));long long*ni=malloc((size_t)n*sizeof(long long));if(!nv||!ni)MPI_Abort(MPI_COMM(s),99);
       for(int i=0;i<n;i++){ni[i]=(long long)PINDX(p+i);nv[i]=b[i].V;}
       if(vm_n>0){
        long long maxid=0;for(int k=0;k<vm_n;k++)if(vm_id[k]>maxid)maxid=vm_id[k];
        if(maxid<(1LL<<28)){int*at=malloc((size_t)(maxid+1)*sizeof(int));if(!at)MPI_Abort(MPI_COMM(s),99);
         for(long long q=0;q<=maxid;q++)at[q]=-1;for(int k=0;k<vm_n;k++)at[vm_id[k]]=k;
         for(int i=0;i<n;i++)if(ni[i]>=0&&ni[i]<=maxid&&at[ni[i]]>=0)nv[i]=vm_val[at[ni[i]]];free(at);}
       }
       free(vm_val);free(vm_id);vm_val=nv;vm_id=ni;vm_n=n;
      }
      for(int i=0;i<n;i++)vtarget[i]=vm_val[i]+(vmatm>0?h*vmrate[i]:0);
      /* GFS_VAR_WEIGHT_LEAK=gamma (experiment 2026-11-27): before the volume matching the weights decay towards
       * their initial mean at gamma x the local deviatoric strain rate (measured at the half-step state). A
       * smooth weight field displaces the cells from their generators without changing their volumes, so volume
       * matching cannot see it and it accumulates in sustained shear; the decay removes that memory on the time
       * in which shear exchanges the neighbours, and the sweeps that follow rebuild the part the volumes need. No
       * work: U, m, v untouched. */
      {static double leak=-1,w0=0;static int w0set=0;
       if(leak<0){const char*e=getenv("GFS_VAR_WEIGHT_LEAK");leak=e?atof(e):0;if(!(leak>=0))leak=0;}
       if(leak>0&&vstrain){
        if(!w0set){long double sm=0;int cnt=0;for(int i=0;i<n;i++)if(!(prescribed&&prescribed[i])){sm+=b[i].W;cnt++;}w0=cnt?(double)(sm/cnt):0;w0set=1;}
        for(int i=0;i<n;i++)if(!(prescribed&&prescribed[i])){const double f=exp(-leak*vstrain[i]*h);out[i].W=w0+(out[i].W-w0)*f;out[i].fraction=out[i].W;}
       }}
      extern double gfs_var_volume_projection(GfsVarPressureWorkspace*,GfsVarPressureState*,const double*,const unsigned char*,int);
      const double err=gfs_var_volume_projection(w,out,vtarget,prescribed,vmatm>0?vmatm:vproj);
      static long calls=0;if(calls++%200==0)fprintf(stderr,"[VAR_VOLUME_MATCH] t=%.6g rms relative volume error before the correction %.3e\n",gfs_rk4_context_time+h,err);
      ok=gfs_var_pressure_evaluate(w,out,rend,audit+2);
      if(ok&&vmatm>0)for(int i=0;i<n;i++)vm_val[i]=vtarget[i];   /* the attempt is accepted below */
     }}
    if(ok){success=1;break;}
    fprintf(stderr,"[VAR_PRESSURE_RETRY] t=%.17g dt=%.17g attempt=%d failures=%d,%d\n",gfs_rk4_context_time,h,attempt,audit[1].failure,audit[2].failure);
    /* A CFL rejection returns the bound on the provisional state.
     * Try that measured value once. A new trial recomputes its own bound.
     * All other failures keep the original halving recovery. */
    if(predict && cfl_rejected && !retried_stage_bound &&
       audit[1].dt>0 && audit[1].dt<h && isfinite(audit[1].dt)){
     h=nextafter(audit[1].dt,0.0);
     retried_stage_bound=1;
    }else h*=.5;
   }
   if(success){
    if(cylinder){
     /* midpoint update: the step changes the energy by h x (power at the half-step state), and only the
      * contact applied to the accepted state changes its kinetic energy (the 2026-11-20 SSPRK2 runner
      * used the two-stage averages here) */
     double work=gfs_vp_block_levels()>=0?block_work:h*boundary[1].external_power;
     double repair=gfs_vp_block_levels()>=0?0:contact[1];gfs_material_cylinder_accept(work,0,repair);
     fprintf(stderr,"[VAR_CYLINDER_BUDGET] t=%.17g work=%.17g contact_ke=%.17g energy_residual=%.17g power0=%.17g power1=%.17g wall_heat0=%.17g wall_faces=%d external_faces=%d\n",gfs_rk4_context_time+h,work,repair,audit[2].energy-audit[0].energy-work-repair,boundary[0].external_power,boundary[1].external_power,boundary[0].wall_heat,boundary[0].wall_faces,boundary[0].external_faces);
    }
    double rate=fmax(0.0,(audit[0].dt-audit[1].dt)/h);
    int contiguous=saved_time==gfs_rk4_context_time && previous_h>0;
    drop_rate_trend=contiguous?(rate-previous_cfl_drop_rate)/(.5*(h+previous_h)):0;
    previous_cfl_drop_rate=rate;previous_h=h;
    saved_time=gfs_rk4_context_time+h;
    gfs_var_pressure_performance(w,&perf1);
    double minU=HUGE_VAL,minV=HUGE_VAL,dm=0;long double px=0,py=0,px0=0,py0=0;
    for(int i=0;i<n;i++){
     minU=fmin(minU,out[i].U);minV=fmin(minV,out[i].V);dm=fmax(dm,fabs(out[i].m-p[i].mass));
     px+=out[i].m*out[i].v[0];py+=out[i].m*out[i].v[1];px0+=b[i].m*b[i].v[0];py0+=b[i].m*b[i].v[1];
    }
{
     int id[2]={-1,-1};
     if(sedov)
     for(int j=0;j<n;j++){
       if(PINDX(p+j)==12491)id[0]=j;
       if(PINDX(p+j)==1779)id[1]=j;
     }
     if(id[0]>=0 && id[1]>=0){
       const GfsVarPressureState *u=out+id[0],*v=out+id[1];
       double disp[2],dv[2],da[2];
       for(int j=0;j<2;j++){
         disp[j]=v->x[j]-u->x[j];disp[j]-=c.L[j]*nearbyint(disp[j]/c.L[j]);
         dv[j]=v->v[j]-u->v[j];
         da[j]=rend[id[1]].force[j]/v->m-rend[id[0]].force[j]/u->m;
       }
       double gap=hypot(disp[0],disp[1]);double vn=(dv[0]*disp[0]+dv[1]*disp[1])/gap;
       fprintf(stderr,"[tracked pair] t=%.17g gap=%.17g vn=%.17g an=%.17g vt=%.17g Wi=%.17g Wj=%.17g Vi=%.17g Vj=%.17g Pi=%.17g Pj=%.17g\n",
         gfs_rk4_context_time+h,gap,vn,(da[0]*disp[0]+da[1]*disp[1])/gap,(dv[1]*disp[0]-dv[0]*disp[1])/gap,u->W,v->W,u->V,v->V,u->P,v->P);
     }
    }
        {static long long tid[2]={-2,-2};if(tid[0]==-2){const char*e=getenv("GFS_VAR_TRACK_IDS");if(!e||sscanf(e,"%lld,%lld",tid,tid+1)!=2)tid[0]=tid[1]=-1;}
         if(tid[0]>=0){int at[2]={-1,-1};for(int j=0;j<n;j++){const long long q=(long long)PINDX(p+j);if(q==tid[0])at[0]=j;else if(q==tid[1])at[1]=j;}
          if(at[0]>=0&&at[1]>=0){const GfsVarPressureState*u=out+at[0],*v=out+at[1];double dx[2],dv[2],gap[2]={0,0};
           for(int d=0;d<2;d++){dx[d]=v->x[d]-u->x[d];dv[d]=v->v[d]-u->v[d];}
           const double dist=hypot(dx[0],dx[1]),vn=(dv[0]*dx[0]+dv[1]*dx[1])/dist;
           if(cylinder){int f;double nn[2];gap[0]=gfs_fixed_cylinder_gap(u->x[0],u->x[1],&f,nn);gap[1]=gfs_fixed_cylinder_gap(v->x[0],v->x[1],&f,nn);}
           fprintf(stderr,"[TRACK] t=%.12g ids %lld %lld d %.6e d/sqrtV %.6e approach %.6e wall gaps %.6e %.6e x1 %.9f %.9f v1 %.6e %.6e x2 %.9f %.9f v2 %.6e %.6e W %.6e %.6e U/m %.9g %.9g V %.6e %.6e\n",
            gfs_rk4_context_time+h,tid[0],tid[1],dist,dist/sqrt(.5*(u->V+v->V)),-vn,-gap[0],-gap[1],u->x[0],u->x[1],u->v[0],u->v[1],v->x[0],v->x[1],v->v[0],v->v[1],u->W,v->W,u->U/u->m,v->U/v->m,u->V,v->V);}}}
        fprintf(stderr,"[VAR_PRESSURE_ACCEPT] t=%.17g dt=%.17g E=%.17g dE=%.17g potential=%.17g dpx=%.17Lg dpy=%.17Lg dm=%.17g Umin=%.17g Vmin=%.17g cap=%.17g closure=%.17g power=%.17g newton=%d cg=%d active=%d retries=%d wall_s=%.6f total_s=%.6f geom=%lld geom_reuse=%lld nearest_reuse=%lld solves=%lld gpu=%lld gpu_fallback=%lld early_cfl=%lld predicted=%d geom_s=%.6f solve_s=%.6f cfl0=%.17g cfl1=%.17g\n",
      gfs_rk4_context_time+h,h,audit[2].energy,audit[2].energy-audit[0].energy,audit[2].potential,
      px-px0,py-py0,dm,minU,minV,audit[2].pair_ratio,audit[2].closure,audit[2].power_defect,
      audit[0].newton+audit[1].newton+audit[2].newton,audit[0].cg+audit[1].cg+audit[2].cg,audit[2].active,attempt,MPI_Wtime()-begin,MPI_Wtime()-total_begin,
      perf1.geometry_builds-perf0.geometry_builds,perf1.geometry_reuses-perf0.geometry_reuses,perf1.nearest_reuses-perf0.nearest_reuses,
      perf1.linear_solves-perf0.linear_solves,perf1.gpu_solves-perf0.gpu_solves,perf1.gpu_fallbacks-perf0.gpu_fallbacks,
      perf1.cfl_early-perf0.cfl_early,predicted,perf1.geometry_seconds-perf0.geometry_seconds,perf1.linear_seconds-perf0.linear_seconds,
      audit[0].dt,audit[1].dt);
   }
  }
  gfs_vp_stage_gravity=NULL;free(grav0);free(grav1);
  free(vmrate);free(vtarget);free(vstrain);
  if(!reuse){gfs_var_pressure_destroy(saved);saved=NULL;}
 }
 if(gfs_vp_mb_on()){if(root)gfs_vp_mb_end();else gfs_vp_mb_serve();}
 gfs_material_mpi_bcast(&success,sizeof(success));gfs_material_mpi_bcast(&h,sizeof(h));
 if(!success){
  if(root)gfs_rk4_failure_snapshot(s,p,n,"variational_pressure_stop",0,GAS_dtold(s));
  MPI_Abort(MPI_COMM(s),99);return 0;
 }
 if(scalar){
    gfs_material_mpi_bcast(dc,(size_t)n*sizeof(double));
    gfs_material_mpi_bcast(dye_stage,(size_t)n*sizeof(double));
    gfs_material_dye_dt=h;gfs_material_dye_zero_rates();
    if(gfs_vp_dist_sim){      /* distributed runner: the rates of every particle to every rank, so that the tables stay equal */
     int nr=NID(s),*cnt=malloc((size_t)nr*sizeof(int)),*off=malloc((size_t)nr*sizeof(int));long tot=0;
     MPI_Allgather(&n,1,MPI_INT,cnt,1,MPI_INT,MPI_COMM(s));for(int r=0;r<nr;r++){off[r]=(int)tot;tot+=cnt[r];}
     int64_t*ai=malloc((size_t)tot*sizeof(int64_t));double*ar=malloc((size_t)tot*sizeof(double));
     if(!cnt||!off||!ai||!ar)MPI_Abort(MPI_COMM(s),99);
     MPI_Allgatherv(ids,n,MPI_INT64_T,ai,cnt,off,MPI_INT64_T,MPI_COMM(s));MPI_Allgatherv(dc,n,MPI_DOUBLE,ar,cnt,off,MPI_DOUBLE,MPI_COMM(s));
     int bad=0;for(long k=0;k<tot;k++)if(!gfs_material_dye_set_rate(ai[k],ar[k]))bad=1;
     free(cnt);free(off);free(ai);free(ar);if(bad)MPI_Abort(MPI_COMM(s),99);
    }else
    {int bad=0;
     #pragma omp parallel for schedule(static) reduction(|:bad) if(n>4096)
     for(int i=0;i<n;i++)if(!gfs_material_dye_set_rate(ids[i],dc[i]))bad=1;
     if(bad)MPI_Abort(MPI_COMM(s),99);}
    /* One increment from accepted dye with the accepted midpoint slope. */
    if(!gfs_material_dye_stage(1,h))MPI_Abort(MPI_COMM(s),99);
    {int bad=0;
     #pragma omp parallel for schedule(static) reduction(|:bad) if(n>4096)
     for(int i=0;i<n;i++){
        double cnew;
        if(!gfs_material_dye_get(ids[i],p[i].mass,p[i].y,gfs_rk4_context_time,&cnew) ||
           fabs(cnew-dye_stage[i])>4*DBL_EPSILON)bad=1;
     }
     if(bad)MPI_Abort(MPI_COMM(s),99);}
    gfs_material_dye_accept(gfs_rk4_context_time+h,root&&MYID(s)==0);
    free(ids);free(data);
 }
 gfs_material_mpi_bcast(out,(size_t)n*sizeof(*out));gfs_material_mpi_bcast(rend,(size_t)n*sizeof(*rend));
 {int mbad=0;(void)gfs_vp_slip();
 #pragma omp parallel for schedule(static) reduction(|:mbad) if(n>4096)
 for(int i=0;i<n;i++){
  if(gfs_vp_slip())p[i].mass=out[i].m;
  if(out[i].m!=p[i].mass){mbad=1;continue;}
  p[i].x=out[i].x[0];p[i].y=out[i].x[1];p[i].vx=out[i].v[0];p[i].vy=out[i].v[1];
  p[i].ax=rend[i].force[0]/p[i].mass;p[i].ay=rend[i].force[1]/p[i].mass;
  p[i].weight.W=out[i].W;p[i].weight.pi=0;
  p[i].weight_thermal.U=out[i].U;p[i].weight_thermal.V=out[i].V;
  p[i].weight_thermal.Udot=-out[i].P*rend[i].Vdot+out[i].U/out[i].K*rend[i].Kdot;
  p[i].weight_rk4.k4W=rend[i].Wdot;
  p[i].volume=(float)out[i].V;p[i].ie=(float)out[i].U;p[i].den=(float)(out[i].m/out[i].V);
  p[i].pressure=(float)out[i].P;p[i].csound=(float)sqrt(c.gamma*out[i].P*out[i].V/out[i].m);
  p[i].avgNeighboringPressure=p[i].pressure;p[i].stress.K=out[i].K;p[i].stress.dK=rend[i].Kdot;
 }
 if(mbad)MPI_Abort(MPI_COMM(s),99);}
 /* Existing device geometry is stale after this CPU variational step. */
 gpu_get_context()->tess_faces_on_device=0;
 gfs_var_bound_mask(NULL);gfs_vp_stage_skip=NULL;free(prescribed);
 return h;      /* v260: the state arrays are kept (static) */
}
/* The runner reads the box from Xmin/Xmax/Ymin/Ymax_HydroExam. With the replicated view these are the box of the run;
 * on a rank of the distributed runner they are the domain of that rank: the box of the run is put there for the step. */
static double gfs_variational_pressure_native(SimParameters*s){
 if(!(gfs_vp_dist_mode()&&NID(s)>1))return gfs_variational_pressure_native_body(s);
 const double x0=Xmin_HydroExam(s),x1=Xmax_HydroExam(s),y0=Ymin_HydroExam(s),y1=Ymax_HydroExam(s);
 Xmin_HydroExam(s)=SIMBOX(s).x.min;Xmax_HydroExam(s)=SIMBOX(s).x.max;Ymin_HydroExam(s)=SIMBOX(s).y.min;Ymax_HydroExam(s)=SIMBOX(s).y.max;
 const double h=gfs_variational_pressure_native_body(s);
 Xmin_HydroExam(s)=x0;Xmax_HydroExam(s)=x1;Ymin_HydroExam(s)=y0;Ymax_HydroExam(s)=y1;
 return h;
}
