#ifndef VP_KIN_FIT_WEIGHT_DEFINED
#define VP_KIN_FIT_WEIGHT_DEFINED
/* face weight of the least-squares velocity gradient of the kinematic trace: GFS_VAR_KIN_FIT_EXP=p -> A/d^p (default 1 = A/d, adopted 2026-11-28; 2 = the earlier A/d^2;
 * see src2d/lib2d/src/face_response.inc, 2026-11-28: A/d^2 gives a close pair a 1/d leverage) */
static double vp_kin_fit_weight(double area,double distance){static int p=-1;if(p<0){const char*e=getenv("GFS_VAR_KIN_FIT_EXP");p=e?atoi(e):1;}
 return p==2?area/(distance*distance):p==1?area/distance:area;}
#endif
/* Dynamic single-mesh cylinder operator. Work of the reconstructed one-sided
 * pressure is paired with its transpose on q and on W; the pressure profile
 * is frozen only while taking this virtual-velocity transpose. */
typedef struct {
 double gradp[2], inv[3], gradv[2][2], cov_work, impedance_diag;
 long double drive; /* signed one-sided pressure powers cancel across shared faces */
 double cap_motion,raw_motion,mobility,cap_dual,motion_dual[2][2],tie_limit;
 int selected;
} FaceShapeCell;

static int face_inverse(const double m[3], double inv[3]){
 if(!(m[0]>0))return 0;
 inv[0]=1/m[0];inv[1]=inv[2]=0;return 1;
}
static void face_outer(double m[3],double x,double y,double a){
 m[0]+=a*x*x;m[1]+=a*x*y;m[2]+=a*y*y;
}
static void face_apply(const double inv[3],double x,double y,double out[2]){
 out[0]=inv[0]*x+inv[1]*y;out[1]=inv[1]*x+inv[2]*y;
}
static double face_dp(const GfsFvGeometry *g,const GfsFvNativeFace *f,const FaceShapeCell *c){
 return c->gradp[0]*(f->centroid[0]-g->centroid[0])+c->gradp[1]*(f->centroid[1]-g->centroid[1]);
}
static double mean_face_offset(const GfsVarPressureWorkspace *w,int i,const GfsFvNativeFace *f,int a){
 return f->centroid[a]-w->mesh.geometry[i].centroid[a];
}
static double mean_neighbor_offset(const GfsVarPressureWorkspace *w,const GfsFvNativeFace *f,int a){
 return f->centroid[a]-f->r[a]-
        (f->j<w->c.n ? vp_sign(f->mirror,a)*w->mesh.geometry[f->j].centroid[a] : 0.);
}
static int face_shapes(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,FaceShapeCell *cell){
 int rank_loss=0,n=w->c.n;
#pragma omp parallel for schedule(static) reduction(+:rank_loss) if(n>1024)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=cell+i;
  double mp[3]={0},rp[2]={0};
  double low=s[i].P,high=s[i].P;
  double velocity_mass=0,velocity_load=0;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;int j=f->j;if(j<0 || interval_open(w,f))continue;
   const GfsVarPressureState*sj=vp_cyl_state(w,s,j);
   if(j<n){
    const double dx=f->r[0],weight=vp_kin_fit_weight(f->area,f->distance);
    velocity_mass+=weight*dx*dx;
    velocity_load+=weight*dx*(vp_sign(f->mirror,0)*sj->v[0]-s[i].v[0]);
   }
   double x=mean_face_offset(w,i,f,0)-mean_neighbor_offset(w,f,0);
   double y=mean_face_offset(w,i,f,1)-mean_neighbor_offset(w,f,1);
   double dc2=x*x+y*y;
   if(dc2>0){
    double wt=f->area/dc2;face_outer(mp,x,y,wt);
    rp[0]+=wt*x*(sj->P-s[i].P);rp[1]+=wt*y*(sj->P-s[i].P);
   }
   low=fmin(low,sj->P);high=fmax(high,sj->P);
  }
  if(!face_inverse(mp,c->inv))rank_loss++;
  face_apply(c->inv,rp[0],rp[1],c->gradp);
  if(velocity_mass>0){
   c->inv[0]=1/velocity_mass;
   c->gradv[0][0]=velocity_load/velocity_mass;
  }else{c->inv[0]=0;rank_loss++;}
  double limiter=1;
  for(int k=0;k<g->faces;k++){
   double dp=face_dp(g,g->face+k,c);
   if(dp>0)limiter=fmin(limiter,(high-s[i].P)/dp);
   if(dp<0)limiter=fmin(limiter,(low-s[i].P)/dp);
  }
  c->gradp[0]*=limiter;c->gradp[1]*=limiter;
 }
 return rank_loss;
}
/* Pair viscosity pressure of the edge (i,i+1) of the current evaluation, kept for the weight
 * equation (GFS_VAR_WEIGHT_SHOCK_IMPEDANCE, same law as 2D/3D): p* = pbar + q sets the wave impedances. */
static double *vp_edgeq=NULL,*vp_edgedelta=NULL;static int vp_edgeq_n=0;
static int vp_shock_impedance(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WEIGHT_SHOCK_IMPEDANCE");v=e?atoi(e):0;}return v;}
static double vp_wave_impedance(double gamma,double pstar,double p){
 if(!(p>0)||!(pstar>0))return 1;
 const double x=pstar/p,e=(gamma-1)/(2*gamma);
 if(x>=1)return sqrt(1+(gamma+1)/(2*gamma)*(x-1));
 const double d=1-pow(x,e);
 return d>1e-12?e*(1-x)/d:1;
}
#include "motion.inc"
#include "shared_motion.inc"
#include "fraction.inc"
/* Step bound of every cell (block steps with local ticks, GFS_VAR_BLOCK_REGION; same bookkeeping as
 * src2d/lib2d/src/face_response.inc): every bound that enters a->dt is also kept for its cell. The array exists only
 * when the switch is set, so the default path is unchanged. */
static double *vp_cell_dt=NULL;static int vp_cell_dt_n=0;
static int vp_cell_dt_on(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_BLOCK_REGION");v=e&&atoi(e)>0;}return v;}
#define VP_DT(X) do{const double vp_dt_x=(X);a->dt=fmin(a->dt,vp_dt_x);if(vp_cell_dt)vp_cell_dt[i]=fmin(vp_cell_dt[i],vp_dt_x);}while(0)
/* signal bound of every cell = the acoustic part of its bound, cfl x (cell size)/(signal speed) (as 2D vp_cell_sig:
 * the reach of the local ticks, cells crossed by a signal in a macro step = cfl x step / this) */
static double *vp_cell_sig=NULL;
#define VP_SIG(X) do{if(vp_cell_sig){const double vp_sig_x=(X);if(vp_sig_x<vp_cell_sig[i])vp_cell_sig[i]=vp_sig_x;}}while(0)
int gfs_var_cell_signal(const GfsVarPressureWorkspace*w,double*out){
 if(!w||!out||!vp_cell_sig||vp_cell_dt_n<w->c.n)return 0;
 memcpy(out,vp_cell_sig,(size_t)w->c.n*sizeof(double));return 1;
}
/* step bound of every cell at the last evaluation */
int gfs_var_cell_bounds(const GfsVarPressureWorkspace*w,double*out){
 if(!w||!out||!vp_cell_dt||vp_cell_dt_n<w->c.n)return 0;
 memcpy(out,vp_cell_dt,(size_t)w->c.n*sizeof(double));return 1;
}
/* levels of block time steps (step = H/2^level): a cell is at most one level coarser than a face neighbour */
int gfs_var_level_limit(const GfsVarPressureWorkspace*w,int*level){
 if(!w||!level||!w->mesh.geometry)return 0;
 const int n=w->c.n;
 for(int pass=0,changed=1;changed&&pass<64;pass++){changed=0;
  for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j<0||j>=n)continue;if(level[i]<level[j]-1){level[i]=level[j]-1;changed=1;}}}}
 return 1;
}
/* faces of cell i of the last geometry: neighbour index (<0 wall or open end, >=n exterior slot) and separation vector */
int gfs_var_neighbors(const GfsVarPressureWorkspace*w,int i,int cap,int*j,double(*r)[2]){
 if(!w||!w->mesh.geometry||i<0||i>=w->c.n)return -1;
 const GfsFvGeometry*g=w->mesh.geometry+i;
 for(int k=0;k<g->faces&&k<cap;k++){j[k]=g->face[k].mirror&&g->face[k].j==i?-1:g->face[k].j;r[k][0]=g->face[k].r[0];r[k][1]=g->face[k].r[1];}
 return g->faces;
}
static int face_response_rhs(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*a,double trial_dt){
 const int n=w->c.n;const double gamma=w->c.gamma;
 if(w->box_active||!vp_cyl_fit_velocity(w,s)){a->failure=21;return 0;}
 FaceShapeCell*c=calloc(n,sizeof(*c));if(!c){a->failure=44;return 0;}
 const int rank_loss=face_shapes(w,s,c);
 if(vp_shock_impedance()||vp_weight_pair_impedance()){
  if(vp_edgeq_n<n){free(vp_edgeq);free(vp_edgedelta);vp_edgeq=malloc((size_t)n*sizeof(double));vp_edgedelta=malloc((size_t)n*sizeof(double));vp_edgeq_n=vp_edgeq&&vp_edgedelta?n:0;}
  if(!vp_edgeq||!vp_edgedelta){free(c);a->failure=44;return 0;}
  memset(vp_edgeq,0,(size_t)n*sizeof(double));memset(vp_edgedelta,0,(size_t)n*sizeof(double));
 }
 memset(r,0,n*sizeof(*r));memset(&w->boundary,0,sizeof(w->boundary));
 memset(w->bv,0,n*sizeof(double));memset(w->pw,0,n*sizeof(double));
 if(vp_cell_dt_on()){if(vp_cell_dt_n<n){free(vp_cell_dt);free(vp_cell_sig);vp_cell_dt=malloc((size_t)n*sizeof(double));vp_cell_sig=malloc((size_t)n*sizeof(double));vp_cell_dt_n=vp_cell_dt&&vp_cell_sig?n:0;}
  if(!vp_cell_dt||!vp_cell_sig){free(c);a->failure=44;return 0;}
  for(int i=0;i<n;i++)vp_cell_dt[i]=vp_cell_sig[i]=HUGE_VAL;}
 long double external=0,external_av=0,open_power=0,open_scale=0;
 long double potential=face_gravity(w,s);
 for(int i=0;i<n;i++){
  c[i].drive-=w->pw[i];
  for(int d=0;d<2;d++)r[i].force[d]-=w->px[i][d];
 }
 /* GFS_VAR_FACE_BOUND_HESSIAN=1: 1D form of the 2D/3D derived bound. Gershgorin row of
  * M^-1/2 H M^-1/2, H the adiabatic Hessian of sum_k U_k(V_k) at fixed weights.
  * 1D derivatives (face b=(x_i+x_j)/2+(W_i-W_j)/(2d), z=b-x_i): dV_i/dx_i=sum_faces A z/d,
  * dV_i/dx_j=A(r-z)/d; an open face b=1.5x_i-.5x_inner adds 1.5 n and -.5 n; a slip wall adds 0.
  * The geometric term -sum P d2V is (P_i-P_j)(W_i-W_j)/d^3 per face (zero at W_i=W_j). */
 static int hess=-1;if(hess<0){const char*e=getenv("GFS_VAR_FACE_BOUND_HESSIAN");hess=e&&!strcmp(e,"1");}
 static int imp=-1;if(imp<0){const char*e=getenv("GFS_VAR_AV_BOUND_IMPEDANCE");imp=e&&!strcmp(e,"1");}
 /* GFS_VAR_AV_SQUEEZE=2: per (cell, face) excess pressure, heat share, closing speed (at most 4 faces per cell
  * in the 1D chain); per cell row bound of the excess */
 static double *sq_x=NULL,*sq_s=NULL,*sq_c=NULL,*sq_l=NULL;static int sq_n=0;
 if(vp_av_squeeze()==2){
  if(sq_n<n){free(sq_x);free(sq_s);free(sq_c);free(sq_l);sq_x=malloc((size_t)4*n*sizeof(double));sq_s=malloc((size_t)4*n*sizeof(double));
   sq_c=malloc((size_t)4*n*sizeof(double));sq_l=malloc((size_t)n*sizeof(double));sq_n=sq_x&&sq_s&&sq_c&&sq_l?n:0;}
  if(!sq_n){free(c);a->failure=44;return 0;}
  memset(sq_x,0,(size_t)4*n*sizeof(double));memset(sq_l,0,(size_t)n*sizeof(double));
 }
 enum{HS_MAX=6};
 double *hs_S=NULL,*hs_self=NULL,*hs_d=NULL;int *hs_l=NULL,*hs_n=NULL;
 double *hs_jump=hess&&vp_bound_coupled()?calloc(n,sizeof(double)):NULL;
 if(hess){
  hs_S=malloc(n*sizeof(double));hs_self=malloc(n*sizeof(double));hs_d=malloc(n*HS_MAX*sizeof(double));
  hs_l=malloc(n*HS_MAX*sizeof(int));hs_n=malloc(n*sizeof(int));
  if(!hs_S||!hs_self||!hs_d||!hs_l||!hs_n){free(hs_S);free(hs_self);free(hs_d);free(hs_l);free(hs_n);free(c);a->failure=44;return 0;}
  int bad=0;
  for(int k=0;k<n;k++){
   const GfsFvGeometry*g=w->mesh.geometry+k;double self=0;int cnt=0,*l=hs_l+k*HS_MAX;double *dv=hs_d+k*HS_MAX;
   #define HS_ADD(J,VAL) do{int _q=0;while(_q<cnt&&l[_q]!=(J))_q++;if(_q==cnt){if(cnt==HS_MAX){bad=1;break;}l[cnt]=(J);dv[cnt++]=0;}dv[_q]+=(VAL);}while(0)
   for(int q=0;q<g->faces;q++){
    const GfsFvNativeFace*f=g->face+q;const double A=f->area,d=f->distance;
    if(interval_open(w,f)){
     const int upper=f->normal[0]>0,inner=k+(upper?-1:1);
     self+=1.5*A*f->normal[0];HS_ADD(inner,-.5*A*f->normal[0]);continue;
    }
    if(f->j<0)continue;
    self+=A*f->centroid[0]/d;
    if(f->j<n)HS_ADD(f->j,vp_sign(f->mirror,0)*A*(f->r[0]-f->centroid[0])/d);
   }
   #undef HS_ADD
   double S=fabs(self)/sqrt(s[k].m);
   for(int q=0;q<cnt;q++)S+=fabs(dv[q])/sqrt(s[l[q]].m);
   hs_self[k]=fabs(self);hs_S[k]=S;hs_n[k]=cnt;
  }
  if(bad){free(hs_S);free(hs_self);free(hs_d);free(hs_l);free(hs_n);free(c);a->failure=44;return 0;}
 }
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;const double rho=s[i].m/s[i].V,cs=sqrt(gamma*s[i].P/rho);
  double av_bound=0,hs_om2=0;
  if(hess){
   if(!vp_bound_coupled())hs_om2=gamma*s[i].P/s[i].V*hs_self[i]*hs_S[i]/sqrt(s[i].m);
   for(int q=0;q<hs_n[i];q++){
    const int k=hs_l[i*HS_MAX+q];double dki=0;
    for(int p=0;p<hs_n[k];p++)if(hs_l[k*HS_MAX+p]==i)dki=hs_d[k*HS_MAX+p];
    if(!vp_bound_coupled())hs_om2+=gamma*s[k].P/s[k].V*fabs(dki)*hs_S[k]/sqrt(s[i].m);
   }
  }
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j;
   const double A=f->area,d=f->distance,dp=face_dp(g,f,c+i),pface=s[i].P+dp;
   const GfsVarPressureState*sj=j<0?s+i:vp_cyl_state(w,s,j);
   double g0=0,uint_n=0,mu=0,csj=sqrt(gamma*sj->P*sj->V/sj->m);
   if(interval_open(w,f)){
    /* The open face position is b=1.5*x_i-.5*x_inner. Its exact
     * derivative supplies both fluid pressure work and reservoir traction. */
    int upper=f->normal[0]>0, inner=i+(upper?-1:1);
    double normal=f->normal[0], pe=w->reservoir_pressure[upper];
    double vb=1.5*s[i].v[0]-.5*s[inner].v[0];
    double trace=s[i].v[0];
    double traction=A*normal*(pface-pe);
    r[i].force[0]+=1.5*traction-A*dp*normal;
    r[inner].force[0]-=.5*traction;
    w->bv[i]+=A*normal*vb;
    c[i].cov_work+=A*dp*normal*(vb-trace);
    const long double flux=-(long double)A*normal*pe*vb;
    external+=flux;open_power+=flux;open_scale+=fabsl(flux);
    continue;
   }
   if(j>=0){
    const double coeff=.5*A/d;
    if(j<n && !f->mirror){
     if(i<j){
      double raw=face_dp(g,f,c+i),other=0;
      for(int t=0;t<2;t++)other+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
      const double jump=(s[i].P-s[j].P)+(raw-other);
      const double load=coeff*jump;
      c[i].drive+=load;c[j].drive-=load;
     }
    }else{
    c[i].drive+=coeff*pface;
    if(j<n)c[j].drive-=coeff*pface;
    else{c[i].drive-=coeff*sj->P;w->pw[i]+=coeff*sj->P;w->boundary.external_faces++;}
    }
    c[i].impedance_diag+=2*coeff/d*.5*(rho*cs+sj->m/sj->V*csj);
   }else{w->boundary.wall_faces++;}
   for(int t=0;t<2;t++){
    const double v=s[i].v[t],nt=f->normal[t],z=f->centroid[t];
    uint_n+=nt*v;
    r[i].force[t]-=A*dp*nt;
    if(j>=0){
     const double owned=A*pface*z/d, other=A*pface*(f->r[t]-z)/d;
     r[i].force[t]+=owned;
     if(j<n)r[j].force[t]+=vp_sign(f->mirror,t)*other;
     else{
      double applied=A*sj->P*z/d;
      r[i].force[t]-=applied;external-=other*sj->v[t]+applied*v;
     }
     g0+=(z*v+(f->r[t]-z)*vp_sign(f->mirror,t)*sj->v[t])/d;
     mu+=(vp_sign(f->mirror,t)*sj->v[t]-v)*nt;
    }else mu-=2*v*nt;
   }
   w->bv[i]+=A*g0;c[i].cov_work+=A*dp*(g0-uint_n);
   const double comp=fmax(0.,-mu);
   vp_last_delta=0;
   const double av=vp_cyl_pair_viscosity(w,s,i,f,f->centroid,A,cs,csj);
   if(vp_edgeq&&j==i+1&&!f->mirror){vp_edgeq[i]=av;vp_edgedelta[i]=av>0?vp_last_delta:0;}
   const double heat=vp_share*av*A*comp;
   const double scale=vp_av_squeeze()==1?vp_squeeze_last:imp?fmin(1.,.5*(s[i].V+sj->V)/d):.5*(s[i].V+sj->V)/d;
   if(sq_x&&k<4){   /* excess of the squeeze factor: recorded, applied after the loop (locally implicit) */
    const double F=vp_squeeze_last,cbar=.5*(cs+csj);
    sq_x[4*i+k]=vp_squeeze_excess;sq_s[4*i+k]=vp_squeeze_xshare;sq_c[4*i+k]=comp;
    if(vp_squeeze_excess>0)sq_l[i]+=.5*(rho+sj->m/sj->V)*A*(F*(cbar+4*F*comp)-(cbar+4*comp))*(1/s[i].m+1/sqrt(s[i].m*sj->m));
   }
   const double deriv=.5*(rho+sj->m/sj->V)*A*fmax(.5*(cs+csj)+4*comp,scale*(.5*(cs+csj)+4*scale*comp));
   av_bound+=deriv*(1/s[i].m+1/sqrt(s[i].m*sj->m));
   for(int t=0;t<2;t++){
    double force=-av*A*f->normal[t];r[i].force[t]+=force;
    if(j<0)w->boundary.wall_av_force[t]+=force;
    if(j>=n)external_av+=force*s[i].v[t];
   }
   r[i].heat+=heat;
   if(j<0)w->boundary.wall_heat+=heat;
   if(j>=n)external_av+=heat;
   if(vp_av_symmetric()&&mu>0){
    const double qo=vp_cyl_pair_viscosity_open(w,s,i,f,f->centroid,A,cs,csj);
    for(int t=0;t<2;t++){
     double force=qo*A*f->normal[t];r[i].force[t]+=force;
     if(j<0)w->boundary.wall_av_force[t]+=force;
     if(j>=n)external_av+=force*s[i].v[t];
    }
    const double ho=vp_share*qo*A*mu;r[i].heat+=ho;
    if(j<0)w->boundary.wall_heat+=ho;
    if(j>=n)external_av+=ho;
   }
   if(j>=0)a->pair_ratio=fmax(a->pair_ratio,fabs(s[i].W-sj->W)/(d*d));
   if(!hess)VP_DT(w->c.cfl*d/(cs+csj+4*comp+fabs(mu)));
   else{
    double dv2=0,dpj=0;
    if(j>=0){
     for(int t=0;t<2;t++){double q=vp_sign(f->mirror,t)*sj->v[t]-s[i].v[t];dv2+=q*q;}
     if(j<n&&!f->mirror)for(int t=0;t<2;t++)dpj+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
     hs_om2+=fabs(s[i].P+dp-sj->P-dpj)*A*fabs(s[i].W-sj->W)/(d*d*d)*(1/s[i].m+1/sqrt(s[i].m*sj->m));
    }else{static int wa=-1;if(wa<0){const char*e=getenv("GFS_VAR_WALL_APPROACH");wa=!(e&&!strcmp(e,"0"));}
     dv2=wa?4*mu*mu:0;}      /* GFS_VAR_WALL_APPROACH=0: no kinematic bound against a reflecting wall (the generator bounces) */
    const double hb=.5*(s[i].V+sj->V);
    VP_DT(w->c.cfl*hb/(cs+csj+4*comp));VP_SIG(w->c.cfl*hb/(cs+csj+4*comp));
    if(dv2>0)VP_DT(w->c.cfl*d/sqrt(dv2));
   }
  }
  if(hess&&vp_bound_coupled()){if(hs_jump)hs_jump[i]=hs_om2;}
  else if(hess&&hs_om2>0)VP_DT(2*w->c.cfl/sqrt(hs_om2));
  if(av_bound>0)VP_DT(1/av_bound);
 }
 free(hs_S);free(hs_self);free(hs_d);free(hs_l);free(hs_n);
 if(sq_x){   /* locally implicit repulsion (same law as 2D face_response.inc) */
  static double cap=-1;if(cap<0){const char*e=getenv("GFS_MATERIAL_DT");cap=e?atof(e):0;if(!(cap>0))cap=0;}
  const double h=w->face_horizon>0?w->face_horizon:cap;
  for(int i=0;i<n;i++){
   const GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces&&k<4;k++){
    if(!(sq_x[4*i+k]>0))continue;
    const GfsFvNativeFace*f=g->face+k;const int j=f->j;
    const double lam=j>=0&&j<n?fmax(sq_l[i],sq_l[j]):sq_l[i],q=sq_x[4*i+k]/(1+h*lam);
    for(int t=0;t<2;t++){
     const double force=-q*f->area*f->normal[t];r[i].force[t]+=force;
     if(j<0)w->boundary.wall_av_force[t]+=force;
     if(j>=n)external_av+=force*s[i].v[t];
    }
    const double heat=sq_s[4*i+k]*q*f->area*sq_c[4*i+k];
    r[i].heat+=heat;
    if(j<0)w->boundary.wall_heat+=heat;
    if(j>=n)external_av+=heat;
   }
  }
 }
 double before_wall=w->c.n?r[0].force[0]:0;
 double weight_heat=0,min_fraction=1,max_fraction=0;
 if(!material_fraction_response(w,s,c,r,&weight_heat)){free(hs_jump);free(c);a->failure=47;return 0;}
 if(hs_jump){
  double worst=0;for(int i=0;i<n;i++){const double om2=vp_coupled_om2[i]+hs_jump[i];if(om2>worst)worst=om2;}
  if(worst>0)a->dt=fmin(a->dt,2*w->c.cfl/sqrt(worst));
  if(vp_cell_dt)for(int i=0;i<n;i++){const double om2=vp_coupled_om2[i]+hs_jump[i];if(om2>0)vp_cell_dt[i]=fmin(vp_cell_dt[i],2*w->c.cfl/sqrt(om2));}
  free(hs_jump);hs_jump=NULL;
 }
 a->active=w->used_cells;
 for(int i=0;i<n;i++){
  min_fraction=fmin(min_fraction,s[i].fraction);max_fraction=fmax(max_fraction,s[i].fraction);
 }
 /* GFS_VAR_PAIR_SPRING=f (2026-12-07/08, default 0 = off; same rule as 2D fraction.inc): two generators that share a face
  * and are closer than r0 = f V_ij^(1/D) (D = 1: the mean length of the two cells) repel each other with F = k (r0 - d),
  * k = gamma P_ij V_ij / r0^2; a reflecting wall is the pair with the own mirror image (the 1D wall face is a mirror
  * face). The work is exchanged with the heat of the two cells, half each; step limit 2 cfl / omega. */
 static double ps_f=-1;if(ps_f<0){const char*e=getenv("GFS_VAR_PAIR_SPRING");ps_f=e?atof(e):0;if(!(ps_f>0)||!isfinite(ps_f))ps_f=0;}
 {static int dbg=-1;if(dbg<0)dbg=getenv("GFS_VAR_PAIR_SPRING_DEBUG")!=NULL;
  if(dbg&&ps_f>0){static long c0=0;if(c0++%200==0){const int i=n-1;const GfsFvGeometry*g=w->mesh.geometry+i;fprintf(stderr,"[pair spring 1d] last cell %d x %.6f V %.6f faces %d:",i,s[i].x[0],s[i].V,g->faces);
    for(int k=0;k<g->faces;k++)fprintf(stderr," (j %d mirror %d r %.6f)",g->face[k].j,g->face[k].mirror,g->face[k].r[0]);fprintf(stderr,"\n");}}}
 if(ps_f>0)for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;double om2=0;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j;if(j>=n||(j<0&&!f->mirror))continue;      /* j < 0 with the mirror flag: reflecting wall, r = offset to the image */
   const double d=fabs(f->r[0]);if(!(d>0))continue;
   const GfsVarPressureState*sj=j<0?s+i:s+j;
   const double Vb=.5*(s[i].V+sj->V),Pb=.5*(s[i].P+sj->P),r0=ps_f*Vb;if(d<1.5*r0)om2+=2*w->c.gamma*Pb*Vb/(r0*r0)/s[i].m;if(!(d<r0))continue;      /* step limit already within 1.5 r0 (as 2D v254) */
   const double vj=j<0?-s[i].v[0]:vp_sign(f->mirror,0)*sj->v[0];
   const double kk=w->c.gamma*Pb*Vb/(r0*r0),n0=f->r[0]/d,mag=kk*(r0-d),dd=n0*(vj-s[i].v[0]);
   r[i].force[0]-=mag*n0;r[i].heat-=.5*mag*dd;
  }
  if(om2>0){const double lim=2*w->c.cfl/sqrt(om2);a->dt=fmin(a->dt,lim);if(vp_cell_dt)vp_cell_dt[i]=fmin(vp_cell_dt[i],lim);}
 }
 if(w->re_diff>0){
  for(int i=0;i<n;i++)r[i].entropy_factor=1;
  if(!vp_physical_viscosity(w,s,r,a)){free(c);a->failure=13;return 0;}
  if(!vp_re_scalar(w,s,r,a,NULL,NULL)){free(c);a->failure=14;return 0;}
 }
 vp_J(w,w->kd,w->vd);
 long double power=0,scale=0,energy=0;
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;if(f->j<0)continue;
   double wj=f->j<n?r[f->j].Wdot:0;
   c[i].cov_work+=.5*f->area/f->distance*face_dp(g,f,c+i)*(r[i].Wdot-wj);
  }
  double heat=r[i].heat;
  if((!w->re_diff && !(ps_f>0) && heat<0)||!isfinite(heat)){free(c);a->failure=46;return 0;}
  r[i].Kdot=(heat-c[i].cov_work)*s[i].K/s[i].U;r[i].entropy_factor=1;
  r[i].Vdot=w->bv[i]+w->vd[i];a->heat_sum+=heat;
  double udot=-s[i].P*r[i].Vdot+heat-c[i].cov_work;
  if(w->cylinder)external-=w->pw[i]*r[i].Wdot;
  else{
   double phi_rate=w->pw[i]*r[i].Wdot;
   for(int d=0;d<2;d++)phi_rate+=w->px[i][d]*s[i].v[d];
   power+=phi_rate;scale+=fabs(phi_rate);
  }
 power+=udot;scale+=fabs(udot);energy+=s[i].U;
  for(int d=0;d<2;d++){
   double mechanical=r[i].force[d]*s[i].v[d];power+=mechanical;scale+=fabs(mechanical);
   energy+=.5L*s[i].m*s[i].v[d]*s[i].v[d];
  }
  double h=s[i].V;
  VP_DT(w->c.cfl*h/(sqrt(gamma*s[i].P*s[i].V/s[i].m)+h*fabs(r[i].Vdot)/s[i].V));
  VP_SIG(w->c.cfl*h/(sqrt(gamma*s[i].P*s[i].V/s[i].m)+h*fabs(r[i].Vdot)/s[i].V));
 }
 external+=external_av;w->boundary.external_power=external;w->boundary.external_av_power=external_av;
 a->energy=energy+potential;a->potential=potential;a->power_defect=power-external;a->power_scale=scale+fabsl(external-open_power)+open_scale;
 a->min_entropy_factor=1;
 if(getenv("SUPPORT_WALL_AUDIT") && w->face_horizon==0 && trial_dt==0 && s[0].x[0]<.0025){
  const GfsFvGeometry *g=w->mesh.geometry;
  double inv_av=0,dtac=HUGE_VAL,invwall=0,c0=sqrt(gamma*s[0].P*s[0].V/s[0].m);
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace *f=g->face+k;const int j=f->j<0?0:f->j;
   double vj=f->j<0?-s[0].v[0]:vp_sign(f->mirror,0)*s[j].v[0];
   double mu=(vj-s[0].v[0])*f->normal[0],comp=fmax(0.,-mu),rho=.5*(s[0].m/s[0].V+s[j].m/s[j].V);
   double csj=sqrt(gamma*s[j].P*s[j].V/s[j].m),d=f->distance,scale=.5*(s[0].V+s[j].V)/d;
   double row=rho*f->area*fmax(.5*(c0+csj)+4*comp,scale*(.5*(c0+csj)+4*scale*comp))*(1/s[0].m+1/sqrt(s[0].m*s[j].m));
   inv_av+=row;if(f->mirror || f->j<0)invwall=row;
   dtac=fmin(dtac,w->c.cfl*d/(c0+csj+4*comp+fabs(mu)));
  }
  w->wall_audit[0]=dtac;w->wall_audit[1]=1/inv_av;w->wall_audit[2]=invwall/inv_av;
  w->wall_audit[3]=w->c.cfl*s[0].V/(c0+fabs(r[0].Vdot));
  w->wall_audit[4]=before_wall/s[0].m;w->wall_audit[5]=(r[0].force[0]-before_wall)/s[0].m;w->wall_audit[6]=a->dt;
 }
 free(c);
 if(getenv("GFS_VAR_FACE_AUDIT"))fprintf(stderr,"[VAR_FACE_WORK] cap_min=%.17g cap_max=%.17g weight_heat=%.17g heat=%.17g rank_loss=%d defect=%.17g scale=%.17g\n",min_fraction,max_fraction,weight_heat,a->heat_sum,rank_loss,a->power_defect,a->power_scale);
 if(!isfinite(a->energy)||!isfinite(a->power_defect)||!(a->dt>0)||fabs(a->power_defect)>2e-9*fmax(a->power_scale,1e-25)){a->failure=12;return 0;}
 if(trial_dt>0&&trial_dt>a->dt*(1+1e-12)){w->performance.cfl_early++;return -1;}
 return 1;
}
