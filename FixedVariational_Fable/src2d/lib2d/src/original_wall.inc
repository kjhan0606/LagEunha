/* Same condensed pressure variational derivative with prescribed open
 * coordinates. Stationary facets have zero sweep and no W Jacobian.
 * Their pressure reaction is already in the derivative of the cut volume.
 * Never add a second PA n force or a Riemann wall flux. */
static const GfsVarPressureState*vp_cyl_state(GfsVarPressureWorkspace*w,
 const GfsVarPressureState*s,int j){return j<w->c.n?s+j:w->sites+j;}
/* A wall ghost reflects the vector in the stationary slip plane. */
static void vp_cyl_reflect(const double n[3],const double u[3],double result[3]){
 double normal=u[0]*n[0]+u[1]*n[1];
 for(int d=0;d<2;d++)result[d]=u[d]-2*n[d]*normal;
}
#include "heldout_viscosity.inc"
/* GFS_VAR_AV_LIMITED=1 (same law in 1D/2D/3D): the gradient used to reconstruct the pair jump is
 * Barth-Jespersen limited per velocity component over all faces of the cell, exactly as the MUSCL
 * reconstruction of the Riemann reference: no face prediction leaves the range of the cell and its
 * neighbours. At a discontinuity the reconstructed jump is the full jump; a linear field is untouched.
 * GFS_VAR_AV_NO_FLOOR=1: delta = clamp(reconstructed,0,closing), the acoustic dissipation of the
 * Riemann face without the compression-fraction floor. */
static int vp_av_limited(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_LIMITED");v=e&&!strcmp(e,"1");}return v;}
static int vp_av_no_floor(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_NO_FLOOR");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_AV_PAIR_SIGNAL=1 (same law in 1D/2D/3D): the acoustic part of each side's impedance uses
 * the pair signal speed c*=max(ci,cj) (Davis bound, as the HLLC of the Riemann reference and the
 * cs+csj CFL); the shock term b is unchanged. GFS_VAR_AV_IMPEDANCE_SPLIT=1: side i receives
 * Zj/(Zi+Zj) of the pair heat q*A*|dun| instead of 1/2 (each side dissipates q times its own
 * velocity change q/Z). Forces are unchanged by the split; total heat is unchanged. */
static int vp_av_pair_signal(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_PAIR_SIGNAL");v=e&&!strcmp(e,"1");}return v;}
static int vp_av_impedance_split(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_IMPEDANCE_SPLIT");v=e&&!strcmp(e,"1");}return v;}
static _Thread_local double vp_share=.5;
/* GFS_VAR_AV_HUGONIOT=1 (same law in 1D/2D/3D): the pair viscosity is the Hugoniot excess of the
 * two-shock pressure over the acoustic one, q = delta*[Zi Zj/(Zi+Zj) - zi zj/(zi+zj)], z=rho*c.
 * The acoustic part rho*c*delta of a compression is reversible (isentropic); a shock dissipates at
 * third order in the jump, T ds ~ (gamma+1) du^3/(12 c). The excess is ~rho(gamma+1)delta^2/16 for
 * delta<<c and the full two-shock pressure rho(gamma+1)delta^2/8 for delta>>c. Cell-scale velocity
 * differences at Mach 1e-2 (shear, jitter) are then dissipated 1e-2 times less than a shock of the
 * same delta would be per unit of its acoustic work, without a compression or shear switch. No
 * opening-face term (a rarefaction is acoustic). */
static int vp_av_hugoniot(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_HUGONIOT");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 (Fable review 2026-11-26; same law in 1D/2D/3D): the weight equation
 * and its slip heat use the same pair impedances Z_i, Z_j as the pair viscosity of that face (pair
 * signal speed and two-shock term of the delta of the viscosity; delta=0 on opening faces gives rho_K c*),
 * instead of each cell's own rho c. One Riemann solver per face for the volume and the momentum
 * channels; equal to the acoustic law in smooth flow; a cold cell reached by a front then resists and
 * is heated with rho_cold (c* + b) as in the HLL/HLLC reference (Davis speeds). vp_last_delta records
 * the delta of the last pair_q call of this thread. */
static int vp_weight_pair_impedance(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WEIGHT_PAIR_IMPEDANCE");v=e&&!strcmp(e,"1");}return v;}
static _Thread_local double vp_last_delta=0;
static void vp_pair_Z(double delta,double gamma,double rhoi,double rhoj,double ci,double cj,double*Zi,double*Zj){
 double zi=rhoi*ci,zj=rhoj*cj,c=vp_av_pair_signal()?fmax(ci,cj):0;
 double bi=.25*(gamma+1)*delta*zj/(zi+zj),bj=.25*(gamma+1)*delta*zi/(zi+zj);
 *Zi=rhoi*(hypot(c>0?c:ci,bi)+bi);*Zj=rhoj*(hypot(c>0?c:cj,bj)+bj);
}
static double vp_pair_q(double delta,double gamma,double rhoi,double rhoj,double ci,double cj){
 vp_last_delta=delta;
 double zi=rhoi*ci,zj=rhoj*cj,c=vp_av_pair_signal()?fmax(ci,cj):0;
 double bi=.25*(gamma+1)*delta*zj/(zi+zj),bj=.25*(gamma+1)*delta*zi/(zi+zj);
 double Zi=rhoi*(hypot(c>0?c:ci,bi)+bi),Zj=rhoj*(hypot(c>0?c:cj,bj)+bj);
 vp_share=vp_av_impedance_split()?Zj/(Zi+Zj):.5;
 if(vp_av_hugoniot()){const double ai=rhoi*(c>0?c:ci),aj=rhoj*(c>0?c:cj);return delta*fmax(0.,(Zi/(Zi+Zj))*Zj-(ai/(ai+aj))*aj);}
 return delta*(Zi/(Zi+Zj))*Zj;
}
static int vp_cyl_fit_velocity(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){
 GfsFaceExcludedFit *fit_cache=heldout_prepare(w->c.n);
 int failed=0;
#pragma omp parallel for if(w->c.n>1024) reduction(|:failed) schedule(static)
 for(int i=0;i<w->c.n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;
  GfsVelocityFit fit;gfs_velocity_fit_init(&fit,2);
  int contacts=0;double lo[2]={0,0},hi[2]={0,0};
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;
   if(vp_box_face(f))continue;
   double length=vp_box_contact_geometry(w,f,NULL);
   if(length<=0)continue;
   contacts++;
   double image[3]={0},dv[3]={0};
   if(f->j<0){
    double vi[3]={s[i].v[0],s[i].v[1],0};
    vp_cyl_reflect(f->normal,vi,image);
   }else{
    const GfsVarPressureState*sj=vp_cyl_state(w,s,f->j);
    image[0]=vp_sign(f->mirror,0)*sj->v[0];image[1]=vp_sign(f->mirror,1)*sj->v[1];
   }
   for(int d=0;d<2;d++){dv[d]=image[d]-s[i].v[d];lo[d]=fmin(lo[d],dv[d]);hi[d]=fmax(hi[d],dv[d]);}
   /* GFS_VAR_AV_FIT=1 (same law in 1D/2D/3D): each face constrains the directional derivative dv/d
    * along the pair with weight A*d (twice the area of the generator-face kite) instead of A/d
    * (A/d^2 in 3D). With A/d a neighbour at d<<h dominates the fit and its velocity noise enters the
    * gradient as dv/d; the reconstructed jumps on all other faces of the two cells are then wrong by
    * a large fraction of the resolved shear (heat-weighted residual/normal speed 0.3 in Gresho) and
    * the reconstruction viscosity dissipates them. With A*d the variance of the fitted gradient under
    * uncorrelated velocity noise has no 1/d term. Exact for linear fields with any weights. */
   static int avfit=-1;if(avfit<0){const char*e=getenv("GFS_VAR_AV_FIT");avfit=e&&!strcmp(e,"1");}
   if(avfit){if(!gfs_velocity_fit_add_weight(&fit,f->r,dv,length*hypot(f->r[0],f->r[1])))failed=1;}
   else if(!gfs_velocity_fit_add_face(&fit,f->r,dv,length))failed=1;
  }
  if(contacts==0)memset(w->velocity_gradient[i],0,sizeof(*w->velocity_gradient));
  else if(fit_cache){
   if(!gfs_velocity_fit_prepare_exclusion(&fit,w->velocity_gradient[i],fit_cache+i))failed=1;
  }else if(!gfs_velocity_fit_solve(&fit,w->velocity_gradient[i],NULL))failed=1;
  if(contacts&&vp_av_limited())for(int d=0;d<2;d++){
   double alpha=1,(*a)[3]=w->velocity_gradient[i];
   for(int k=0;k<g->faces;k++){
    GfsFvNativeFace*f=g->face+k;
    if(vp_box_face(f)||!(vp_box_contact_geometry(w,f,NULL)>0))continue;
    double p=a[d][0]*f->centroid[0]+a[d][1]*f->centroid[1];
    if(p>0)alpha=fmin(alpha,hi[d]/p);else if(p<0)alpha=fmin(alpha,lo[d]/p);
   }
   for(int e=0;e<3;e++)a[d][e]*=alpha;
  }
 }
 return !failed;
}
/* The two reconstructions use the same midpoint of the physical contact.
 * Prescribed exterior data are piecewise constant. Reflection gives R G R
 * for the slip image at a polygon facet. */
/* GFS_VAR_AV_PAIR_LINE=1: the resolved part of the pair closing speed n.(vi-vj) is the trapezoid line
 * integral of the fitted gradients along the generator segment, jump = vj-vi-(a+b)r/2 (the face centroid
 * is a flux location; this force acts along r). Exact for quadratic fields on any shear or weight.
 * GFS_VAR_AV_STRAIN_SWITCH=1: the compression switch separates compression from both volume-preserving
 * modes, |curl| -> sqrt(max(0,2(|G|_F^2-(tr G)^2))) (= |curl| for rotation, 2|s| for pure strain, 0 for
 * uniaxial or isotropic compression). */
static int vp_av_pair_line(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_PAIR_LINE");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_AV_STRAIN_SWITCH=2: balanced-strain form (same law in 1D/2D/3D). With eigenvalues l of the
 * symmetric part, the volume-preserving deformation is the part of the stretching balanced by
 * compression in other directions, m=min(sum l+, -sum l-); shape=sqrt(curl^2+4m^2). Equal to form 1 for
 * pure shear and rotation; 0 for uniaxial, isotropic and curved-front (a<0, b<<|a|) compression. */
static int vp_av_strain_switch(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_STRAIN_SWITCH");v=e?atoi(e):0;}return v;}
static double vp_shape_rate(const double (*g)[3]){
 if(vp_av_strain_switch()==2){
  double h=.5*(g[0][0]+g[1][1]),q=hypot(.5*(g[0][0]-g[1][1]),.5*(g[0][1]+g[1][0])),w=g[1][0]-g[0][1];
  double l1=h+q,l2=h-q,pos=fmax(l1,0)+fmax(l2,0),neg=-fmin(l1,0)-fmin(l2,0),m=fmin(pos,neg);
  return sqrt(w*w+4*m*m);
 }
 double f2=0,tr=g[0][0]+g[1][1];for(int d=0;d<2;d++)for(int e=0;e<2;e++)f2+=g[d][e]*g[d][e];
 return sqrt(fmax(0.,2*(f2-tr*tr)));
}
static int vp_av_compressive(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_COMPRESSIVE");v=e?atoi(e):0;}return v;}
/* GFS_VAR_AV_OFF=1: DIAGNOSTIC ONLY, no pair viscosity (closing and opening). */
static int vp_av_off(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_OFF");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_AV_SQUEEZE=1 (2026-11-29, user's head-on repulsion): the closing speed that enters the pair viscosity is
 * multiplied by F = max(1, l/d), l = mean chord of the two cells along the face normal (the chord of
 * GFS_VAR_VOLUME_MATCH=2), d = generator distance. The gas between two approaching generators is compressed at
 * the rate u/d and leaves sideways at the sound speed over the cell size, so its over-pressure is rho c u (l/d);
 * for a pair that fills its two cells (any affinely deformed lattice) l = d and nothing changes. The fixed-weight
 * law (gfs_variational_pair_pressure) has the same factor with l = sqrt(V). vp_squeeze_last = F of the last call. */
/* GFS_VAR_WALL_SQUEEZE=1 (2026-12-07, user: "the wall gives the generator no force"; default off): the head-on
 * repulsion also acts on a facet of the fixed solid body, against the mirror image of the cell across the facet
 * (f->r, the image that the wall viscosity already uses), as it does at a reflecting wall of the box. */
static int vp_wall_squeeze(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WALL_SQUEEZE");v=e&&!strcmp(e,"1");}return v;}
static int vp_av_squeeze(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_SQUEEZE");v=e?atoi(e):0;}return v;}
static _Thread_local double vp_squeeze_last=1;
/* GFS_VAR_AV_SQUEEZE=2 (2026-11-29): the same factor, but only the EXCESS q(F delta) - q(delta) is the repulsion, and
 * it is applied locally implicitly (face_response.inc): scaled by 1/(1 + h Lambda), h the tick and Lambda the larger
 * row bound of the excess of the two cells, so that within a tick it can stop the approach of a pair but its rate
 * never exceeds 1/h. It then needs no step limit; the viscosity q(delta) itself and its limit are unchanged.
 * vp_squeeze_excess / vp_squeeze_xshare: excess pressure and its heat share to the calling cell (last call). */
static _Thread_local double vp_squeeze_excess=0,vp_squeeze_xshare=.5;
static double vp_squeeze_factor(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,int i,const GfsFvNativeFace*f){
 const GfsFvGeometry*g=w->mesh.geometry+i;const int j=f->j;double si=0,sj=0;
 for(int q=0;q<g->faces;q++)si+=g->face[q].area*fabs(g->face[q].normal[0]*f->normal[0]+g->face[q].normal[1]*f->normal[1]);
 if(!(si>0))return 1;
 double l=2*s[i].V/si;
 if(j>=0&&j<w->c.n&&!f->mirror){
  const GfsFvGeometry*gj=w->mesh.geometry+j;
  for(int q=0;q<gj->faces;q++)sj+=gj->face[q].area*fabs(gj->face[q].normal[0]*f->normal[0]+gj->face[q].normal[1]*f->normal[1]);
  if(sj>0)l=s[i].V/si+s[j].V/sj;
 }
 return fmax(1.,l/f->distance);
}
static double vp_cyl_pair_viscosity(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
 int i,const GfsFvNativeFace*f,const double z[2],double contact,double ci,double cj){
 vp_squeeze_last=1;vp_squeeze_excess=0;
 if(!(contact>0))return 0;
 if(vp_av_off())return 0;
 const double (*a)[3]=w->velocity_gradient[i];
 double image_gradient[3][3]={{0}},vi[3]={s[i].v[0],s[i].v[1],0},vj[3]={0},jump[3]={0};
 const double (*b)[3]=image_gradient;
 const GfsVarPressureState*sj;
 int j=f->j;
 if(j<0){
  sj=s+i;vp_cyl_reflect(f->normal,vi,vj);
  double mirror[2][2];
  for(int k=0;k<2;k++)for(int l=0;l<2;l++)mirror[k][l]=(k==l)-2*f->normal[k]*f->normal[l];
  for(int d=0;d<2;d++)for(int e=0;e<2;e++)for(int k=0;k<2;k++)for(int l=0;l<2;l++)
   image_gradient[d][e]+=mirror[d][k]*a[k][l]*mirror[l][e];
 }else{
  sj=vp_cyl_state(w,s,j);
  for(int d=0;d<2;d++)vj[d]=vp_sign(f->mirror,d)*sj->v[d];
  if(j<w->c.n){
   if(!f->mirror)b=w->velocity_gradient[j];
   else for(int d=0;d<2;d++)for(int e=0;e<2;e++)
    image_gradient[d][e]=vp_sign(f->mirror,d)*vp_sign(f->mirror,e)*w->velocity_gradient[j][d][e];
  }
 }
 for(int d=0;d<2;d++){
  jump[d]=vj[d]-vi[d];
  for(int e=0;e<2;e++)jump[d]+=vp_av_pair_line()?-.5*(a[d][e]+b[d][e])*f->r[e]:b[d][e]*(z[e]-f->r[e])-a[d][e]*z[e];
 }
 GfsVariationalFace face={.dim=2,.area=contact,.separation=f->distance,.normal={f->normal[0],f->normal[1],0}};
 double fraction=vp_av_strain_switch()?gfs_variational_compression_fraction(a[0][0]+a[1][1],vp_shape_rate(a),b[0][0]+b[1][1],vp_shape_rate(b))
                                       :gfs_variational_compression_fraction(a[0][0]+a[1][1],a[1][0]-a[0][1],
                                                      b[0][0]+b[1][1],b[1][0]-b[0][1]);
 if(!w->c.dynamic)return gfs_variational_pair_pressure(&face,vi,vj,jump,s[i].m/s[i].V,ci,
                                      sj->m/sj->V,cj,fraction,sqrt(s[i].V),sqrt(sj->V));
 double closing=0,reconstructed=0;
 for(int d=0;d<2;d++){closing+=(vi[d]-vj[d])*f->normal[d];reconstructed-=jump[d]*f->normal[d];}
 if(closing<=0)return 0;
 double delta=vp_av_no_floor()?fmin(closing,fmax(0.,reconstructed))
                              :fmin(closing,fmax(fmax(0.,reconstructed),fmin(1.,fmax(0.,fraction))*closing));
 double rhoi=s[i].m/s[i].V,rhoj=sj->m/sj->V,zi=rhoi*ci,zj=rhoj*cj;
 double bi=.25*(w->c.gamma+1)*delta*zj/(zi+zj),bj=.25*(w->c.gamma+1)*delta*zi/(zi+zj);
 double Zi=rhoi*(hypot(ci,bi)+bi),Zj=rhoj*(hypot(cj,bj)+bj);
 const double native=vp_pair_q(delta,w->c.gamma,rhoi,rhoj,ci,cj);(void)Zi;(void)Zj;
#ifdef GFS_HELDOUT_EVOLVE
 /* GFS_VAR_AV_NATIVE_FLOOR=1: the 1D/3D floor fraction*closing instead of the held-out deficit. */
 static int native_floor=-1;if(native_floor<0){const char*e=getenv("GFS_VAR_AV_NATIVE_FLOOR");native_floor=e&&!strcmp(e,"1");}
 /* GFS_VAR_AV_COMPRESSIVE=1 (same law in 1D/2D/3D): the pair viscosity acts on the compressive part
  * of the closing speed only, delta=fraction*closing; the reconstruction residual no longer bypasses
  * the compression switch (it dissipated cell-scale shear jitter: 87% of the Gresho AV heat) and
  * there is no opening-face term. =2 keeps the opening-face term. */
 const double active=vp_av_compressive()?fmin(1.,fmax(0.,fraction))*closing
                    :vp_av_no_floor()?fmin(closing,fmax(0.,reconstructed))
                    :native_floor?delta:heldout_delta(w,s,i,f,closing,reconstructed,fraction,NULL);
 {static int diag=-1;if(diag<0)diag=getenv("GFS_VAR_AV_DIAG")!=NULL;
  if(diag&&j>i&&j<w->c.n){
#pragma omp critical(avdiag)
   fprintf(stderr,"[AVDIAG] c d=%.6g h=%.6g A=%.6g u=%.6g rec=%.6g frac=%.4g delta=%.6g z=%.4g r=%.4g\n",f->distance,sqrt(s[i].V),contact,closing,reconstructed,fraction,active,hypot(z[0]-.5*f->r[0],z[1]-.5*f->r[1]),hypot(s[i].x[0]-.5,s[i].x[1]-.5));}}
 if((vp_av_squeeze()==2||vp_av_squeeze()==3)&&(f->j>=0||vp_wall_squeeze())){
  const double qb=vp_pair_q(active,w->c.gamma,rhoi,rhoj,ci,cj),share=vp_share,db=vp_last_delta;
  vp_squeeze_last=vp_squeeze_factor(w,s,i,f);
  /* GFS_VAR_AV_SQUEEZE=3 (Astra consultation 5, proposal 1): the repulsion is driven by the approach of the pair that
   * the smooth deformation does not explain, delta_shape = min(c, [c - c_resolved]_+), c_resolved = -1/2 n.(G_i+G_j) r
   * with the unlimited velocity fits (zero for affine and, with exact gradients, quadratic motion), not by the
   * shock deficit of the viscosity; the ordinary viscosity is unchanged. */
  double ds=active;
  if(vp_av_squeeze()==3){double cres=0;for(int d=0;d<2;d++)for(int e=0;e<2;e++)cres-=.5*f->normal[d]*(a[d][e]+b[d][e])*f->r[e];ds=fmin(closing,fmax(0.,closing-cres));}
  if(vp_squeeze_last>1&&ds>0){
   const double qf=vp_pair_q(ds*vp_squeeze_last,w->c.gamma,rhoi,rhoj,ci,cj),q0=vp_pair_q(ds,w->c.gamma,rhoi,rhoj,ci,cj);
   vp_squeeze_excess=fmax(0.,qf-q0);vp_squeeze_xshare=vp_share;vp_share=share;vp_last_delta=db;
  }
  return qb;
 }
 if(vp_av_squeeze()&&(f->j>=0||vp_wall_squeeze())){vp_squeeze_last=vp_squeeze_factor(w,s,i,f);return vp_pair_q(active*vp_squeeze_last,w->c.gamma,rhoi,rhoj,ci,cj);}
 return vp_pair_q(active,w->c.gamma,rhoi,rhoj,ci,cj);
#else
 if(heldout_output)heldout_viscosity_measure(w,s,i,f,contact,closing,reconstructed,
                                              fraction,native,ci,cj);
 return native;
#endif
}
static double vp_cyl_pair_viscosity_open(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
 int i,const GfsFvNativeFace*f,const double z[2],double contact,double ci,double cj){
 if(!(contact>0))return 0;
 if(vp_av_off()||vp_av_compressive()==1||vp_av_hugoniot())return 0;
 const double (*a)[3]=w->velocity_gradient[i];
 double image_gradient[3][3]={{0}},vi[3]={s[i].v[0],s[i].v[1],0},vj[3]={0},jump[3]={0};
 const double (*b)[3]=image_gradient;
 const GfsVarPressureState*sj;
 int j=f->j;
 if(j<0){
  sj=s+i;vp_cyl_reflect(f->normal,vi,vj);
  double mirror[2][2];
  for(int k=0;k<2;k++)for(int l=0;l<2;l++)mirror[k][l]=(k==l)-2*f->normal[k]*f->normal[l];
  for(int d=0;d<2;d++)for(int e=0;e<2;e++)for(int k=0;k<2;k++)for(int l=0;l<2;l++)
   image_gradient[d][e]+=mirror[d][k]*a[k][l]*mirror[l][e];
 }else{
  sj=vp_cyl_state(w,s,j);
  for(int d=0;d<2;d++)vj[d]=vp_sign(f->mirror,d)*sj->v[d];
  if(j<w->c.n){
   if(!f->mirror)b=w->velocity_gradient[j];
   else for(int d=0;d<2;d++)for(int e=0;e<2;e++)
    image_gradient[d][e]=vp_sign(f->mirror,d)*vp_sign(f->mirror,e)*w->velocity_gradient[j][d][e];
  }
 }
 for(int d=0;d<2;d++){
  jump[d]=vj[d]-vi[d];
  for(int e=0;e<2;e++)jump[d]+=vp_av_pair_line()?-.5*(a[d][e]+b[d][e])*f->r[e]:b[d][e]*(z[e]-f->r[e])-a[d][e]*z[e];
 }
 /* GFS_VAR_AV_SYMMETRIC=1 (same law as 3D LAG3D_VAR_AV_SYMMETRIC): acoustic dissipation on an
  * opening face, rarefaction impedance, limited by the reconstructed opening jump. */
 double opening=0,reconstructed=0;
 for(int d=0;d<2;d++){opening+=(vj[d]-vi[d])*f->normal[d];reconstructed+=jump[d]*f->normal[d];}
 if(opening<=0)return 0;
 double delta=fmin(opening,fmax(0.,reconstructed));
 {static int diag=-1;if(diag<0)diag=getenv("GFS_VAR_AV_DIAG")!=NULL;
  if(diag&&j>i&&j<w->c.n){
#pragma omp critical(avdiag)
   fprintf(stderr,"[AVDIAG] o d=%.6g h=%.6g A=%.6g u=%.6g rec=%.6g frac=%.4g delta=%.6g z=%.4g r=%.4g\n",f->distance,sqrt(s[i].V),contact,opening,reconstructed,0.,delta,hypot(z[0]-.5*f->r[0],z[1]-.5*f->r[1]),hypot(s[i].x[0]-.5,s[i].x[1]-.5));}}
 double c=vp_av_pair_signal()?fmax(ci,cj):0,zi=s[i].m/s[i].V*(c>0?c:ci),zj=sj->m/sj->V*(c>0?c:cj);
 vp_share=vp_av_impedance_split()?zj/(zi+zj):.5;
 return delta*zi*zj/(zi+zj);
}
static int vp_av_symmetric(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_SYMMETRIC");v=e&&!strcmp(e,"1");}return v;}
static int vp_cylinder_rhs(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*a,double trial_dt){
 int n=w->c.n;double gamma=w->c.gamma;
 if(!vp_cyl_fit_velocity(w,s)){a->failure=21;return 0;}
 memset(r,0,n*sizeof(*r));memset(w->px,0,n*sizeof(*w->px));memset(w->pw,0,n*sizeof(double));
 memset(&w->boundary,0,sizeof(w->boundary));
 /* Prescribed pressure contributes its conservative boundary traction.
  * Its W and coordinate pullbacks enter the SAME transpose solve. */
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;if(f->j<n)continue;
   double v=f->area/f->distance*w->sites[f->j].P;
   w->pw[i]+=.5*v;for(int d=0;d<2;d++)w->px[i][d]+=v*f->centroid[d];
  }
  w->bv[i]=w->P[i]+w->D[i]*w->pw[i];
 }
 int solved;
 if(w->box_active){double begin=omp_get_wtime();w->performance.linear_solves++;
  solved=vp_box_solve(w,w->D,w->bv,w->psi,a,1);w->performance.linear_seconds+=omp_get_wtime()-begin;
 }else solved=vp_solve(w,w->D,w->bv,w->psi,a);
 if(!solved){a->failure=8;return 0;}
 vp_JT(w,w->psi,w->fw);
 long double explicit_power=0,external_av=0;
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;double rho=s[i].m/s[i].V,cs=sqrt(gamma*s[i].P/rho),av_bound=0;
  r[i].force[0]-=w->px[i][0];r[i].force[1]-=w->px[i][1];w->bv[i]=0;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;double mu=0,csj,rhob,mj;
   if(vp_box_face(f)){
    for(int d=0;d<2;d++){
     r[i].force[d]+=w->psi[i]*f->area*f->normal[d];
     w->bv[i]+=f->area*f->normal[d]*s[i].v[d];
    }
    continue; /* translating cap, not a stationary reflecting wall */
   }
   if(j<0){
    /* Original reflected wall viscosity, including its exact heat partner. */
    for(int d=0;d<2;d++)mu-=2*s[i].v[d]*f->normal[d];
    csj=cs;rhob=rho;mj=s[i].m;w->boundary.wall_faces++;
   }else{
    const GfsVarPressureState*sj=vp_cyl_state(w,s,j);double fac=f->area/f->distance,bext=0;
    for(int d=0;d<2;d++){
     r[i].force[d]+=fac*w->psi[i]*f->centroid[d];
     if(j<n)r[j].force[d]+=fac*w->psi[i]*(f->r[d]-f->centroid[d]);
     else bext+=fac*(f->r[d]-f->centroid[d])*sj->v[d];
     w->bv[i]+=fac*(f->centroid[d]*s[i].v[d]+(f->r[d]-f->centroid[d])*sj->v[d]);
     mu+=(sj->v[d]-s[i].v[d])*f->normal[d];
    }
    if(j>=n){explicit_power-=w->psi[i]*bext;w->boundary.external_faces++;}
    csj=sqrt(gamma*sj->P*sj->V/sj->m);rhob=.5*(rho+sj->m/sj->V);mj=sj->m;
    a->pair_ratio=fmax(a->pair_ratio,fabs(s[i].W-sj->W)/(f->distance*f->distance));
   }
   double comp=fmax(-mu,0),z[2];
   double contact=vp_box_contact_geometry(w,f,z);
   double av=vp_cyl_pair_viscosity(w,s,i,f,z,contact,cs,csj);
   double Vj=j<0?s[i].V:vp_cyl_state(w,s,j)->V;
   double scale=(.5*sqrt(s[i].V)+.5*sqrt(Vj))/f->distance;
   double derivative=rhob*contact*fmax(.5*(cs+csj)+4*comp,
                                        scale*(.5*(cs+csj)+4*scale*comp));
   av_bound+=derivative*(1/s[i].m+1/sqrt(s[i].m*mj));
   double heat=vp_share*av*contact*comp,mechanical=0;
   for(int d=0;d<2;d++){
    double force=-av*contact*f->normal[d];r[i].force[d]+=force;mechanical+=force*s[i].v[d];
    if(j<0)w->boundary.wall_av_force[d]+=force;
   }
   r[i].heat+=heat;
   if(j<0)w->boundary.wall_heat+=heat;
   else if(j>=n)external_av+=mechanical+heat;
   a->dt=fmin(a->dt,w->c.cfl*f->distance/(cs+csj+4*comp+fabs(mu)));
  }
  if(av_bound>0)a->dt=fmin(a->dt,1/av_bound);
  if(w->active[i]){
   int j=w->near[i];a->active++;double q=w->fw[i]-w->pw[i];
   const GfsVarPressureState*sj=vp_cyl_state(w,s,j);
   for(int d=0;d<2;d++){
    double fx=w->cx[i][d];r[i].force[d]-=fx*q;
    if(j<n)r[j].force[d]+=fx*q;else explicit_power-=q*fx*sj->v[d];
   }
  }
  double ri=1+(gamma-1)*w->fp[i]/s[i].V*(w->pw[i]-w->fw[i]);
  if(!(ri>0)||!isfinite(ri)){a->failure=9;return 0;}
  r[i].entropy_factor=ri;a->min_entropy_factor=fmin(a->min_entropy_factor,ri);
  r[i].Kdot=r[i].heat*s[i].K/(s[i].U*ri);a->heat_sum+=r[i].heat;
 }
 /* Keep the per-site nearest ceiling; pair_ratio is diagnostic as in RT/KH. */
 if(trial_dt>0&&trial_dt>a->dt*(1+1e-12)){w->performance.cfl_early++;return -1;}
 for(int i=0;i<n;i++){
  double fxv=0;
  if(w->active[i]){
   const GfsVarPressureState*sj=vp_cyl_state(w,s,w->near[i]);
   for(int d=0;d<2;d++)fxv+=w->cx[i][d]*(sj->v[d]-s[i].v[d]);
  }
  w->kd[i]=fxv+w->fp[i]*s[i].P/s[i].K*r[i].Kdot;
 }
 vp_J(w,w->kd,w->vd);
 for(int i=0;i<n;i++){w->vd[i]+=w->bv[i];w->trialW[i]=w->D[i]*w->vd[i];}
 if(!vp_solve(w,w->D,w->trialW,w->step,a)){a->failure=11;return 0;}
 vp_J(w,w->step,w->tmp);
 long double energy=0,power=0,scale=0,boundary=explicit_power+external_av;
 for(int i=0;i<n;i++){
  r[i].Vdot=w->vd[i]-w->tmp[i];r[i].Wdot=w->kd[i]-w->D[i]*r[i].Vdot;
  double udot=-s[i].P*r[i].Vdot+s[i].U/s[i].K*r[i].Kdot;
  boundary-=w->pw[i]*r[i].Wdot;
  for(int d=0;d<2;d++){
   boundary-=w->px[i][d]*s[i].v[d];power+=(long double)s[i].v[d]*r[i].force[d];
   scale+=fabs(s[i].v[d]*r[i].force[d]);energy+=.5L*s[i].m*s[i].v[d]*s[i].v[d];
  }
  energy+=s[i].U;power+=udot;scale+=fabs(udot);
  double h=sqrt(s[i].V),speed=h*fabs(r[i].Vdot)/s[i].V;
  a->dt=fmin(a->dt,w->c.cfl*h/(sqrt(gamma*s[i].P*s[i].V/s[i].m)+speed));
 }
 w->boundary.external_power=boundary;w->boundary.external_av_power=external_av;
 a->energy=energy;a->potential=0;a->power_defect=power-boundary;a->power_scale=scale+fabsl(boundary);
 if(!isfinite(a->energy)||!(a->dt>0)||!isfinite(a->dt)||fabs(a->power_defect)>2e-9*fmax(a->power_scale,1e-25)){
  a->failure=12;return 0;
 }
 return 1;
}
