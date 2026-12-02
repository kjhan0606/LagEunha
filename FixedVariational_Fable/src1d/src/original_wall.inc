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
/* GFS_VAR_AV_LIMITED=1 / GFS_VAR_AV_NO_FLOOR=1: the same AV law as 2D/3D (Barth-Jespersen limited
 * velocity gradient for the reconstructed pair jump; delta=clamp(reconstructed,0,closing)). */
static int vp_av_limited(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_LIMITED");v=e&&!strcmp(e,"1");}return v;}
static int vp_av_no_floor(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_NO_FLOOR");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_AV_PAIR_SIGNAL / GFS_VAR_AV_IMPEDANCE_SPLIT: same law as 2D/3D (pair signal speed
 * c*=max(ci,cj) in the acoustic part of the impedance; side i receives Zj/(Zi+Zj) of the pair heat). */
static int vp_av_pair_signal(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_PAIR_SIGNAL");v=e&&!strcmp(e,"1");}return v;}
static int vp_av_impedance_split(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_IMPEDANCE_SPLIT");v=e&&!strcmp(e,"1");}return v;}
static _Thread_local double vp_share=.5;
/* normal matrix (1D: one number) of the viscosity fit per cell, for the held-out floor (GFS_VAR_AV_NATIVE_FLOOR=0) */
static double *vp_fitm=NULL;static int vp_fitm_n=0;
static int vp_av_heldout(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_NATIVE_FLOOR"),*f=getenv("GFS_VAR_AV_FIT");v=e&&!strcmp(e,"0")&&f&&!strcmp(f,"1");}return v;}
static int vp_cyl_fit_velocity(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){
 int failed=0;
 if(vp_fitm_n<w->c.n){free(vp_fitm);vp_fitm=malloc((size_t)w->c.n*sizeof(double));vp_fitm_n=vp_fitm?w->c.n:0;if(!vp_fitm)return 0;}
#pragma omp parallel for if(w->c.n>1024) reduction(|:failed) schedule(static)
 for(int i=0;i<w->c.n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;
  GfsVelocityFit fit;gfs_velocity_fit_init(&fit,1);
  int contacts=0;double lo[2]={0,0},hi[2]={0,0};
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;
   if(vp_box_face(f)||interval_open(w,f))continue;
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
   /* GFS_VAR_AV_FIT=1 (same law as 2D/3D): fit weight A*d on the directional derivative. */
   static int avfit=-1;if(avfit<0){const char*e=getenv("GFS_VAR_AV_FIT");avfit=e&&!strcmp(e,"1");}
   if(avfit){if(!gfs_velocity_fit_add_weight(&fit,f->r,dv,length*hypot(f->r[0],f->r[1])))failed=1;}
   else if(!gfs_velocity_fit_add_face(&fit,f->r,dv,length))failed=1;
  }
  vp_fitm[i]=fit.M[0][0];
  if(contacts==0)memset(w->velocity_gradient[i],0,sizeof(*w->velocity_gradient));
  else if(!gfs_velocity_fit_solve(&fit,w->velocity_gradient[i],NULL))failed=1;
  if(contacts&&vp_av_limited())for(int d=0;d<2;d++){
   double alpha=1,(*a)[3]=w->velocity_gradient[i];
   for(int k=0;k<g->faces;k++){
    GfsFvNativeFace*f=g->face+k;
    if(vp_box_face(f)||interval_open(w,f)||!(vp_box_contact_geometry(w,f,NULL)>0))continue;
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
/* GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 (same law as 2D/3D): weight-equation impedance = the pair impedance
 * Z_i, Z_j of the pair viscosity of the same face (see the 2D original_wall.inc). */
static int vp_weight_pair_impedance(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WEIGHT_PAIR_IMPEDANCE");v=e&&!strcmp(e,"1");}return v;}
static _Thread_local double vp_last_delta=0;
static void vp_pair_Z(double delta,double gamma,double rhoi,double rhoj,double ci,double cj,double*Zi,double*Zj){
 double zi=rhoi*ci,zj=rhoj*cj,c=vp_av_pair_signal()?fmax(ci,cj):0;
 double bi=.25*(gamma+1)*delta*zj/(zi+zj),bj=.25*(gamma+1)*delta*zi/(zi+zj);
 *Zi=rhoi*(hypot(c>0?c:ci,bi)+bi);*Zj=rhoj*(hypot(c>0?c:cj,bj)+bj);
}
/* GFS_VAR_AV_SQUEEZE=1 (same law as 2D original_wall.inc, 2026-11-29): the closing speed of the pair viscosity is
 * multiplied by F = max(1, l/d), l = mean length of the two cells (the chord along the face normal in 1D),
 * d = generator distance. vp_squeeze_last = F of the last call. */
static int vp_av_squeeze(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_SQUEEZE");v=e?atoi(e):0;}return v;}
static _Thread_local double vp_squeeze_last=1;
/* GFS_VAR_AV_SQUEEZE=2 (same law as 2D): only the excess q(F delta) - q(delta) is the repulsion; it is applied
 * locally implicitly in face_response.inc. vp_squeeze_excess / vp_squeeze_xshare: excess pressure and heat share. */
static _Thread_local double vp_squeeze_excess=0,vp_squeeze_xshare=.5;
static double vp_squeeze_q(double delta,double gamma,double rhoi,double rhoj,double ci,double cj,double *share){
 const double zi=rhoi*ci,zj=rhoj*cj,bi=.25*(gamma+1)*delta*zj/(zi+zj),bj=.25*(gamma+1)*delta*zi/(zi+zj);
 const double cp=vp_av_pair_signal()?fmax(ci,cj):0;
 const double Zi=rhoi*(hypot(cp>0?cp:ci,bi)+bi),Zj=rhoj*(hypot(cp>0?cp:cj,bj)+bj);
 *share=vp_av_impedance_split()?Zj/(Zi+Zj):.5;
 return delta*(Zi/(Zi+Zj))*Zj;
}
static double vp_cyl_pair_viscosity(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
 int i,const GfsFvNativeFace*f,const double z[2],double contact,double ci,double cj){
 vp_squeeze_last=1;vp_squeeze_excess=0;
 if(!(contact>0))return 0;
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
  for(int e=0;e<2;e++)jump[d]+=b[d][e]*(z[e]-f->r[e])-a[d][e]*z[e];
 }
 GfsVariationalFace face={.dim=2,.area=contact,.separation=f->distance,.normal={f->normal[0],f->normal[1],0}};
 double fraction=gfs_variational_compression_fraction(a[0][0]+a[1][1],a[1][0]-a[0][1],
                                                      b[0][0]+b[1][1],b[1][0]-b[0][1]);
 if(!w->c.dynamic)return gfs_variational_pair_pressure(&face,vi,vj,jump,s[i].m/s[i].V,ci,
                                      sj->m/sj->V,cj,fraction,sqrt(s[i].V),sqrt(sj->V));
 double closing=0,reconstructed=0;
 for(int d=0;d<2;d++){closing+=(vi[d]-vj[d])*f->normal[d];reconstructed-=jump[d]*f->normal[d];}
 if(closing<=0)return 0;
 /* GFS_VAR_AV_NATIVE_FLOOR=0 (same law as 2D heldout_delta and 3D v3_heldout_deficit): the floor acts on
  * the held-out deficit = leave-one-out residual of the viscosity fit of either cell, e/(1-h), h = w/M. In 1D
  * this is the closing speed minus its linear extrapolation from the neighbour on the other side. */
 double floor_base=closing;
 {static int nofrac=-1;if(nofrac<0){const char*e=getenv("GFS_VAR_AV_NO_FRACTION");nofrac=e&&!strcmp(e,"1");}
  if(nofrac&&vp_av_heldout())fraction=1;}
 if(vp_av_heldout()){
  const double wf=contact*f->distance;double extra=0;int valid=0;
  for(int side=0;side<2;side++){
   if(side&&(j<0||j>=w->c.n||f->mirror))continue;
   const double M=vp_fitm[side?j:i],h=M>0?wf/M:1,margin=1-h;
   if(!(h>=0&&margin>64*DBL_EPSILON*(1+h)))continue;
   const double (*gq)[3]=side?b:a;
   const double e=(vj[0]-vi[0])-gq[0][0]*f->r[0];
   extra=fmax(extra,-f->normal[0]*e/margin);valid++;
  }
  if(valid)floor_base=fmin(closing,extra);
 }
 double delta=vp_av_no_floor()?fmin(closing,fmax(0.,reconstructed))
                              :fmin(closing,fmax(fmax(0.,reconstructed),fmin(1.,fmax(0.,fraction))*floor_base));
 if(vp_av_squeeze()==2&&j>=0){
  vp_squeeze_last=fmax(1.,.5*(s[i].V+sj->V)/f->distance);
  if(vp_squeeze_last>1&&delta>0){
   const double ri=s[i].m/s[i].V,rj=sj->m/sj->V;double sh;
   vp_squeeze_excess=fmax(0.,vp_squeeze_q(delta*vp_squeeze_last,w->c.gamma,ri,rj,ci,cj,&vp_squeeze_xshare)-vp_squeeze_q(delta,w->c.gamma,ri,rj,ci,cj,&sh));
  }
 }else if(vp_av_squeeze()&&j>=0){vp_squeeze_last=fmax(1.,.5*(s[i].V+sj->V)/f->distance);delta*=vp_squeeze_last;}
 vp_last_delta=delta;
 double rhoi=s[i].m/s[i].V,rhoj=sj->m/sj->V,zi=rhoi*ci,zj=rhoj*cj;
 double bi=.25*(w->c.gamma+1)*delta*zj/(zi+zj),bj=.25*(w->c.gamma+1)*delta*zi/(zi+zj);
 double cp=vp_av_pair_signal()?fmax(ci,cj):0;
 double Zi=rhoi*(hypot(cp>0?cp:ci,bi)+bi),Zj=rhoj*(hypot(cp>0?cp:cj,bj)+bj);
 vp_share=vp_av_impedance_split()?Zj/(Zi+Zj):.5;
 /* GFS_VAR_AV_HUGONIOT=1 (same law as 2D/3D): two-shock pressure minus the acoustic one. */
 {static int hug=-1;if(hug<0){const char*e=getenv("GFS_VAR_AV_HUGONIOT");hug=e&&!strcmp(e,"1");}
  if(hug){const double ai=rhoi*(cp>0?cp:ci),aj=rhoj*(cp>0?cp:cj);return delta*fmax(0.,(Zi/(Zi+Zj))*Zj-(ai/(ai+aj))*aj);}}
 return delta*(Zi/(Zi+Zj))*Zj;
}
static double vp_cyl_pair_viscosity_open(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
 int i,const GfsFvNativeFace*f,const double z[2],double contact,double ci,double cj){
 if(!(contact>0))return 0;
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
  for(int e=0;e<2;e++)jump[d]+=b[d][e]*(z[e]-f->r[e])-a[d][e]*z[e];
 }
 /* GFS_VAR_AV_SYMMETRIC=1 (same law as 2D/3D): acoustic dissipation on an opening face,
  * rarefaction impedance, limited by the reconstructed opening jump. */
 double opening=0,reconstructed=0;
 for(int d=0;d<2;d++){opening+=(vj[d]-vi[d])*f->normal[d];reconstructed+=jump[d]*f->normal[d];}
 if(opening<=0)return 0;
 double delta=fmin(opening,fmax(0.,reconstructed));
 {static int hug=-1;if(hug<0){const char*e=getenv("GFS_VAR_AV_HUGONIOT");hug=e&&!strcmp(e,"1");}if(hug)return 0;}
 double cp=vp_av_pair_signal()?fmax(ci,cj):0,zi=s[i].m/s[i].V*(cp>0?cp:ci),zj=sj->m/sj->V*(cp>0?cp:cj);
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
