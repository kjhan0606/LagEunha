#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/gfs_material_diffusion.h"
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/gfs_material_dye_fct.h"
/* Reuse the existing centroid-based physical scalar flux and conservative
 * bounded dye exchange. Momentum viscosity is the existing variational
 * LS-gradient/transpose stress, so it is NOT applied a second time here.
 * Q_i changes entropy through the full constrained derivative U_K r_i.
 * The same Kdot then enters the original Vdot/Wdot solve and pressure work. */
/* Native clipping can retain a vanishing edge in only one cell trace.
 * Build one conservative exchange from the union of those traces. Missing
 * counterparts are permitted ONLY within the native geometry's existing
 * closure roundoff budget, 4096 eps times each affected perimeter. No face
 * is discarded, and no pressure/volume geometry tolerance is changed. */
static int vp_re_reverse_face(const GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
 int i,const GfsFvNativeFace*f){
 int j=f->j,image[2];
 for(int d=0;d<2;d++)image[d]=(int)lrint((f->r[d]-(s[j].x[d]-s[i].x[d]))/w->c.L[d]);
 const GfsFvGeometry*g=w->mesh.geometry+j;
 for(int k=0;k<g->faces;k++){
  const GfsFvNativeFace*b=g->face+k;if(b->j!=i||b->mirror)continue;
  int same=1;
  for(int d=0;d<2;d++)if((int)lrint((b->r[d]-(s[i].x[d]-s[j].x[d]))/w->c.L[d])!=-image[d])same=0;
  if(same)return 1;
 }
 return 0;
}
/* REGION MODE (2026-12-05, block evaluation). The slots of a region are material cells [0,n), images of material cells
 * (alias) and prescribed samples. A cell with a face to a prescribed sample ("open") has no closed stencil: it takes
 * no gradient and exchanges nothing; a face is exchanged when both its cells are closed. The rates are therefore those
 * of the whole mesh for the cells whose neighbours are all closed (and, for the bounded dye, whose neighbours'
 * neighbours are). The reverse face is found by the slot of the neighbour and the opposite separation vector (the box
 * of a region is not the periodic box). */
static int vp_re_reverse_region(const GfsVarPressureWorkspace*w,int i,int ja,const GfsFvNativeFace*f){
 const int n=w->c.n;const GfsFvGeometry*g=w->mesh.geometry+ja;const double tol=1e-8*hypot(f->r[0],f->r[1]);
 for(int k=0;k<g->faces;k++){const GfsFvNativeFace*b=g->face+k;
  if(b->mirror||b->j<0||VP_JA(b->j)!=i)continue;
  if(hypot(b->r[0]+f->r[0],b->r[1]+f->r[1])<=tol)return 1;}
 return 0;
}
static int *vp_re_kix=NULL;   /* kept-face index of every slot during one call (2026-12-02) */
/* PARALLEL FORM OF gfs_material_dye_fct (2026-12-05). The limiter of gfs_material_dye_fct.h ran serially (9 % of the
 * wall time of a 256^2 KH step on 16 threads). Same arithmetic, expression by expression: the face terms are computed
 * per face, every cell gathers the terms of its faces through the incidence lists (ascending kept-face index = the
 * order of the serial loop over the faces), minima are exact in any order, and the two statistics that are sums are
 * added serially. Bitwise the result of the serial routine; used when the incidence lists exist. */
static int vp_dye_fct_par(int n,int nf,const int*pair,const GfsMaterialDiffFace*f,const GfsMaterialDiffFlux*flux,
 const double*mass,const double*c,double budget,double*dt,double*rate,GfsDyeFctStats*stats){
 if(n<1||nf<1||!pair||!f||!flux||!mass||!c||!dt||!rate||!stats||!(budget>0)||!isfinite(budget)||!(*dt>0)||!isfinite(*dt))return 0;
 double *a=malloc((size_t)n*6*sizeof(double)),*low=malloc((size_t)nf*sizeof(double)),*Kf=malloc((size_t)nf*sizeof(double)),*Ff=malloc((size_t)nf*sizeof(double));
 int ok=0,bad=0;
 if(!a||!low||!Kf||!Ff)goto done;
 #pragma omp parallel for schedule(static) reduction(|:bad)
 for(int i=0;i<n;i++)if(!(mass[i]>0)||!isfinite(mass[i])||!isfinite(c[i])||c[i]<-256*DBL_EPSILON||c[i]>1+256*DBL_EPSILON)bad=1;
 if(bad)goto done;
 #pragma omp parallel for schedule(static) reduction(|:bad)
 for(int k=0;k<nf;k++){
  int i=pair[2*k],j=pair[2*k+1];if(i<0||j<0||i>=n||j>=n||i==j){bad=1;continue;}
  double dn=f[k].d[0]*f[k].n[0]+f[k].d[1]*f[k].n[1];
  if(!(dn>0)||!(f[k].area>0)||!(f[k].rho[0]>0)||!(f[k].rho[1]>0)||!(f[k].diff>=0)){bad=1;continue;}
  double K=f[k].area*.5*(f[k].rho[0]+f[k].rho[1])*f[k].diff/dn;
  if(!isfinite(K)||!isfinite(flux[k].dye)){bad=1;continue;}
  Kf[k]=K;low[k]=K*(c[j]-c[i]);
 }
 if(bad)goto done;
 #pragma omp parallel for schedule(static)
 for(int t=0;t<n;t++){double a0=0,a1=0,a2=0,a3=0;
  for(long q=vp_io[t];q<vp_io[t+1];q++){const int k=vp_re_kix[vp_inc[q]>>2];if(k<0)continue;
   const double L=low[k],A=flux[k].dye-L;
   if(pair[2*k]==t){a0+=L;a1+=Kf[k]/mass[t];a2+=fmax(A,0);a3+=fmax(-A,0);}
   else{a0-=L;a1+=Kf[k]/mass[t];a2+=fmax(-A,0);a3+=fmax(A,0);}}
  a[6*t]=a0;a[6*t+1]=a1;a[6*t+2]=a2;a[6*t+3]=a3;}
 double stability=*dt;
 #pragma omp parallel for schedule(static) reduction(min:stability)
 for(int i=0;i<n;i++)if(a[6*i+1]>0)stability=fmin(stability,1/a[6*i+1]);
 double H=fmin(budget,stability);
 if(!(H>0)||!isfinite(H))goto done;
 memset(stats,0,sizeof(*stats));stats->alpha_min=1;stats->trial_min=HUGE_VAL;stats->trial_max=-HUGE_VAL;
 #pragma omp parallel for schedule(static) reduction(|:bad)
 for(int i=0;i<n;i++){
  double cl=c[i]+H*a[6*i]/mass[i];if(!isfinite(cl)||cl< -256*DBL_EPSILON||cl>1+256*DBL_EPSILON){bad=1;continue;}
  double up=mass[i]*fmax(0,1-cl)/H,down=mass[i]*fmax(0,cl)/H;
  a[6*i+4]=a[6*i+2]>0?fmin(1,up/a[6*i+2]):1;
  a[6*i+5]=a[6*i+3]>0?fmin(1,down/a[6*i+3]):1;
 }
 if(bad)goto done;
 {int limited=0;double amin=1;
 #pragma omp parallel for schedule(static) reduction(+:limited) reduction(min:amin)
 for(int k=0;k<nf;k++){
  int i=pair[2*k],j=pair[2*k+1];double A=flux[k].dye-low[k];
  double alpha=A>=0?fmin(a[6*i+4],a[6*j+5]):fmin(a[6*i+5],a[6*j+4]);
  Ff[k]=alpha==1?flux[k].dye:low[k]+alpha*A;
  if(alpha<1)limited++;
  amin=fmin(amin,alpha);
 }
 stats->limited=limited;stats->alpha_min=amin;}
 for(int k=0;k<nf;k++){stats->removed_abs+=fabs(flux[k].dye-Ff[k]);stats->high_abs+=fabs(flux[k].dye);}
 {double tmin=HUGE_VAL,tmax=-HUGE_VAL;
 #pragma omp parallel for schedule(static) reduction(min:tmin) reduction(max:tmax) reduction(|:bad)
 for(int t=0;t<n;t++){double rt=0;
  for(long q=vp_io[t];q<vp_io[t+1];q++){const int k=vp_re_kix[vp_inc[q]>>2];if(k<0)continue;
   if(pair[2*k]==t)rt+=Ff[k];else rt-=Ff[k];}
  rate[t]=rt;
  double trial=c[t]+H*rt/mass[t];tmin=fmin(tmin,trial);tmax=fmax(tmax,trial);
  if(!isfinite(trial)||trial< -256*DBL_EPSILON||trial>1+256*DBL_EPSILON)bad=1;
 }
 stats->trial_min=tmin;stats->trial_max=tmax;}
 if(bad)goto done;
 stats->stability_dt=stability;*dt=H;ok=1;
 done:free(a);free(low);free(Kf);free(Ff);return ok;
}
static int vp_re_scalar(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*a,const double*lambda,const unsigned*period){
 if(!(w->re_diff>0))return 1;
 int n=w->c.n,ne=0,nf=0,ok=0,one_sided=0;double nu=w->re_diff;const int reg=w->cylinder;
 unsigned char*open=reg?calloc((size_t)n,1):NULL;if(reg&&!open)return 0;
 for(int i=0;i<n;i++)ne+=w->mesh.geometry[i].faces;
 double *mem=calloc((size_t)n*21,sizeof(double)),*mass=malloc((size_t)n*sizeof(double));
 GfsMaterialDiffFace*faces=malloc((size_t)ne*sizeof(*faces));
 GfsMaterialDiffFlux*flux=malloc((size_t)ne*sizeof(*flux));int*pair=malloc((size_t)2*ne*sizeof(int));
 if(!mem||!mass||!faces||!flux||!pair)goto done;
 /* 2026-12-02: the cell loops run in parallel; every sum that crosses cells is accumulated afterwards in the
  * serial order (same bits as the serial loops of v161). */
 int bad=0;
 #pragma omp parallel for schedule(static) reduction(|:bad) if(n>vp_par_min())
 for(int i=0;i<n;i++){
  double*b=mem+21*i;mass[i]=s[i].m;b[0]=s[i].v[0];b[1]=s[i].v[1];b[2]=s[i].P*s[i].V/s[i].m;b[3]=w->dye[i];
  if(!isfinite(b[3])||b[3]<-256*DBL_EPSILON||b[3]>1+256*DBL_EPSILON){bad=1;continue;}
  GfsFvGeometry*g=w->mesh.geometry+i;int cb=0;
  if(reg){int op=0;for(int k=0;k<g->faces&&!op;k++){const GfsFvNativeFace*f=g->face+k;op=f->j<0||f->mirror||VP_JA(f->j)<0||VP_JA(f->j)==i;}
   open[i]=(unsigned char)op;if(op)continue;}
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=reg?VP_JA(f->j):f->j;if(j<0||j>=n||j==i||f->mirror){cb=1;break;}
   double x=f->r[0]+w->mesh.geometry[j].centroid[0]-g->centroid[0];
   double y=f->r[1]+w->mesh.geometry[j].centroid[1]-g->centroid[1];
   double d=hypot(x,y),weight=f->area/(d*d*d);
   if(!(d>0)||!isfinite(weight)){cb=1;break;}
   b[4]+=weight*x*x;b[5]+=weight*x*y;b[6]+=weight*y*y;b[17]+=f->area;
  }
  if(cb){bad=1;continue;}
  double det=b[4]*b[6]-b[5]*b[5],xx=b[6]/det,xy=-b[5]/det,yy=b[4]/det;
  if(!(det>64*DBL_EPSILON*b[4]*b[6])){bad=1;continue;}
  b[4]=xx;b[5]=xy;b[6]=yy;
 }
 if(bad)goto done;
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;double*b=mem+21*i;
  if(reg&&open[i])continue;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=reg?VP_JA(f->j):f->j;double*c=mem+21*j;
   double x=f->r[0]+w->mesh.geometry[j].centroid[0]-g->centroid[0];
   double y=f->r[1]+w->mesh.geometry[j].centroid[1]-g->centroid[1],d=hypot(x,y),weight=f->area/(d*d*d);
   double ax=weight*(b[4]*x+b[5]*y),ay=weight*(b[5]*x+b[6]*y);
   b[15]+=2*fabs(ax);b[16]+=2*fabs(ay);
   for(int q=0;q<4;q++){b[7+2*q]+=ax*(c[q]-b[q]);b[8+2*q]+=ay*(c[q]-b[q]);}
  }
 }
 {int*foff=malloc((size_t)(n+1)*sizeof(int)),*koff=malloc((size_t)(n+1)*sizeof(int));
  signed char*rev=malloc((size_t)ne+1);double*sc=malloc((size_t)2*ne*sizeof(double));
  if(!foff||!koff||!rev||!sc){free(foff);free(koff);free(rev);free(sc);goto done;}
  foff[0]=0;for(int i=0;i<n;i++)foff[i+1]=foff[i]+w->mesh.geometry[i].faces;
  int nopen=0;
  #pragma omp parallel for schedule(static) reduction(+:nopen) if(n>vp_par_min())
  for(int i=0;i<n;i++){
   GfsFvGeometry*g=w->mesh.geometry+i;int kept=0;
   for(int k=0;k<g->faces;k++){
    GfsFvNativeFace*f=g->face+k;int j=reg?(open[i]?-1:VP_JA(f->j)):f->j;
    if(reg&&(j<0||open[j])){rev[foff[i]+k]=-1;nopen++;continue;}      /* a face that cannot be closed */
    int reverse=reg?vp_re_reverse_region(w,i,j,f):vp_re_reverse_face(w,s,i,f);
    rev[foff[i]+k]=(i>=j&&reverse)?-1:reverse;if(rev[foff[i]+k]>=0)kept++;
   }
   koff[i+1]=kept;
  }
  ne-=nopen;
  koff[0]=0;for(int i=0;i<n;i++)koff[i+1]+=koff[i];
  nf=koff[n];
  if(nf>ne){free(foff);free(koff);free(rev);free(sc);goto done;}
  #pragma omp parallel for schedule(static) reduction(|:bad) if(n>vp_par_min())
  for(int i=0;i<n;i++){
   GfsFvGeometry*g=w->mesh.geometry+i;double*b=mem+21*i;int q0=koff[i];
   for(int k=0;k<g->faces;k++){
    if(rev[foff[i]+k]<0)continue;
    GfsFvNativeFace*f=g->face+k;int j=reg?VP_JA(f->j):f->j;
    GfsMaterialDiffFace*v=faces+q0;double*c=mem+21*j;
    memset(v,0,sizeof(*v));pair[2*q0]=i;pair[2*q0+1]=j;
    v->area=f->area;v->rho[0]=s[i].m/s[i].V;v->rho[1]=s[j].m/s[j].V;
    for(int d=0;d<2;d++){
     v->n[d]=f->normal[d];v->d[d]=f->r[d]+w->mesh.geometry[j].centroid[d]-g->centroid[d];
     v->ci[d]=f->centroid[d]-g->centroid[d];v->cj[d]=v->ci[d]-v->d[d];
    }
    v->nu=0;v->chi=v->diff=nu;
    for(int q=0;q<4;q++){v->q[0][q]=b[q];v->q[1][q]=c[q];for(int d=0;d<2;d++){v->g[0][q][d]=b[7+2*q+d];v->g[1][q][d]=c[7+2*q+d];}}
    double dn=v->d[0]*v->n[0]+v->d[1]*v->n[1];if(!(dn>0)){bad=1;break;}
    double bx=.5*(b[15]+c[15]),by=.5*(b[16]+c[16]);
    double correction=(2+bx*fabs(v->d[0])+by*fabs(v->d[1]))/dn;
    bx+=fabs(v->n[0])*correction;by+=fabs(v->n[1])*correction;
    double scale=nu*.5*(v->rho[0]+v->rho[1])*v->area*(fabs(v->n[0])*bx+fabs(v->n[1])*by);
    sc[q0]=scale;   /* summed below with the serial expression (same contraction) */
    q0++;
   }
  }
  int*kix=(!bad&&!reg&&vp_inc_ok&&vp_inc_n==n)?malloc((size_t)(foff[n]+1)*sizeof(int)):NULL;
  if(kix){   /* per-cell gather in the serial order of the slots (incidence lists of face_response.inc) */
   #pragma omp parallel for schedule(static)
   for(int i=0;i<n;i++){int q0=koff[i];const GfsFvGeometry*g=w->mesh.geometry+i;
    for(int k=0;k<g->faces;k++)kix[foff[i]+k]=rev[foff[i]+k]<0?-1:q0++;}
   int os=0;
   #pragma omp parallel for schedule(static) reduction(+:os)
   for(int t=0;t<n;t++){double*bt=mem+21*t;
    for(long q=vp_io[t];q<vp_io[t+1];q++){
     const long sl=vp_inc[q]>>2;const int role=(int)(vp_inc[q]&3),i=vp_own[sl],kq=kix[sl];if(kq<0)continue;
     const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-vp_fo[i]);const int rv=rev[sl];const double scale=sc[kq];
     if(role&1){if(!rv){os++;bt[20]+=f->area;}bt[18]+=scale/s[t].m*fmax(1,(w->c.gamma-1)/r[t].entropy_factor);}
     else{if(!rv)bt[20]+=f->area;bt[18]+=scale/s[t].m*fmax(1,(w->c.gamma-1)/r[t].entropy_factor);}
    }}
   one_sided+=os;
   vp_re_kix=kix;
  }else
  if(!bad)for(int i=0;i<n;i++){   /* serial order of the sums */
   GfsFvGeometry*g=w->mesh.geometry+i;double*b=mem+21*i;int q0=koff[i];
   for(int k=0;k<g->faces;k++){
    const int rv=rev[foff[i]+k];if(rv<0)continue;
    GfsFvNativeFace*f=g->face+k;int j=reg?VP_JA(f->j):f->j;double*c=mem+21*j;
    if(!rv){one_sided++;b[20]+=f->area;mem[21*j+20]+=f->area;}
    const double scale=sc[q0++];
    b[18]+=scale/s[i].m*fmax(1,(w->c.gamma-1)/r[i].entropy_factor);
    c[18]+=scale/s[j].m*fmax(1,(w->c.gamma-1)/r[j].entropy_factor);
   }
  }
  free(foff);free(koff);free(rev);free(sc);
  if(bad)goto done;}
 if(2*nf!=ne+one_sided)goto done;
 double missing_relative=0;
 {int badc=-1;
  #pragma omp parallel for schedule(static) reduction(max:missing_relative,badc) if(n>vp_par_min())
  for(int i=0;i<n;i++){
   if(reg&&open[i])continue;
   double*cell=mem+21*i;missing_relative=fmax(missing_relative,cell[20]/cell[17]);
   if(!(cell[17]>0)||cell[20]>4096*DBL_EPSILON*cell[17])badc=badc>i?badc:i;
  }
  if(badc>=0){for(int i=0;i<n;i++){double*cell=mem+21*i;if(reg&&open[i])continue;if(!(cell[17]>0)||cell[20]>4096*DBL_EPSILON*cell[17]){
   fprintf(stderr,"[VAR_RE_NONRECIPROCAL_GEOMETRY] i=%d missing=%.17g perimeter=%.17g\n",i,cell[20],cell[17]);break;}}goto done;}}
 if(one_sided&&getenv("VP_RE_PAIR_DIAGNOSTIC"))fprintf(stderr,"[VAR_RE_SHARED_FACE] one_sided=%d relative=%.17g native_budget=%.17g\n",one_sided,missing_relative,4096*DBL_EPSILON);
 const char*backend=getenv("GFS_MATERIAL_DIFFUSION_BACKEND");
 if(backend&&!strcmp(backend,"c")){int fbad=0;
  #pragma omp parallel for schedule(static) reduction(|:fbad) if(nf>vp_par_min())
  for(int k=0;k<nf;k++)if(!gfs_material_diff_face(faces+k,flux+k))fbad=1;
  if(fbad)goto done;}
 else if(!gfs_material_diff_cuda(nf,faces,flux))goto done;
 double spectral=0;
 for(int i=0;i<n;i++)spectral=fmax(spectral,mem[21*i+18]);
 if(!(spectral>0)||!isfinite(spectral))goto done;
 double physical_dt=1/spectral;
 if(vp_re_kix){
  #pragma omp parallel for schedule(static)
  for(int k=0;k<nf;k++){
   int i=pair[2*k],j=pair[2*k+1];double factor=1;
   if(lambda){int owner=period[i]<period[j]?i:(period[j]<period[i]?j:(i<j?i:j));factor=lambda[owner];}
   flux[k].energy*=factor;flux[k].dye*=factor;faces[k].diff*=factor;
  }
  #pragma omp parallel for schedule(static)
  for(int t=0;t<n;t++)for(long q=vp_io[t];q<vp_io[t+1];q++){
   const int kq=vp_re_kix[vp_inc[q]>>2];if(kq<0)continue;
   if(vp_inc[q]&1)mem[21*t+19]+=flux[kq].energy;else mem[21*t+19]-=flux[kq].energy;
  }
 }else
 for(int k=0;k<nf;k++){
  int i=pair[2*k],j=pair[2*k+1];double factor=1;
  if(lambda){int owner=period[i]<period[j]?i:(period[j]<period[i]?j:(i<j?i:j));factor=lambda[owner];}
  flux[k].energy*=factor;flux[k].dye*=factor;faces[k].diff*=factor;
  mem[21*i+19]+=flux[k].energy;mem[21*j+19]-=flux[k].energy;
 }
 double*concentration=malloc((size_t)n*sizeof(double));if(!concentration)goto done;
 for(int i=0;i<n;i++)concentration[i]=w->dye_origin?w->dye_origin[i]:w->dye[i];
 double validity=lambda?1:physical_dt;GfsDyeFctStats fs;
 static int dser=-1;if(dser<0){const char*e=getenv("GFS_VAR_SERIAL_DYE");dser=e&&!strcmp(e,"1");}      /* =1: the serial routine */
 int bounded=(vp_re_kix&&!dser)?vp_dye_fct_par(n,nf,pair,faces,flux,mass,concentration,lambda?1:w->re_budget,&validity,w->dye_rate,&fs)
  :gfs_material_dye_fct(n,nf,pair,faces,flux,mass,concentration,lambda?1:w->re_budget,&validity,w->dye_rate,&fs);
 free(concentration);
 if(!bounded||(lambda&&validity<1-1e-12))goto done;
 if(!lambda){w->re_dt=fmin(physical_dt,fs.stability_dt);a->dt=fmin(a->dt,w->re_dt);}
 long double thermal=0,dye_mass=0,entropy=0;
 for(int i=0;i<n;i++){
  double Q=mem[21*i+19];r[i].heat+=Q;thermal+=Q;dye_mass+=w->dye_rate[i];
  entropy+=Q/(r[i].entropy_factor*mem[21*i+2]);
 }
 w->re_heat_sum=thermal;w->re_dye_sum=dye_mass;w->re_entropy_rate=entropy;w->re_limited=fs.limited;
 ok=1;
 done:free(open);free(vp_re_kix);vp_re_kix=NULL;free(mem);free(mass);free(faces);free(flux);free(pair);return ok;
}
int gfs_var_pressure_set_dye(GfsVarPressureWorkspace*w,const double*c){
 if(!w||!c||!(w->re_diff>0))return 0;
 for(int i=0;i<w->c.n;i++)if(!isfinite(c[i])||c[i]<-256*DBL_EPSILON||c[i]>1+256*DBL_EPSILON)return 0;
 memcpy(w->dye,c,(size_t)w->c.n*sizeof(double));return 1;
}
int gfs_var_pressure_get_dye(GfsVarPressureWorkspace*w,double*c){
 if(!w||!c||!(w->re_diff>0)||!w->dye)return 0;memcpy(c,w->dye,(size_t)w->c.n*sizeof(double));return 1;
}
int gfs_var_pressure_get_dye_rate(GfsVarPressureWorkspace*w,double*r){
 if(!w||!r||!(w->re_diff>0))return 0;memcpy(r,w->dye_rate,(size_t)w->c.n*sizeof(double));return 1;
}
int gfs_var_pressure_re_metrics(GfsVarPressureWorkspace*w,double*out){
 if(!w||!out)return 0;out[0]=w->re_diff;out[1]=w->re_dt;out[2]=w->re_heat_sum;out[3]=w->re_dye_sum;out[4]=w->re_entropy_rate;out[5]=w->re_limited;return 1;
}

void gfs_var_dye_origin(GfsVarPressureWorkspace*w,const double *origin){w->dye_origin=origin;}
