/* Unilateral clipped power faces give a nonsymmetric J. Preserve J and J^T
 * rather than silently symmetrizing them or using the old SPD CG. */
static void vp_JT(GfsVarPressureWorkspace*w,const double*x,double*y){
 if(!w->box_active){vp_J(w,x,y);return;}
 int n=w->c.n;
#pragma omp parallel for if(n>1024) schedule(static)
 for(int i=0;i<n;i++){
  double v=w->jac_diagonal[i]*x[i];
  for(int k=w->trow[i];k<w->trow[i+1];k++)v-=w->tcoef[k]*x[w->tcol[k]];
  y[i]=v;
 }
}
static void vp_box_matrix(GfsVarPressureWorkspace*w,const double*D,const double*x,double*y,int transpose){
 int n=w->c.n;
#pragma omp parallel for if(n>1024) schedule(static)
 for(int i=0;i<n;i++){
  double v=0;
  if(transpose&&w->box_active){
   v=w->jac_diagonal[i]*x[i];
   for(int k=w->trow[i];k<w->trow[i+1];k++)v-=w->tcoef[k]*x[w->tcol[k]];
  }else for(int k=w->row[i];k<w->row[i+1];k++)v+=w->coefficient[k]*(x[i]-(w->column[k]<0?0:x[w->column[k]]));
  y[i]=x[i]+D[i]*v;
 }
}
static int vp_box_solve(GfsVarPressureWorkspace*w,const double*D,const double*b,double*out,GfsVarPressureAudit*a,int transpose){
 int n=w->c.n;
 if(!w->ns_mem)w->ns_mem=calloc((size_t)n*9,sizeof(double));
 if(!w->ns_mem)return 0;
 double*r=w->ns_mem,*r0=r+n,*p=r0+n,*v=p+n,*s=v+n,*t=s+n,*ph=t+n,*sh=ph+n,*diag=sh+n;
 for(int i=0;i<n;i++){out[i]=p[i]=v[i]=0;r[i]=r0[i]=b[i];diag[i]=1+D[i]*w->jac_diagonal[i];}
 double norm=sqrt(vp_dot(n,b,b));if(norm==0)return 1;
#ifdef GFS_VAR_PRESSURE_CUDA
 if(w->use_gpu){
  int iterations=0;
  if(gfs_vp_box_cuda_solve(&w->box_gpu,n,w->row[n],w->row,w->column,w->coefficient,
    w->trow,w->tcol,w->tcoef,w->geometry_version,D,w->jac_diagonal,b,out,&iterations,transpose)){
   /* Independent original CPU true-residual certificate, both norms. */
   vp_box_matrix(w,D,out,t,transpose);double scale=0,error=0;
   for(int i=0;i<n;i++){r[i]=t[i]-b[i];scale=fmax(scale,fabs(b[i]));error=fmax(error,fabs(r[i]));}
   if(sqrt(vp_dot(n,r,r))<=4e-13*norm&&isfinite(error)&&error<=2e-10*fmax(scale,1e-30)){
    a->cg+=iterations;w->performance.gpu_solves++;return 1;
   }
  }
  w->performance.gpu_fallbacks++;
  for(int i=0;i<n;i++){out[i]=p[i]=v[i]=0;r[i]=r0[i]=b[i];}
 }
#endif
 double rho_old=1,alpha=1,omega=1;
 for(int it=0;it<500;it++){
  double rho=vp_dot(n,r0,r);if(!isfinite(rho)||rho==0)return 0;
  double beta=(rho/rho_old)*(alpha/omega);
#pragma omp parallel for if(n>1024) schedule(static)
  for(int i=0;i<n;i++){p[i]=r[i]+beta*(p[i]-omega*v[i]);ph[i]=p[i]/diag[i];}
  vp_box_matrix(w,D,ph,v,transpose);double den=vp_dot(n,r0,v);if(den==0||!isfinite(den))return 0;
  alpha=rho/den;
#pragma omp parallel for if(n>1024) schedule(static)
  for(int i=0;i<n;i++)s[i]=r[i]-alpha*v[i];
  if(sqrt(vp_dot(n,s,s))<=2e-13*norm){for(int i=0;i<n;i++)out[i]+=alpha*ph[i];goto verify;}
  for(int i=0;i<n;i++)sh[i]=s[i]/diag[i];
  vp_box_matrix(w,D,sh,t,transpose);double tt=vp_dot(n,t,t);if(!(tt>0))return 0;
  omega=vp_dot(n,t,s)/tt;if(omega==0||!isfinite(omega))return 0;
#pragma omp parallel for if(n>1024) schedule(static)
  for(int i=0;i<n;i++){out[i]+=alpha*ph[i]+omega*sh[i];r[i]=s[i]-omega*t[i];}
  a->cg++;rho_old=rho;
  if(sqrt(vp_dot(n,r,r))<=2e-13*norm)goto verify;
 }
 return 0;
 verify:
 vp_box_matrix(w,D,out,t,transpose);
 double scale=0,error=0;
 for(int i=0;i<n;i++){r[i]=t[i]-b[i];scale=fmax(scale,fabs(b[i]));error=fmax(error,fabs(r[i]));}
 return sqrt(vp_dot(n,r,r))<=4e-13*norm&&isfinite(error)&&error<=2e-10*fmax(scale,1e-30);
}
static void vp_box_transpose(GfsVarPressureWorkspace*w){
 if(!w->box_active)return;
 int n=w->c.n,ne=w->row[n];
 w->trow=fv_memory(w->trow,(n+1)*sizeof(int));memset(w->trow,0,(n+1)*sizeof(int));
 w->tcol=fv_memory(w->tcol,ne*sizeof(int));w->tcoef=fv_memory(w->tcoef,ne*sizeof(double));
 for(int i=0;i<n;i++)for(int k=w->row[i];k<w->row[i+1];k++){
  int j=w->column[k];if(j>=0&&j!=i)w->trow[j+1]++;
 }
 for(int i=0;i<n;i++)w->trow[i+1]+=w->trow[i];
 int*next=malloc(n*sizeof(int));memcpy(next,w->trow,n*sizeof(int));
 for(int i=0;i<n;i++)for(int k=w->row[i];k<w->row[i+1];k++){
  int j=w->column[k];if(j>=0&&j!=i){int z=next[j]++;w->tcol[z]=i;w->tcoef[z]=w->coefficient[k];}
 }
 free(next);
}
