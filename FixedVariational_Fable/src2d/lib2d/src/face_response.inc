/* Dynamic single-mesh cylinder operator. Work of the reconstructed one-sided
 * pressure is paired with its transpose on q and on W; the pressure profile
 * is frozen only while taking this virtual-velocity transpose. */
typedef struct {
 double contact_force[2]; double gradp[2], inv[3], gradv[2][2], cov_work, impedance_diag;
 double plow,phigh; /* neighbour pressure range of the Barth-Jespersen limiter */
 long double drive; /* signed one-sided pressure powers cancel across shared faces */
 double cap_motion,raw_motion,mobility,cap_dual,motion_dual[2][2],tie_limit;
 int selected;
 int quad; double qsens[2][5];   /* GFS_VAR_GRAD_QUAD: first two rows of the inverse 5x5 normal matrix of the quadratic fit */
} FaceShapeCell;
/* GFS_VAR_GRAD_QUAD=1 (TEST 2026-11-30, frozen-state audit): the velocity gradient of every cell is the linear part of a
 * weighted least-squares QUADRATIC fit, q = (x, y, x^2/2, xy, y^2/2), same face weights; the curvature of the
 * velocity field no longer biases the gradient. Cells with fewer than 5 neighbours or a singular matrix keep the
 * linear fit. The sensitivity of the gradient to a neighbour (for every transpose) is qsens . (w q). */
static int vp_grad_quad(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_GRAD_QUAD");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_WALL_FIT=1 (2026-12-07, default off; toy runs/toy_collide: the reflecting wall did not behave as real mirror
 * particles): the least-squares velocity gradient of a cell also takes its own mirror image across a wall face (j < 0,
 * offset f->r, image velocity v - 2 (v.n) n), as the wall viscosity already does. Without it the reconstruction of a wall
 * cell does not know that the fluid stops at the wall, and the kinematic weight rates of its faces are those of a free
 * stream. The dependence of the image on the cell velocity is transposed in kinetic_transpose.inc (power identity). */
static int vp_wall_fit(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WALL_FIT");v=e?atoi(e):0;if(v<0||v>2)v=0;}return v;}      /* 2 (TEST): also the pressure-gradient fit takes the image (same pressure; only without a uniform field) */
static void vp_grad_sens(const FaceShapeCell*c,const double*r,double wt,double t[2]){
 if(c->quad){const double q[5]={r[0],r[1],.5*r[0]*r[0],r[0]*r[1],.5*r[1]*r[1]};
  for(int a=0;a<2;a++){double v=0;for(int k=0;k<5;k++)v+=c->qsens[a][k]*q[k];t[a]=wt*v;}return;}
 t[0]=wt*(c->inv[0]*r[0]+c->inv[1]*r[1]);t[1]=wt*(c->inv[1]*r[0]+c->inv[2]*r[1]);
}
static int vp_inv5(double A[5][5],double B[5][5]){      /* Gauss-Jordan with partial pivoting; 0 if singular */
 double M[5][10];for(int i=0;i<5;i++)for(int j=0;j<10;j++)M[i][j]=j<5?A[i][j]:(j-5==i);
 double scale=0;for(int i=0;i<5;i++)scale=fmax(scale,fabs(A[i][i]));
 for(int c=0;c<5;c++){int p=c;for(int r=c+1;r<5;r++)if(fabs(M[r][c])>fabs(M[p][c]))p=r;
  if(!(fabs(M[p][c])>1e-13*scale))return 0;
  if(p!=c)for(int j=0;j<10;j++){double tmp=M[c][j];M[c][j]=M[p][j];M[p][j]=tmp;}
  const double pv=M[c][c];for(int j=0;j<10;j++)M[c][j]/=pv;
  for(int r=0;r<5;r++)if(r!=c){const double fct=M[r][c];if(fct!=0)for(int j=0;j<10;j++)M[r][j]-=fct*M[c][j];}}
 for(int i=0;i<5;i++)for(int j=0;j<5;j++)B[i][j]=M[i][j+5];return 1;
}

static int face_inverse(const double m[3], double inv[3]){
 double trace=m[0]+m[2],det=m[0]*m[2]-m[1]*m[1];
 if(!(det>64*DBL_EPSILON*trace*trace)){memset(inv,0,3*sizeof(double));return 0;}
 inv[0]=m[2]/det;inv[1]=-m[1]/det;inv[2]=m[0]/det;return 1;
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
/* The two owners of a face reconstruct two face pressures; their difference J multiplies the
 * variational lever (A/d)(c-x) in the generator force and drives the weights. Any pair-symmetric
 * weight theta in [0,1] on J keeps momentum and energy exact (pface_i -> pface_i-(1-theta)J/2: the
 * work identity holds for every one-sided dp). GFS_VAR_JUMP_X (generator force) and GFS_VAR_JUMP_W
 * (weight drive): "1" = full jump (default), "0" = single face pressure, "c" = the compression
 * fraction of the pair, the same switch as the pair viscosity: the jump acts where the pair is
 * being compressed (shocks) and not in shear or rotation. Same law in 1D/2D/3D. */
static int vp_jump_mode(int weight){static int m[2]={-1,-1};
 if(m[weight]<0){const char*e=getenv(weight?"GFS_VAR_JUMP_W":"GFS_VAR_JUMP_X");
  m[weight]=!e?1:(!strcmp(e,"0")||!strcmp(e,"p"))?0:(!strcmp(e,"c")||!strcmp(e,"cp"))?2:1;}
 return m[weight];}
/* GFS_VAR_JUMP_X="p" / "cp": the part of the jump not kept in the generator force is replaced by the
 * face impedance pressure p'=(z_i+z_j)*slip of the weight motion instead of zero (fraction.inc).
 * The jump force on i is (A/d)(c-x_mid)*J and the reaction of the weight motion is -(A/d)(c-x_mid)*p',
 * x_mid the pair midpoint: n weights cannot make p'=J on every face, and the uncancelled off-centre
 * lever (A/d)(c-x_mid)(J-p') is the cell-scale force noise on a sheared mesh. With J -> p' the two
 * cancel face by face and the generator force is -sum A (pbar-P_i) n, pbar the mean one-sided face
 * pressure. "cp" keeps the compression fraction of the variational lever (shocks). */
static int vp_jump_complement(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_JUMP_X");v=e&&(!strcmp(e,"p")||!strcmp(e,"cp"));}return v;}
static double face_jump_weight(GfsVarPressureWorkspace*w,int i,const GfsFvNativeFace*f,int mode){
 if(mode!=2)return mode;
 const double(*a)[3]=w->velocity_gradient[i],(*b)[3]=w->velocity_gradient[f->j];
 const double fr=vp_av_strain_switch()?gfs_variational_compression_fraction(a[0][0]+a[1][1],vp_shape_rate(a),b[0][0]+b[1][1],vp_shape_rate(b))
                                      :gfs_variational_compression_fraction(a[0][0]+a[1][1],a[1][0]-a[0][1],b[0][0]+b[1][1],b[1][0]-b[0][1]);
 return fmin(1.,fmax(0.,fr));
}
/* GFS_VAR_FACE_PRESSURE_MNM=1 (user's proposal 2026-11-26; the M(n,m) face average of the original
 * Exam/exam.c): one face pressure shared by both owners, a weighted sum of the two owners and the two
 * cells at the ends of the face,
 *   p_f = P_i + wfrac (P_j - P_i) + (OoA/3) (P_k+ + P_k- - P_i - P_j),  wfrac = 1/2 + (W_i - W_j)/(2 d^2),
 * with OoA = GFS_VAR_MNM_OOA (default 1/3, the "Order of Accuracy" of the parameter files). The faces
 * of a cell are stored in cyclic order, so k+- are the neighbours of the adjacent faces. The generator
 * force is then -sum A (p_f - P_i) n (no jump lever); energy closes by the covariant work as for any
 * one-sided dp. =1: generator force only (the weight drive keeps the reconstructed jump); =2: weight
 * drive too (weights purely kinematic). GFS_VAR_MNM_WFRAC=h uses wfrac = 1/2. */
static int vp_mnm_mode(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_FACE_PRESSURE_MNM");v=e?atoi(e):0;}return v;}
static int face_dp_mnm(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,int i,const GfsFvGeometry*g,
 const GfsFvNativeFace*f,double*dp){
 static double ooa=-1;static int half=-1;
 if(ooa<0){const char*e=getenv("GFS_VAR_MNM_OOA");ooa=e?atof(e):1./3;const char*h=getenv("GFS_VAR_MNM_WFRAC");half=h&&!strcmp(h,"h");}
 const int n=w->c.n,j=f->j,k=(int)(f-g->face);
 if(j<0||j>=n||f->mirror||g->faces<3)return 0;
 const GfsFvNativeFace*fp=g->face+(k+1)%g->faces,*fm=g->face+(k+g->faces-1)%g->faces;
 if(fp->j<0||fp->j>=n||fm->j<0||fm->j>=n||fp->j==j||fm->j==j)return 0;
 const double wfrac=half?.5:.5+.5*(s[i].W-s[j].W)/(f->distance*f->distance);
 *dp=wfrac*(s[j].P-s[i].P)+ooa/3*(s[fp->j].P+s[fm->j].P-s[i].P-s[j].P);
 return 1;
}
static double face_dp_side(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,const FaceShapeCell*c,int i,
 const GfsFvGeometry*g,const GfsFvNativeFace*f,int mode){
 const double dp=face_dp(g,f,c+i);const int j=f->j;
 if(mode==1||j<0||j>=w->c.n||f->mirror)return dp;
 double other=0;
 for(int t=0;t<2;t++)other+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
 return dp-.5*(1-face_jump_weight(w,i,f,mode))*((s[i].P+dp)-(s[j].P+other));
}
/* Pair-symmetric M(n,m) face pressure (mean of the two owners' stencils, identical unless degenerate). */
static int face_mnm_common(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,int i,const GfsFvGeometry*g,
 const GfsFvNativeFace*f,double*pf){
 const int n=w->c.n,j=f->j;double qi,qj;
 if(j<0||j>=n||f->mirror)return 0;
 const GfsFvGeometry*gj=w->mesh.geometry+j;const GfsFvNativeFace*fj=NULL;
 for(int q=0;q<gj->faces;q++)if(gj->face[q].j==i&&!gj->face[q].mirror){fj=gj->face+q;break;}
 if(!fj||!face_dp_mnm(w,s,i,g,f,&qi)||!face_dp_mnm(w,s,j,gj,fj,&qj))return 0;
 *pf=.5*((s[i].P+qi)+(s[j].P+qj));return 1;
}
/* One-sided face pressure excess of cell i under GFS_VAR_FACE_PRESSURE_MNM (part 0: generator force
 * and its covariant work, part 1: weight work and weight drive). Returns 0 where the production
 * value stays.
 *  1: p_f in the generator force only (weights keep the reconstructed jump J; its lever is dropped).
 *  2: p_f everywhere, no jump: weights purely kinematic.
 *  3: the MEAN face pressure is p_f and the jump stays: side_i = p_f + J/2, side_j = p_f - J/2 with J
 *     the jump of the two limited reconstructions. Lever, weight drive and slip heat as in production.
 *  4: 3 with each side value kept inside the neighbour range of its own cell (the bound of the
 *     limiter); the jump is then the difference of the bounded side values. */
static int face_dp_mnm_side(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,const FaceShapeCell*c,int i,
 const GfsFvGeometry*g,const GfsFvNativeFace*f,int part,double*dp){
 const int mode=vp_mnm_mode();double pf;
 if(!mode||(mode==1&&part)||!face_mnm_common(w,s,i,g,f,&pf))return 0;
 double side=pf;
 if(mode>=3){
  side+=face_dp(g,f,c+i)-face_dp_side(w,s,c,i,g,f,0);
  if(mode==4)side=fmin(c[i].phigh,fmax(c[i].plow,side));
 }
 *dp=side-s[i].P;return 1;
}
/* Cells whose state is prescribed by the runner (analytic orbit / static padding) do not limit the step:
 * their own bounds are skipped; every face of an evolved cell, including those shared with them, still counts. */
static double *vp_strain=NULL;static int vp_strain_n=0;
/* Deviatoric strain rate of every cell at the last evaluation (0 if not available). */
int gfs_var_strain_rate(const GfsVarPressureWorkspace*w,double*out){
 if(!w||!out)return 0;
 if(vp_strain_n<w->c.n){free(vp_strain);vp_strain=calloc((size_t)w->c.n,sizeof(double));vp_strain_n=vp_strain?w->c.n:0;return 0;}
 memcpy(out,vp_strain,(size_t)w->c.n*sizeof(double));return 1;
}
static const unsigned char *vp_bound_skip=NULL;
void gfs_var_bound_mask(const unsigned char *skip){vp_bound_skip=skip;}
/* GFS_VAR_BIN_DIAG=<step cap> (2026-11-27): DIAGNOSTIC of block time steps, no effect on the evolution. Every step
 * bound is also kept per cell; cells are put in power-of-two bins of the base step h0 = min(cap, smallest bound)
 * with the neighbour limit |b_i - b_j| <= 1, and the reduction in cell updates is reported for kicks of the due
 * cells only (ideal), for due cells + 1 ring (force stencil) and + 8 rings (stencil of 8 weight sweeps). */
static double *vp_cell_dt=NULL;static int vp_cell_dt_n=0;
/* the signal part of the bound of each cell: cfl x (cell size) / (signal speed). In a step H a signal from the cell
 * crosses cfl x H / (this) cells: the reach of a cell that needs finer steps (local ticks). */
static double *vp_cell_sig=NULL;
#define VP_SIG(X) do{if(vp_cell_sig){const double vp_sig_x=(X);if(vp_sig_x<vp_cell_sig[i])vp_cell_sig[i]=vp_sig_x;}}while(0)
static double vp_bin_cap(void){static double v=-1;if(v<0){const char*e=getenv("GFS_VAR_BIN_DIAG");v=e?strtod(e,NULL):0;}return v;}
static int vp_cell_dt_on(void){static int v=-1;if(v<0)v=(getenv("GFS_VAR_BIN_DIAG")||getenv("GFS_VAR_BLOCK_KDK"))?1:0;return v;}
#define VP_DT(X) do{if(!(vp_bound_skip&&vp_bound_skip[i])){const double vp_dt_x=(X);a->dt=fmin(a->dt,vp_dt_x);if(vp_cell_dt)vp_cell_dt[i]=fmin(vp_cell_dt[i],vp_dt_x);}}while(0)
static void vp_bin_diag(const GfsVarPressureWorkspace*w,const GfsVarPressureAudit*a){
 /* levels anchored at the cap: cell step = cap / 2^L, L = smallest level with cap/2^L <= local bound */
 static long calls=0;static int every=-1;
 if(every<0){const char*e=getenv("GFS_VAR_BIN_DIAG_EVERY");every=e?atoi(e):100;if(every<1)every=1;}
 if(calls++%every)return;
 const int n=w->c.n;const double cap=vp_bin_cap(),h0=fmin(cap,a->dt);
 int *b=malloc((size_t)n*sizeof(int)),*t=malloc((size_t)n*sizeof(int));if(!b||!t){free(b);free(t);return;}
 int cells=0,top=0;long raw[21]={0};
 for(int i=0;i<n;i++){
  if(vp_bound_skip&&vp_bound_skip[i]){b[i]=0;continue;}
  int k=0;while(k<20&&cap/(double)(1<<k)>vp_cell_dt[i])k++;
  b[i]=k;raw[k]++;cells++;if(k>top)top=k;
 }
 for(int pass=0,changed=1;changed&&pass<64;pass++){changed=0;
  for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j<0||j>=n)continue;if(b[i]<b[j]-1){b[i]=b[j]-1;changed=1;}}}}
 long lim[21]={0};double own=0;
 for(int i=0;i<n;i++){if(vp_bound_skip&&vp_bound_skip[i])continue;lim[b[i]]++;own+=(double)(1<<b[i]);}
 double ring[9]={0};
 for(int r=1;r<=8;r++){
  for(int i=0;i<n;i++){int m=b[i];const GfsFvGeometry*g=w->mesh.geometry+i;for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j>=0&&j<n&&b[j]>m)m=b[j];}t[i]=m;}
  for(int i=0;i<n;i++){b[i]=t[i];if(!(vp_bound_skip&&vp_bound_skip[i]))ring[r]+=(double)(1<<b[i]);}
 }
 fprintf(stderr,"[BIN2D] cap=%.4g smallest_bound=%.4g cells=%d top_level=%d raw:",cap,a->dt,cells,top);
 for(int k=0;k<=top;k++)fprintf(stderr," %ld",raw[k]);
 fprintf(stderr," | neighbour-limited:");
 for(int k=0;k<=top;k++)fprintf(stderr," %ld",lim[k]);
 const double now=(double)cells*cap/h0;   /* cell updates per cap interval with the present global step */
 fprintf(stderr," | cell updates per cap interval / cells: global=%.3f block own=%.4f +1ring=%.4f +8rings=%.4f | gain over the global step: x%.2f x%.2f x%.2f\n",
  now/cells,own/cells,ring[1]/cells,ring[8]/cells,now/own,now/ring[1],now/ring[8]);
 free(b);free(t);
}
/* step bound of every cell at the last evaluation (block time steps) */
int gfs_var_cell_bounds(const GfsVarPressureWorkspace*w,double*out){
 if(!w||!out||!vp_cell_dt||vp_cell_dt_n<w->c.n)return 0;
 memcpy(out,vp_cell_dt,(size_t)w->c.n*sizeof(double));return 1;
}
/* the per-cell bounds are one process-wide scratch array: a caller that evaluates a patch workspace in between puts
 * the bounds of the whole mesh back with this */
int gfs_var_cell_signal(const GfsVarPressureWorkspace*w,double*out){
 if(!w||!out||!vp_cell_sig||vp_cell_dt_n<w->c.n)return 0;
 memcpy(out,vp_cell_sig,(size_t)w->c.n*sizeof(double));return 1;
}
int gfs_var_cell_bounds_set(const GfsVarPressureWorkspace*w,const double*in){
 if(!w||!in||!vp_cell_dt||vp_cell_dt_n<w->c.n)return 0;
 memcpy(vp_cell_dt,in,(size_t)w->c.n*sizeof(double));return 1;
}
/* levels of block time steps (step = H/2^level): a cell is at most one level coarser than a face neighbour */
int gfs_var_level_limit(const GfsVarPressureWorkspace*w,int*level){
 if(!w||!level)return 0;
 const int n=w->c.n;
 /* level_i = max_j (level_j - graph distance): the least fixed point above the input, reached by any sweep order.
  * 2026-12-02: Jacobi sweeps in parallel (the serial Gauss-Seidel sweeps of v161 reach the same integers). */
 int*next=malloc((size_t)(n>0?n:1)*sizeof(int));
 if(w->adj_off){      /* imported face lists (vp_import.inc): the same fixed point */
  if(!next)return 0;
  for(int pass=0,changed=1;changed&&pass<4096;pass++){changed=0;
   #pragma omp parallel for schedule(static) reduction(|:changed) if(n>vp_par_min())
   for(int i=0;i<n;i++){int l=level[i];
    for(long q=w->adj_off[i];q<w->adj_off[i+1];q++){const int j=w->adj_j[q];if(j<0||j>=n)continue;if(l<level[j]-1)l=level[j]-1;}
    next[i]=l;if(l!=level[i])changed=1;}
   memcpy(level,next,(size_t)n*sizeof(int));
  }
  free(next);return 1;
 }
 if(!next){
  for(int pass=0,changed=1;changed&&pass<64;pass++){changed=0;
   for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j<0||j>=n)continue;if(level[i]<level[j]-1){level[i]=level[j]-1;changed=1;}}}}
  return 1;
 }
 for(int pass=0,changed=1;changed&&pass<4096;pass++){changed=0;
  #pragma omp parallel for schedule(static) reduction(|:changed) if(n>vp_par_min())
  for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;int l=level[i];
   for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j<0||j>=n)continue;if(l<level[j]-1)l=level[j]-1;}
   next[i]=l;if(l!=level[i])changed=1;}
  memcpy(level,next,(size_t)n*sizeof(int));
 }
 free(next);
 return 1;
}
/* GFS_VAR_VOLUME_MATERIAL_SLIP=1 (2026-11-27): the material volume of a cell also takes the acoustic contact
 * speed of its faces, A (P_i - P_j)/(z_i + z_j) with the jump of the two linear pressure reconstructions (the
 * same jump that loads the weights): the speed a weight graph realises only in part (differences of cell values).
 * Antisymmetric per face, so the total volume is unchanged. */
static double *vp_slipflux=NULL;static int vp_slipflux_n=0;
static int vp_material_slip(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_VOLUME_MATERIAL_SLIP");v=e&&!strcmp(e,"1");}return v;}
/* Weight of a face in the least-squares velocity gradient of the kinematic trace (any positive weight is exact for a
 * linear field). A/d^2 gives a close pair a 1/d leverage on the gradient of both cells, and the transpose returns it
 * as a pair force ~1/d (inviscid KH, t=1.40: 3e3 against a smooth acceleration of 2). GFS_VAR_KIN_FIT_EXP=p: A/d^p;
 * default p = 1 (A/d, adopted 2026-11-28: the Green-Gauss weight, bounded leverage), 2 = the earlier A/d^2. */
static double vp_kin_fit_weight(double area,double distance){static int p=-1;if(p<0){const char*e=getenv("GFS_VAR_KIN_FIT_EXP");p=e?atoi(e):1;}
 return p==2?area/(distance*distance):p==1?area/distance:area;}
static int face_shapes(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,FaceShapeCell *cell){
 int rank_loss=0,n=w->c.n;
#pragma omp parallel for schedule(static) reduction(+:rank_loss) if(n>1024)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=cell+i;
  double mp[3]={0},rp[2]={0},invp[3];
  double low=s[i].P,high=s[i].P;
  double mv[3]={0},rhs_velocity[2][2]={{0}};
  double M5[5][5]={{0}},R5[2][5]={{0}};int nq=0;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;int j=f->j;
   if(j<0){
    if(vp_wall_fit()&&f->distance>0){
     const double x=f->r[0],y=f->r[1],wv=vp_kin_fit_weight(f->area,f->distance),vn=s[i].v[0]*f->normal[0]+s[i].v[1]*f->normal[1];
     face_outer(mv,x,y,wv);
     for(int axis=0;axis<2;axis++){const double jump=-2*vn*f->normal[axis];rhs_velocity[axis][0]+=wv*x*jump;rhs_velocity[axis][1]+=wv*y*jump;}
     if(vp_grad_quad()){const double q[5]={x,y,.5*x*x,x*y,.5*y*y};nq++;
      for(int a=0;a<5;a++){for(int b=0;b<5;b++)M5[a][b]+=wv*q[a]*q[b];for(int axis=0;axis<2;axis++)R5[axis][a]+=wv*q[a]*(-2*vn*f->normal[axis]);}}
     if(vp_wall_fit()==2&&w->c.gravity[0]==0&&w->c.gravity[1]==0){
      const double cn=g->centroid[0]*f->normal[0]+g->centroid[1]*f->normal[1];
      const double xx=x-2*cn*f->normal[0],yy=y-2*cn*f->normal[1],dc2=xx*xx+yy*yy;      /* r - c_i + R c_i */
      if(dc2>0)face_outer(mp,xx,yy,f->area/dc2);}
    }
    continue;}
   const GfsVarPressureState*sj=vp_cyl_state(w,s,j);
   double x=f->r[0],y=f->r[1],ap=f->area;
   double velocity_weight=vp_kin_fit_weight(ap,f->distance);
   face_outer(mv,x,y,velocity_weight);
   for(int axis=0;axis<2;axis++){
    double jump=vp_sign(f->mirror,axis)*sj->v[axis]-s[i].v[axis];
    rhs_velocity[axis][0]+=velocity_weight*x*jump;
    rhs_velocity[axis][1]+=velocity_weight*y*jump;
   }
   if(vp_grad_quad()){const double q[5]={x,y,.5*x*x,x*y,.5*y*y};nq++;
    for(int a=0;a<5;a++){for(int b=0;b<5;b++)M5[a][b]+=velocity_weight*q[a]*q[b];
     for(int axis=0;axis<2;axis++)R5[axis][a]+=velocity_weight*q[a]*(vp_sign(f->mirror,axis)*sj->v[axis]-s[i].v[axis]);}}
   double xx=x-g->centroid[0],yy=y-g->centroid[1];
   if(j<n){xx+=vp_sign(f->mirror,0)*w->mesh.geometry[j].centroid[0];yy+=vp_sign(f->mirror,1)*w->mesh.geometry[j].centroid[1];}
   double dc2=xx*xx+yy*yy;
   if(dc2>0){
    double wt=ap/dc2;face_outer(mp,xx,yy,wt);
    rp[0]+=wt*xx*(sj->P-s[i].P);rp[1]+=wt*yy*(sj->P-s[i].P);
   }
   low=fmin(low,sj->P);high=fmax(high,sj->P);
  }
  if(!face_inverse(mv,c->inv))rank_loss++;
  for(int axis=0;axis<2;axis++){
   face_apply(c->inv,rhs_velocity[axis][0],rhs_velocity[axis][1],c->gradv[axis]);
  }
  c->quad=0;
  if(vp_grad_quad()&&nq>=5){double B[5][5];
   if(vp_inv5(M5,B)){c->quad=1;for(int a=0;a<2;a++)for(int k=0;k<5;k++)c->qsens[a][k]=B[a][k];
    for(int axis=0;axis<2;axis++)for(int a=0;a<2;a++){double v=0;for(int k=0;k<5;k++)v+=B[a][k]*R5[axis][k];c->gradv[axis][a]=v;}}}
  /* GFS_VAR_EXACT_GRAD=1 / 2 (DIAGNOSTIC of the frozen-state audit only): replace the fitted velocity gradient by the
   * analytic one of the Gresho vortex centred at (0.5,0.5) / of the Noh inflow v = -r_hat centred at (1,1) */
  {static int eg=-1;if(eg<0){const char*e=getenv("GFS_VAR_EXACT_GRAD");eg=e?atoi(e):0;}
   if(eg){const double cx=eg==1?.5:1.,X=s[i].x[0]-cx,Y=s[i].x[1]-cx,r=hypot(X,Y);
    if(r>0){
     if(eg==1){double f=0,fp=0;if(r<.2){f=5;fp=0;}else if(r<.4){f=2/r-5;fp=-2/(r*r);}
      c->gradv[0][0]=-Y*fp*X/r;c->gradv[0][1]=-f-Y*fp*Y/r;c->gradv[1][0]=f+X*fp*X/r;c->gradv[1][1]=X*fp*Y/r;}
     else{const double q[2]={X,Y};for(int a=0;a<2;a++)for(int b=0;b<2;b++)c->gradv[a][b]=-((a==b)-q[a]*q[b]/(r*r))/r;}
    }}}
  /* deviatoric strain rate of the fitted velocity gradient (principal value), for gfs_var_strain_rate */
  if(vp_strain&&vp_strain_n>=n){const double a=.5*(c->gradv[0][0]-c->gradv[1][1]),b=.5*(c->gradv[0][1]+c->gradv[1][0]);vp_strain[i]=sqrt(a*a+b*b);}
  if(!face_inverse(mp,invp))rank_loss++;
  face_apply(invp,rp[0],rp[1],c->gradp);
  double limiter=1;
  /* The range [low, high] comes from the real neighbours. At a rigid wall the pressure obeys dP/dn = rho g.n, so the
   * wall-facet pressure P_i + rho_i g.(c_wall - c_i) is a legitimate value of the field and belongs to the range.
   * Without it a wall-row cell of a stratified column is the extremum of its neighbours and its whole gradient was
   * limited to zero (no wall-facet force, half the weight unsupported; RT 2026-11-27/28). No effect without a uniform
   * field. GFS_VAR_GRADP_WALL_LIMIT=1 restores the old range. */
  static int wall_limit=-1;if(wall_limit<0){const char*e=getenv("GFS_VAR_GRADP_WALL_LIMIT");wall_limit=e&&!strcmp(e,"1");}
  if(!wall_limit&&(w->c.gravity[0]!=0||w->c.gravity[1]!=0))for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;
   if(!(f->j<0||(f->mirror&&f->j==i)))continue;
   double pw=s[i].P;
   for(int d=0;d<2;d++)pw+=s[i].m/s[i].V*w->c.gravity[d]*(f->centroid[d]-g->centroid[d]);
   low=fmin(low,pw);high=fmax(high,pw);
  }
  for(int k=0;k<g->faces;k++){
   double dp=face_dp(g,g->face+k,c);
   if(dp>0)limiter=fmin(limiter,(high-s[i].P)/dp);
   if(dp<0)limiter=fmin(limiter,(low-s[i].P)/dp);
  }
  {static int diag=-1,shown=0;if(diag<0)diag=getenv("GFS_VAR_GRADP_LIMIT_DIAG")!=NULL;
   if(diag&&shown<4&&limiter<.5){shown++;fprintf(stderr,"[GRADP_LIMIT] cell %d at (%.5f,%.5f) P=%.8f low=%.8f high=%.8f limiter=%.3g gradp=(%.4g,%.4g)\n",i,s[i].x[0],s[i].x[1],s[i].P,low,high,limiter,c->gradp[0],c->gradp[1]);
    for(int k=0;k<g->faces;k++)fprintf(stderr,"   face %d j=%d mirror=%d dp=%.6g centroid=(%.5f,%.5f) r=(%.5f,%.5f)\n",k,g->face[k].j,g->face[k].mirror,face_dp(g,g->face+k,c),g->face[k].centroid[0],g->face[k].centroid[1],g->face[k].r[0],g->face[k].r[1]);}}
  /* GFS_VAR_GRADP_NO_LIMIT=1: DIAGNOSTIC, unlimited pressure gradient. */
  {static int nolimit=-1;if(nolimit<0){const char*e=getenv("GFS_VAR_GRADP_NO_LIMIT");nolimit=e&&!strcmp(e,"1");}if(nolimit)limiter=1;}
  c->gradp[0]*=limiter;c->gradp[1]*=limiter;c->plow=low;c->phigh=high;
 }
 /* GFS_VAR_GRAD_DEFER=1 (DIAGNOSTIC, frozen-state audit; no transpose): deferred curvature correction of the linear
  * fit. H_i = least-squares fit of the neighbour gradient differences (G_j - G_i) = H r (same weights, symmetrised);
  * the quadratic part 1/2 r.H.r of every neighbour difference is removed from the fit: G_i -= M^-1 sum w (1/2 r.H r) r */
 {static int defer=-1;if(defer<0){const char*e=getenv("GFS_VAR_GRAD_DEFER");defer=e&&!strcmp(e,"1");}
  if(defer){double (*H)[2][2][2]=malloc((size_t)n*sizeof(*H));
   if(H){
    for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;const FaceShapeCell*c=cell+i;
     for(int a=0;a<2;a++){double rh[2][2]={{0}};
      for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;int j=f->j;if(j<0||j>=n)continue;
       const double wt=vp_kin_fit_weight(f->area,f->distance);
       for(int b=0;b<2;b++){const double dg=vp_sign(f->mirror,a)*vp_sign(f->mirror,b)*cell[j].gradv[a][b]-c->gradv[a][b];rh[b][0]+=wt*f->r[0]*dg;rh[b][1]+=wt*f->r[1]*dg;}}
      for(int b=0;b<2;b++)face_apply(c->inv,rh[b][0],rh[b][1],H[i][a][b]);
      const double sym=.5*(H[i][a][0][1]+H[i][a][1][0]);H[i][a][0][1]=H[i][a][1][0]=sym;}}
    for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=cell+i;
     for(int a=0;a<2;a++){double q[2]={0,0};
      for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;int j=f->j;if(j<0||j>=n)continue;
       const double wt=vp_kin_fit_weight(f->area,f->distance),x=f->r[0],y=f->r[1];
       const double quad=.5*(H[i][a][0][0]*x*x+2*H[i][a][0][1]*x*y+H[i][a][1][1]*y*y);q[0]+=wt*x*quad;q[1]+=wt*y*quad;}
      double dgv[2];face_apply(c->inv,q[0],q[1],dgv);c->gradv[a][0]-=dgv[0];c->gradv[a][1]-=dgv[1];}}
    free(H);}}}
 return rank_loss;
}
/* Passive diagnostic, one private buffer per calling thread. */
static _Thread_local double (*pair_ledger)[12];
void gfs_var_pair_ledger(double *out){pair_ledger=(double(*)[12])out;}
/* Pair viscosity pressure of every face of the current evaluation (cell offset + face index), kept
 * for the weight equation: the total face pressure p* = pbar + q sets the wave impedances there
 * (GFS_VAR_WEIGHT_SHOCK_IMPEDANCE). Filled by the serial force loop before the weight solve. */
static double *vp_faceq=NULL;static long *vp_faceq_off=NULL;static long vp_faceq_cap=0;static int vp_faceq_n=0;
static double *vp_facedelta=NULL;
static int vp_shock_impedance(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WEIGHT_SHOCK_IMPEDANCE");v=e?atoi(e):0;}return v;}
/* Lagrangian mass flux of the wave that the face pressure p* drives into a state of pressure p,
 * in units of the acoustic rho*c (exact Riemann solution of an ideal gas): shock for p* > p,
 * rarefaction for p* < p, 1 at p* = p. */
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
/* 2026-12-02: incidence of the face slots (slot = vp_fo[i] + k for face k of cell i). For every cell t, vp_inc lists the
 * slots that write into t, in ascending slot order = the order of the serial loops over (i, k): its own faces (role 1),
 * the face of the neighbour that points back at t (role 2), a face to its own image (role 3). Built at the start of each
 * evaluation; vp_inc_ok = 0 when a face has no unique reverse face (then the serial replays are used). */
static long *vp_fo=NULL,*vp_io=NULL,*vp_inc=NULL;static int *vp_own=NULL;static int vp_fo_n=0;static long vp_inc_cap=0;static int vp_inc_ok=0,vp_has_ext=0,vp_has_wall=0,vp_inc_n=0;static const GfsFvGeometry*vp_inc_geom=NULL;
static int vp_incidence(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){
 const int n=w->c.n;vp_inc_ok=0;
 {static int si=-1;if(si<0){const char*e=getenv("GFS_VAR_SERIAL_GATHER");si=e&&!strcmp(e,"1");}if(si||n<=vp_par_min())return 0;}
 if(vp_fo_n<n){free(vp_fo);free(vp_io);vp_fo=malloc((size_t)(n+1)*sizeof(long));vp_io=malloc((size_t)(n+1)*sizeof(long));vp_fo_n=vp_fo&&vp_io?n:0;if(!vp_fo_n)return 0;}
 vp_fo[0]=0;for(int i=0;i<n;i++)vp_fo[i+1]=vp_fo[i]+w->mesh.geometry[i].faces;
 const long T=vp_fo[n];
 if(vp_inc_cap<2*T+1){free(vp_inc);free(vp_own);vp_inc=malloc((size_t)(2*T+1)*sizeof(long));vp_own=malloc((size_t)(T+1)*sizeof(int));vp_inc_cap=vp_inc&&vp_own?2*T+1:0;if(!vp_inc_cap)return 0;}
 /* GFS_VAR_INC_PAIRED=1: the lists of before v222, built from the reverse face of each face, and none when a face has
  * no unique reverse face (then every gather of the evaluation runs in the serial order). */
 static int paired=-1;if(paired<0){const char*e=getenv("GFS_VAR_INC_PAIRED");paired=e&&!strcmp(e,"1");}
 if(!paired){
  /* v222 (2026-12-06): the list of cell t = its own faces and every face of another cell that points at t, whether or
   * not t has the face back. The serial loops write through a face (i,k) into cell i and into cell f->j, so a gather
   * over these lists in slot order is the serial sum for any face table. Before, the lists were made from the reverse
   * face of each own face, and a single face without one (a degenerate vertex of a Cartesian lattice gives a face of
   * area ~1e-15 on one side only) switched the whole evaluation to the serial loops: the cylinder runs, whose far
   * field stays a lattice, used ~3 of 16 threads. With a unique reverse face everywhere the lists are the same. */
  int*cnt=malloc((size_t)n*sizeof(int)),*pos=malloc((size_t)n*sizeof(int));if(!cnt||!pos){free(cnt);free(pos);return 0;}
  int ext=0,wall=0;
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++)cnt[i]=w->mesh.geometry[i].faces;
  #pragma omp parallel for schedule(static) reduction(|:ext,wall)
  for(int i=0;i<n;i++){
   const GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++){const int j=g->face[k].j;vp_own[vp_fo[i]+k]=i;
    if(j>=n)ext=1;if(j<0)wall=1;
    if(j>=0&&j<n&&j!=i){
     #pragma omp atomic
     cnt[j]++;}}
  }
  vp_io[0]=0;for(int i=0;i<n;i++)vp_io[i+1]=vp_io[i]+cnt[i];
  if(vp_io[n]>2*T){free(cnt);free(pos);return 0;}
  #pragma omp parallel for schedule(static)
  for(int t=0;t<n;t++){long*e=vp_inc+vp_io[t];const GfsFvGeometry*g=w->mesh.geometry+t;
   for(int k=0;k<g->faces;k++)e[k]=((vp_fo[t]+k)<<2)|(g->face[k].j==t?3:1);
   pos[t]=g->faces;}
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++){
   const GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j<0||j>=n||j==i)continue;
    int m;
    #pragma omp atomic capture
    m=pos[j]++;
    vp_inc[vp_io[j]+m]=((vp_fo[i]+k)<<2)|2;}
  }
  #pragma omp parallel for schedule(static)
  for(int t=0;t<n;t++){long*e=vp_inc+vp_io[t];const int m=(int)(vp_io[t+1]-vp_io[t]);   /* slot order (the order of arrival above is not fixed) */
   for(int a=1;a<m;a++){const long x=e[a];int b=a-1;while(b>=0&&(e[b]>>2)>(x>>2)){e[b+1]=e[b];b--;}e[b+1]=x;}
  }
  free(cnt);free(pos);vp_has_ext=ext;vp_has_wall=wall;vp_inc_n=n;vp_inc_geom=w->mesh.geometry;vp_inc_ok=1;return 1;
 }
 long*rev=malloc((size_t)(T+1)*sizeof(long));int*cnt=malloc((size_t)n*sizeof(int));if(!rev||!cnt){free(rev);free(cnt);return 0;}
 int bad=0,ext=0,wall=0;
 #pragma omp parallel for schedule(static) reduction(|:bad,ext,wall)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;int c2=0;
  for(int k=0;k<g->faces;k++){if(g->face[k].j>=n)ext=1;if(g->face[k].j<0)wall=1;}
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j;const long sl=vp_fo[i]+k;vp_own[sl]=i;
   if(j<0||j>=n){rev[sl]=-2;continue;}
   if(j==i){rev[sl]=-3;continue;}
   int image[2];for(int d=0;d<2;d++)image[d]=(int)lrint((f->r[d]-(s[j].x[d]-s[i].x[d]))/w->c.L[d]);
   const GfsFvGeometry*gj=w->mesh.geometry+j;long found=-1;int many=0;
   for(int q=0;q<gj->faces;q++){const GfsFvNativeFace*b=gj->face+q;if(b->j!=i||b->mirror!=f->mirror)continue;
    int same=1;for(int d=0;d<2;d++)if((int)lrint((b->r[d]-(s[i].x[d]-s[j].x[d]))/w->c.L[d])!=-image[d])same=0;
    if(same){if(found>=0)many=1;found=vp_fo[j]+q;}}
   if(found<0||many){bad=1;rev[sl]=-1;}else{rev[sl]=found;c2++;}
  }
  cnt[i]=g->faces+c2;
 }
 if(bad){
  /* GFS_VAR_INC_DIAG=1: DIAGNOSTIC (no effect on the result). Which faces have no unique reverse face: with one of them the
   * incidence lists are not built and every per-cell gather of this evaluation runs in the serial order of the faces. */
  if(getenv("GFS_VAR_INC_DIAG")){long none=0,many=0,shown=0;static long calls=0;
   for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;
    for(int k=0;k<g->faces;k++){if(rev[vp_fo[i]+k]!=-1)continue;
     const GfsFvNativeFace*f=g->face+k;const int j=f->j;const GfsFvGeometry*gj=w->mesh.geometry+j;int toi=0,match=0;double aj=0;
     for(int q=0;q<gj->faces;q++)if(gj->face[q].j==i){toi++;aj=gj->face[q].area;if(gj->face[q].mirror==f->mirror)match++;}
     if(match>1)many++;else none++;
     if(calls<3&&shown++<12)fprintf(stderr,"[INC_DIAG] cell %d face %d -> %d: area %.3e distance %.3e mirror %d faces of the neighbour back to the cell %d (same mirror %d, area %.3e) cells' faces %d %d x %.6f %.6f\n",
      i,k,j,f->area,f->distance,f->mirror,toi,match,aj,g->faces,gj->faces,s[i].x[0],s[i].x[1]);}}
   if(calls++<200)fprintf(stderr,"[INC_DIAG] n %d faces %ld: no reverse face %ld, more than one %ld\n",n,T,none,many);}
  free(rev);free(cnt);return 0;}
 vp_io[0]=0;for(int i=0;i<n;i++)vp_io[i+1]=vp_io[i]+cnt[i];
 #pragma omp parallel for schedule(static)
 for(int t=0;t<n;t++){
  long*e=vp_inc+vp_io[t];int m=0;const GfsFvGeometry*g=w->mesh.geometry+t;
  for(int k=0;k<g->faces;k++){const long sl=vp_fo[t]+k;e[m++]=(sl<<2)|(rev[sl]==-3?3:1);if(rev[sl]>=0)e[m++]=(rev[sl]<<2)|2;}
  for(int a=1;a<m;a++){const long x=e[a];int b=a-1;while(b>=0&&(e[b]>>2)>(x>>2)){e[b+1]=e[b];b--;}e[b+1]=x;}
 }
 free(rev);free(cnt);vp_has_ext=ext;vp_has_wall=wall;vp_inc_n=n;vp_inc_geom=w->mesh.geometry;vp_inc_ok=1;return 1;
}
static int face_response_rhs_body(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*a,double trial_dt){
 const int n=w->c.n;const double gamma=w->c.gamma;
 if(w->box_active||!vp_cyl_fit_velocity(w,s)){a->failure=21;return 0;}
 FaceShapeCell*c=vp_calloc(n,sizeof(*c));if(!c){a->failure=44;return 0;}
 if(vp_cell_dt_on()){if(vp_cell_dt_n<n){free(vp_cell_dt);free(vp_cell_sig);vp_cell_dt=malloc((size_t)n*sizeof(double));vp_cell_sig=malloc((size_t)n*sizeof(double));vp_cell_dt_n=vp_cell_dt&&vp_cell_sig?n:0;}
  if(vp_cell_dt){
   #pragma omp parallel for schedule(static) if(n>vp_par_min())
   for(int i=0;i<n;i++)vp_cell_dt[i]=HUGE_VAL;}
  if(vp_cell_sig){
   #pragma omp parallel for schedule(static) if(n>vp_par_min())
   for(int i=0;i<n;i++)vp_cell_sig[i]=HUGE_VAL;}}
 const int rank_loss=face_shapes(w,s,c);
 /* GFS_VAR_MNM_DIAG=1: DIAGNOSTIC (first three endpoint evaluations). A weighted sum of cell values
  * returns a linear field at the weighted mean of the cell centroids, not at the face centroid c_f:
  * e = sum_k w_k c_k - c_f is the linear-exactness defect of the stencil (zero for the limited
  * least-squares reconstruction). Printed: rms |e|/h for the two-owner mean, the M(n,m) "h" form and
  * the wfrac form; rms of gradP.e (pressure error on the local gradient), of the half pair
  * difference, of delta = p_mnm - pbar_rec and of the reconstructed jump J. */
 {static int diag=-1,shown=0;if(diag<0){const char*e=getenv("GFS_VAR_MNM_DIAG");diag=e&&!strcmp(e,"1");}
  if(diag&&shown<3&&w->face_horizon==0){
   shown++;double vm=0;for(int i=0;i<n;i++)vm+=s[i].V;const double h=sqrt(vm/n),ap=1./9;
   long double e0=0,eh=0,ew=0,ehn=0,eht=0,g0e=0,ghe=0,gwe=0,half=0,dl=0,jj=0;double mx=0;long nf=0;
   for(int i=0;i<n;i++){
    const GfsFvGeometry*g=w->mesh.geometry+i;
    for(int k=0;k<g->faces;k++){
     const GfsFvNativeFace*f=g->face+k;const int j=f->j;double q;
     if(j<=i||j>=n||f->mirror||!face_dp_mnm(w,s,i,g,f,&q))continue;
     const GfsFvNativeFace*fp=g->face+(k+1)%g->faces,*fm=g->face+(k+g->faces-1)%g->faces;
     const double wf=.5+.5*(s[i].W-s[j].W)/(f->distance*f->distance);
     double a0=0,ah=0,aw=0,an=0,d0=0,dh=0,dw=0,other=0;
     for(int t=0;t<2;t++){
      const double ci=g->centroid[t],cj=f->r[t]+w->mesh.geometry[j].centroid[t];
      const double cp=fp->r[t]+w->mesh.geometry[fp->j].centroid[t],cm=fm->r[t]+w->mesh.geometry[fm->j].centroid[t];
      const double x0=.5*(ci+cj)-f->centroid[t],xh=(.5-ap)*(ci+cj)+ap*(cp+cm)-f->centroid[t];
      const double xw=ci+wf*(cj-ci)+ap*(cp+cm-ci-cj)-f->centroid[t],gp=.5*(c[i].gradp[t]+c[j].gradp[t]);
      a0+=x0*x0;ah+=xh*xh;aw+=xw*xw;an+=xh*f->normal[t];d0+=gp*x0;dh+=gp*xh;dw+=gp*xw;
      other+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
     }
     const double raw=face_dp(g,f,c+i),J=(s[i].P+raw)-(s[j].P+other),pbar=.5*((s[i].P+raw)+(s[j].P+other));
     const double pm=(.5-ap)*(s[i].P+s[j].P)+ap*(s[fp->j].P+s[fm->j].P);
     e0+=a0;eh+=ah;ew+=aw;ehn+=an*an;eht+=ah-an*an;g0e+=d0*d0;ghe+=dh*dh;gwe+=dw*dw;
     half+=.25*(s[i].P-s[j].P)*(s[i].P-s[j].P);dl+=(pm-pbar)*(pm-pbar);jj+=J*J;mx=fmax(mx,sqrt(ah)/h);nf++;
    }
   }
   if(nf)fprintf(stderr,"[MNM_DIAG] faces=%ld h=%.4g | rms|e|/h two-owner=%.4f mnm_h=%.4f (normal %.4f tangential %.4f, max %.3f) mnm_wfrac=%.4f | rms gradP.e two-owner=%.4g mnm_h=%.4g mnm_wfrac=%.4g | rms half pair difference=%.4g rms(p_mnm-pbar_rec)=%.4g rms J=%.4g\n",
     nf,h,(double)sqrtl(e0/nf)/h,(double)sqrtl(eh/nf)/h,(double)sqrtl(ehn/nf)/h,(double)sqrtl(eht/nf)/h,mx,(double)sqrtl(ew/nf)/h,
     (double)sqrtl(g0e/nf),(double)sqrtl(ghe/nf),(double)sqrtl(gwe/nf),(double)sqrtl(half/nf),(double)sqrtl(dl/nf),(double)sqrtl(jj/nf));
  }}
 /* GFS_VAR_FORCE_DUMP=<file>: DIAGNOSTIC, the force ledger of every endpoint evaluation
  * (horizon 0) is written (last one wins): n, then per cell x,y,vx,vy,m,V,P and 12 ledger columns. */
 static double (*dump_ledger)[12]=NULL;const char*dump_path=getenv("GFS_VAR_FORCE_DUMP");
 if(dump_path&&w->face_horizon==0){if(!dump_ledger)dump_ledger=calloc(n,sizeof(*dump_ledger));
  if(dump_ledger){memset(dump_ledger,0,(size_t)n*sizeof(*dump_ledger));pair_ledger=dump_ledger;}}
 if(vp_shock_impedance()||vp_weight_pair_impedance()){
  if(vp_faceq_n<n){free(vp_faceq_off);vp_faceq_off=malloc((size_t)(n+1)*sizeof(*vp_faceq_off));vp_faceq_n=vp_faceq_off?n:0;}
  if(!vp_faceq_off){free(c);a->failure=44;return 0;}
  long tot=0;for(int i=0;i<n;i++){vp_faceq_off[i]=tot;tot+=w->mesh.geometry[i].faces;}vp_faceq_off[n]=tot;
  if(vp_faceq_cap<tot){free(vp_faceq);free(vp_facedelta);vp_faceq=malloc((size_t)tot*sizeof(double));vp_facedelta=malloc((size_t)tot*sizeof(double));
   vp_faceq_cap=vp_faceq&&vp_facedelta?tot:0;}
  if(!vp_faceq||!vp_facedelta){free(c);a->failure=44;return 0;}
  memset(vp_faceq,0,(size_t)tot*sizeof(double));memset(vp_facedelta,0,(size_t)tot*sizeof(double));
 }
 if(vp_material_slip()){if(vp_slipflux_n<n){free(vp_slipflux);vp_slipflux=malloc((size_t)n*sizeof(double));vp_slipflux_n=vp_slipflux?n:0;}
  if(vp_slipflux)memset(vp_slipflux,0,(size_t)n*sizeof(double));}
 vp_zero(r,n*sizeof(*r));memset(&w->boundary,0,sizeof(w->boundary));
 vp_zero(w->bv,n*sizeof(double));vp_zero(w->pw,n*sizeof(double));
 long double external=0,external_av=0;
 long double potential=face_gravity(w,s);
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++){
  c[i].drive-=w->pw[i];
  for(int d=0;d<2;d++)r[i].force[d]-=w->px[i][d];
  if(pair_ledger)for(int d=0;d<2;d++)pair_ledger[i][d]=r[i].force[d];
 }
 /* GFS_VAR_FACE_BOUND_HESSIAN=1: same derived bound as the 3D LAG3D_VAR_FACE_BOUND_HESSIAN
  * (Gershgorin row of M^-1/2 H M^-1/2, H the adiabatic Hessian of sum_k U_k(V_k) at fixed weights,
  * dV_k/dx_l = -(A/d)(c - x_l)). Wall and external neighbours contribute their face to the row
  * of the interior cell only. */
 static int hess=-1;if(hess<0){const char*e=getenv("GFS_VAR_FACE_BOUND_HESSIAN");hess=e&&!strcmp(e,"1");}
 static int imp=-1;if(imp<0){const char*e=getenv("GFS_VAR_AV_BOUND_IMPEDANCE");imp=e&&!strcmp(e,"1");}
 double *hs_S=NULL,*hs_self=NULL;
 double *hs_jump=hess&&vp_bound_coupled()?vp_calloc(n,sizeof(double)):NULL;
 if(hess){
  hs_S=malloc(n*sizeof(double));hs_self=malloc(n*sizeof(double));
  if(!hs_S||!hs_self){free(hs_S);free(hs_self);free(c);a->failure=44;return 0;}
#pragma omp parallel for schedule(static) if(n>1024)
  for(int k=0;k<n;k++){
   const GfsFvGeometry*g=w->mesh.geometry+k;double self[2]={0,0},S=0;
   for(int q=0;q<g->faces;q++){
    const GfsFvNativeFace*f=g->face+q;if(f->j<0)continue;
    const GfsVarPressureState*sl=vp_cyl_state(w,s,f->j);double cl[2],nl=0;
    for(int t=0;t<2;t++){cl[t]=f->centroid[t]-f->r[t];nl+=cl[t]*cl[t];self[t]+=f->area*cl[t]/f->distance;}
    S+=f->area*sqrt(nl)/f->distance/sqrt(sl->m);
   }
   hs_self[k]=sqrt(self[0]*self[0]+self[1]*self[1]);hs_S[k]=S+hs_self[k]/sqrt(s[k].m);
  }
 }
 static int baud=-1;if(baud<0)baud=getenv("GFS_VAR_BOUND_AUDIT")!=NULL;
 /* GFS_VAR_AV_SQUEEZE=2: per (cell, face) excess pressure, heat share and closing speed; per cell row bound */
 static double *sq_x=NULL,*sq_s=NULL,*sq_c=NULL,*sq_l=NULL;static long *sq_off=NULL;static long sq_cap=0;static int sq_n=0;
 if(vp_av_squeeze()==2||vp_av_squeeze()==3){
  long tot=0;for(int i=0;i<n;i++)tot+=w->mesh.geometry[i].faces;
  if(sq_n<n){free(sq_off);free(sq_l);sq_off=malloc((size_t)(n+1)*sizeof(*sq_off));sq_l=malloc((size_t)n*sizeof(double));sq_n=sq_off&&sq_l?n:0;}
  if(sq_cap<tot){free(sq_x);free(sq_s);free(sq_c);sq_x=malloc((size_t)tot*sizeof(double));sq_s=malloc((size_t)tot*sizeof(double));sq_c=malloc((size_t)tot*sizeof(double));sq_cap=sq_x&&sq_s&&sq_c?tot:0;}
  if(!sq_n||!sq_cap){free(c);a->failure=44;return 0;}
  tot=0;for(int i=0;i<n;i++){sq_off[i]=tot;tot+=w->mesh.geometry[i].faces;sq_l[i]=0;}
 }else if(sq_x){free(sq_x);sq_x=NULL;sq_cap=0;}
 double ab[4]={1e300,1e300,1e300,1e300},ad[4]={0},adv[4]={0};int ai[4]={-1,-1,-1,-1},aj[4]={-1,-1,-1,-1};
#define BAUD(K,VAL,I,J,D,DV) do{if(baud&&(VAL)<ab[K]){ab[K]=(VAL);ai[K]=(I);aj[K]=(J);ad[K]=(D);adv[K]=(DV);}}while(0)
 /* 2026-12-02: the face loop in parallel on meshes without walls or exterior samples. Every face writes its own terms
  * (slot foff[i]+k); the sums into the drive and the force of a neighbour are then replayed in the serial order, so the
  * result is bitwise that of the serial loop below. Own-cell quantities (heat, bounds, covariant work) stay in the
  * loop. GFS_VAR_SERIAL_RHS=1 uses the serial loop. */
 /* 2026-12-05: the squeeze excess (sq_x, adopted default since 2026-12-03) no longer forces the serial loop: its records
  * are per face slot (sq_off[i]+k) and per cell (sq_l[i]) of the cell that owns the iteration, and the squeeze factor
  * of the last call is thread local. With it the parallel loop had been off in every run of the adopted default. */
 int rhs_par=n>vp_par_min()&&!baud&&!pair_ledger&&!vp_material_slip()&&!vp_mnm_mode();
 {static int sr=-1;if(sr<0){const char*e=getenv("GFS_VAR_SERIAL_RHS");sr=e&&!strcmp(e,"1");}if(sr)rhs_par=0;}
 long*foff=NULL;double*pd=NULL,*pf=NULL;unsigned char*symf=NULL;
 /* 2026-12-05: walls and exterior samples in the parallel loop too (the cylinder runs used ~2 of 16 cores). A boundary
  * face has no neighbour cell to write into; what it adds to the sums of the whole mesh (external power, wall force,
  * wall heat) is recorded per boundary face (bq, VP_BQ doubles each) and added afterwards in the serial order. Needs
  * the incidence lists. bo[i] = index of the first boundary face of cell i. */
 #define VP_BQ 18
 int rhs_bnd=0;long*bo=NULL;double*bq=NULL;
 if(rhs_par){
  foff=malloc((size_t)(n+1)*sizeof(long));
  if(foff){foff[0]=0;for(int i=0;i<n;i++)foff[i+1]=foff[i]+w->mesh.geometry[i].faces;
   if(vp_inc_ok){if(vp_has_ext||vp_has_wall){
     bo=malloc((size_t)(n+1)*sizeof(long));
     if(bo){
      #pragma omp parallel for schedule(static)
      for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;long m=0;for(int k=0;k<g->faces;k++)if(g->face[k].j<0||g->face[k].j>=n)m++;bo[i+1]=m;}
      bo[0]=0;for(int i=0;i<n;i++)bo[i+1]+=bo[i];
      bq=vp_calloc((size_t)(VP_BQ*bo[n]+1),sizeof(double));}
     if(bo&&bq)rhs_bnd=1;else rhs_par=0;}}
   else{int any=0;
    #pragma omp parallel for schedule(static) reduction(|:any)
    for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;for(int k=0;k<g->faces;k++)if(g->face[k].j<0||g->face[k].j>=n)any=1;}
    if(any)rhs_par=0;}}
  else rhs_par=0;
  if(rhs_par){pd=vp_calloc((size_t)foff[n]+1,sizeof(double));pf=vp_calloc(10*(size_t)foff[n]+1,sizeof(double));symf=vp_calloc((size_t)foff[n]+1,1);
   if(!pd||!pf||!symf)rhs_par=0;}
 }
 if(!rhs_par){free(bo);free(bq);bo=NULL;bq=NULL;rhs_bnd=0;}
 if(rhs_par){
  static int wa_h=-1;if(wa_h<0){const char*e=getenv("GFS_VAR_WALL_APPROACH");wa_h=!(e&&!strcmp(e,"0"));}
  static double hfac_h=-1;if(hfac_h<0){const char*e=getenv("GFS_VAR_HESSIAN_BOUND_FACTOR");hfac_h=e?atof(e):1;if(!(hfac_h>0))hfac_h=1;}
  (void)vp_jump_mode(0);(void)vp_jump_mode(1);(void)vp_av_symmetric();(void)vp_av_squeeze();(void)vp_wall_squeeze();(void)vp_bound_coupled();
  GfsVarPressureAudit*const a_out=a;
  #pragma omp parallel
  {
  GfsVarPressureAudit aloc=*a_out;GfsVarPressureAudit*a=&aloc;
 #pragma omp for schedule(dynamic,256)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;const double rho=s[i].m/s[i].V,cs=sqrt(gamma*s[i].P/rho);
  double av_bound=0,hs_om2=hess&&!vp_bound_coupled()?gamma*s[i].P/s[i].V*hs_self[i]*hs_S[i]/sqrt(s[i].m):0;
  long bi=rhs_bnd?bo[i]:0;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j;const long sl=foff[i]+k;
   double*const B=(rhs_bnd&&(j<0||j>=n))?bq+VP_BQ*(bi++):NULL;
   const double A=f->area,d=f->distance,dp=face_dp(g,f,c+i),pface=s[i].P+dp;
   const GfsVarPressureState*sj=j<0?s+i:vp_cyl_state(w,s,j);
   double g0=0,uint_n=0,mu=0,csj=sqrt(gamma*sj->P*sj->V/sj->m);
   if(j>=0){
    const double coeff=.5*A/d;
    if(j<n && !f->mirror){
     if(i<j){
      double raw=face_dp(g,f,c+i),other=0;
      for(int t=0;t<2;t++)other+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
      const double jump=(s[i].P-s[j].P)+(raw-other);
      double load=coeff*jump*face_jump_weight(w,i,f,vp_jump_mode(1));
      if(vp_mnm_mode()>=2){double qi,qj;const GfsFvGeometry*gj=w->mesh.geometry+j;const GfsFvNativeFace*fj=NULL;
       for(int q=0;q<gj->faces;q++)if(gj->face[q].j==i&&!gj->face[q].mirror){fj=gj->face+q;break;}
       if(fj&&face_dp_mnm_side(w,s,c,i,g,f,1,&qi)&&face_dp_mnm_side(w,s,c,j,gj,fj,1,&qj))load=coeff*((s[i].P+qi)-(s[j].P+qj));}
      pd[sl]=load;
      if(vp_slipflux&&vp_material_slip()){const double flux=A*jump*face_jump_weight(w,i,f,vp_jump_mode(1))/(rho*cs+s[j].m/s[j].V*csj);vp_slipflux[i]+=flux;vp_slipflux[j]-=flux;}
     }
    }else{
    pd[sl]=coeff*pface;
    if(j>=n){B[15]=coeff*sj->P;w->pw[i]+=coeff*sj->P;}
    }
    c[i].impedance_diag+=2*coeff/d*.5*(rho*cs+sj->m/sj->V*csj);
   }
   /* One-sided face pressure of the generator force and its covariant work, with the pair jump
    * weighted by GFS_VAR_JUMP_X (see face_jump_weight). */
   double dpx=face_dp_side(w,s,c,i,g,f,vp_jump_mode(0));
   if(vp_mnm_mode()){double q;if(face_dp_mnm_side(w,s,c,i,g,f,0,&q))dpx=q;}
   const double pfx=s[i].P+dpx;
   for(int t=0;t<2;t++){
    const double v=s[i].v[t],nt=f->normal[t],z=f->centroid[t];
    uint_n+=nt*v;
    pf[10*sl+t]=A*dpx*nt;
    if(j>=0){
     const double owned=A*pfx*z/d, other=A*pfx*(f->r[t]-z)/d;
     pf[10*sl+2+t]=owned;
     pf[10*sl+4+t]=vp_sign(f->mirror,t)*other;
     if(j>=n){const double applied=A*sj->P*z/d;B[16+t]=applied;B[t]=other*sj->v[t]+applied*v;}
     g0+=(z*v+(f->r[t]-z)*vp_sign(f->mirror,t)*sj->v[t])/d;
     mu+=(vp_sign(f->mirror,t)*sj->v[t]-v)*nt;
    }else mu-=2*v*nt;
   }
   w->bv[i]+=A*g0;c[i].cov_work+=A*dpx*(g0-uint_n);
   const double comp=fmax(0.,-mu);
   vp_last_delta=0;
   const double av=vp_cyl_pair_viscosity(w,s,i,f,f->centroid,A,cs,csj);
   if(vp_faceq){vp_faceq[vp_faceq_off[i]+k]=av;vp_facedelta[vp_faceq_off[i]+k]=av>0?vp_last_delta:0;}
   const double heat=vp_share*av*A*comp;
   const double scale=vp_av_squeeze()==1?vp_squeeze_last:imp?fmin(1.,.5*(sqrt(s[i].V)+sqrt(sj->V))/d):.5*(sqrt(s[i].V)+sqrt(sj->V))/d;
   if(sq_x){   /* excess of the squeeze factor: recorded here, applied after the loop (locally implicit) */
    const long idx=sq_off[i]+k;const double F=vp_squeeze_last,cbar=.5*(cs+csj);
    sq_x[idx]=vp_squeeze_excess;sq_s[idx]=vp_squeeze_xshare;sq_c[idx]=comp;
    if(vp_squeeze_excess>0)sq_l[i]+=.5*(rho+sj->m/sj->V)*A*(F*(cbar+4*F*comp)-(cbar+4*comp))*(1/s[i].m+1/sqrt(s[i].m*sj->m));
   }
   const double deriv=.5*(rho+sj->m/sj->V)*A*fmax(.5*(cs+csj)+4*comp,scale*(.5*(cs+csj)+4*scale*comp));
   av_bound+=deriv*(1/s[i].m+1/sqrt(s[i].m*sj->m));
   for(int t=0;t<2;t++){
    double force=-av*A*f->normal[t];pf[10*sl+6+t]=force;
    if(B){if(j<0)B[8+t]=force;else B[2+t]=force*s[i].v[t];}
   }
   r[i].heat+=heat;
   if(B){if(j<0)B[12]=heat;else B[4]=heat;}
   if(vp_av_symmetric()&&mu>0){
    const double qo=vp_cyl_pair_viscosity_open(w,s,i,f,f->centroid,A,cs,csj);
    for(int t=0;t<2;t++){
     double force=qo*A*f->normal[t];pf[10*sl+8+t]=force;symf[sl]=1;
     if(B){if(j<0)B[10+t]=force;else B[5+t]=force*s[i].v[t];}
    }
    const double ho=vp_share*qo*A*mu;r[i].heat+=ho;
    if(B){B[14]=1;if(j<0)B[13]=ho;else B[7]=ho;}
   }
   if(j>=0)a->pair_ratio=fmax(a->pair_ratio,fabs(s[i].W-sj->W)/(d*d));
   if(!hess)VP_DT(w->c.cfl*d/(cs+csj+4*comp+fabs(mu)));
   else{
    double cn=0,dv2=0,dpj=0;
    for(int t=0;t<2;t++)cn+=f->centroid[t]*f->centroid[t];
    if(j>=0){
     for(int t=0;t<2;t++){double q=vp_sign(f->mirror,t)*sj->v[t]-s[i].v[t];dv2+=q*q;}
     if(j<n&&!f->mirror)for(int t=0;t<2;t++)dpj+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
     if(j<n&&!vp_bound_coupled())hs_om2+=gamma*sj->P/sj->V*A*sqrt(cn)/d*hs_S[j]/sqrt(s[i].m);
     hs_om2+=(fabs(s[i].P+dp-sj->P-dpj)+av)*A/d*(1/s[i].m+1/sqrt(s[i].m*sj->m));
    }else dv2=0;   /* fixed solid facet: no pair to cross; a generator that reaches the solid is stopped by the
                    * contact rule of the runner (gfs_vp_cylinder_contact), so no kinematic step bound here */
    /* GFS_VAR_WALL_APPROACH=0 (same switch as 1D face_response.inc): no kinematic approach bound against the mirror
     * image behind a reflecting wall either; a generator that reaches the wall bounces (runner), and the bound
     * d/|dv| would only shrink the step geometrically in front of the wall (1D Noh, 2026-11-28). */
    {if(!wa_h&&j>=0&&f->mirror)dv2=0;}
    const double hb=.5*(sqrt(s[i].V)+sqrt(sj->V));
    VP_DT(w->c.cfl*hb/(cs+csj+4*comp));VP_SIG(w->c.cfl*hb/(cs+csj+4*comp));BAUD(0,w->c.cfl*hb/(cs+csj+4*comp),i,j,d/sqrt(s[i].V),comp);
    if(dv2>0){VP_DT(w->c.cfl*d/sqrt(dv2));BAUD(1,w->c.cfl*d/sqrt(dv2),i,j,d/sqrt(s[i].V),sqrt(dv2));}
   }
  }
  /* GFS_VAR_HESSIAN_BOUND_FACTOR (default 1): DIAGNOSTIC. The row bound is that of the FIXED-weight
   * adiabatic Hessian (dV_k/dx_l = -(A/d)(c - x_l)); with dynamic weights the faces follow the fluid, not
   * the bisector, and without the ownership bound |c - x|/d is not limited, so this term can fall far
   * below the acoustic step (2D KH roll-up: 1/18). The factor multiplies the step it allows; >= 1e6
   * removes the term (acoustic, face-turning and viscosity bounds stay). */
  {const double hfac=hfac_h;
  if(hess&&vp_bound_coupled()){if(hs_jump)hs_jump[i]=hs_om2;}
  else if(hess&&hs_om2>0){if(hfac<1e6)VP_DT(hfac*2*w->c.cfl/sqrt(hs_om2));BAUD(2,2*w->c.cfl/sqrt(hs_om2),i,-1,0,sqrt(hs_om2));}}
  if(av_bound>0){VP_DT(1/av_bound);BAUD(3,1/av_bound,i,-1,0,av_bound);}
 }
  #pragma omp critical(vp_rhs_merge)
  {a_out->dt=fmin(a_out->dt,aloc.dt);a_out->pair_ratio=fmax(a_out->pair_ratio,aloc.pair_ratio);}
  }
  if(vp_inc_ok){   /* each cell gathers the terms written into it, in the serial order of the slots */
   #pragma omp parallel for schedule(static)
   for(int t=0;t<n;t++)for(long q=vp_io[t];q<vp_io[t+1];q++){
    const long sl=vp_inc[q]>>2;const int role=(int)(vp_inc[q]&3),i=vp_own[sl];
    const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-vp_fo[i]);const int j=f->j;
    const int dr=f->mirror||i<j;
    if(role&1){
     if(dr)c[t].drive+=pd[sl];
     if(role==3&&dr)c[t].drive-=pd[sl];
     if(rhs_bnd&&(j<0||j>=n)){      /* boundary face of cell t: the index of its record = bo[t] + boundary faces before it */
      long bi=bo[t];{const GfsFvGeometry*gt=w->mesh.geometry+t;const int kk=(int)(sl-vp_fo[t]);for(int q=0;q<kk;q++)if(gt->face[q].j<0||gt->face[q].j>=n)bi++;}
      const double*B=bq+VP_BQ*bi;
      if(j>=n)c[t].drive-=B[15];
      for(int d=0;d<2;d++){r[t].force[d]-=pf[10*sl+d];if(j>=n){r[t].force[d]+=pf[10*sl+2+d];r[t].force[d]-=B[16+d];}}
     }else
     for(int d=0;d<2;d++){r[t].force[d]-=pf[10*sl+d];r[t].force[d]+=pf[10*sl+2+d];if(role==3)r[t].force[d]+=pf[10*sl+4+d];}
     for(int d=0;d<2;d++)r[t].force[d]+=pf[10*sl+6+d];
     if(symf[sl])for(int d=0;d<2;d++)r[t].force[d]+=pf[10*sl+8+d];
    }else{
     if(dr)c[t].drive-=pd[sl];
     for(int d=0;d<2;d++)r[t].force[d]+=pf[10*sl+4+d];
    }
   }
  }else
  for(int i=0;i<n;i++){   /* the sums over neighbours in the serial order */
   const GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++){
    const GfsFvNativeFace*f=g->face+k;const int j=f->j;const long sl=foff[i]+k;
    if(!f->mirror){if(i<j){c[i].drive+=pd[sl];c[j].drive-=pd[sl];}}
    else{c[i].drive+=pd[sl];c[j].drive-=pd[sl];}
    for(int t=0;t<2;t++){r[i].force[t]-=pf[10*sl+t];r[i].force[t]+=pf[10*sl+2+t];r[j].force[t]+=pf[10*sl+4+t];}
    for(int t=0;t<2;t++)r[i].force[t]+=pf[10*sl+6+t];
    if(symf[sl])for(int t=0;t<2;t++)r[i].force[t]+=pf[10*sl+8+t];
   }
  }
  if(rhs_bnd)for(int i=0;i<n;i++){if(bo[i+1]==bo[i])continue;      /* sums of the whole mesh, in the order of the serial loop */
   const GfsFvGeometry*g=w->mesh.geometry+i;long bi=bo[i];
   for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j>=0&&j<n)continue;const double*B=bq+VP_BQ*(bi++);
    if(j>=n){w->boundary.external_faces++;external-=B[0];external-=B[1];external_av+=B[2];external_av+=B[3];external_av+=B[4];
     if(B[14]!=0){external_av+=B[5];external_av+=B[6];external_av+=B[7];}}
    else{w->boundary.wall_faces++;w->boundary.wall_av_force[0]+=B[8];w->boundary.wall_av_force[1]+=B[9];w->boundary.wall_heat+=B[12];
     if(B[14]!=0){w->boundary.wall_av_force[0]+=B[10];w->boundary.wall_av_force[1]+=B[11];w->boundary.wall_heat+=B[13];}}
   }}
 }else
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;const double rho=s[i].m/s[i].V,cs=sqrt(gamma*s[i].P/rho);
  double av_bound=0,hs_om2=hess&&!vp_bound_coupled()?gamma*s[i].P/s[i].V*hs_self[i]*hs_S[i]/sqrt(s[i].m):0;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j;
   const double A=f->area,d=f->distance,dp=face_dp(g,f,c+i),pface=s[i].P+dp;
   const GfsVarPressureState*sj=j<0?s+i:vp_cyl_state(w,s,j);
   double g0=0,uint_n=0,mu=0,csj=sqrt(gamma*sj->P*sj->V/sj->m);
   if(j>=0){
    const double coeff=.5*A/d;
    if(j<n && !f->mirror){
     if(i<j){
      double raw=face_dp(g,f,c+i),other=0;
      for(int t=0;t<2;t++)other+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
      const double jump=(s[i].P-s[j].P)+(raw-other);
      double load=coeff*jump*face_jump_weight(w,i,f,vp_jump_mode(1));
      if(vp_mnm_mode()>=2){double qi,qj;const GfsFvGeometry*gj=w->mesh.geometry+j;const GfsFvNativeFace*fj=NULL;
       for(int q=0;q<gj->faces;q++)if(gj->face[q].j==i&&!gj->face[q].mirror){fj=gj->face+q;break;}
       if(fj&&face_dp_mnm_side(w,s,c,i,g,f,1,&qi)&&face_dp_mnm_side(w,s,c,j,gj,fj,1,&qj))load=coeff*((s[i].P+qi)-(s[j].P+qj));}
      c[i].drive+=load;c[j].drive-=load;
      if(vp_slipflux&&vp_material_slip()){const double flux=A*jump*face_jump_weight(w,i,f,vp_jump_mode(1))/(rho*cs+s[j].m/s[j].V*csj);vp_slipflux[i]+=flux;vp_slipflux[j]-=flux;}
     }
    }else{
    c[i].drive+=coeff*pface;
    if(j<n)c[j].drive-=coeff*pface;
    else{c[i].drive-=coeff*sj->P;w->pw[i]+=coeff*sj->P;w->boundary.external_faces++;}
    }
    c[i].impedance_diag+=2*coeff/d*.5*(rho*cs+sj->m/sj->V*csj);
   }else{w->boundary.wall_faces++;}
   /* One-sided face pressure of the generator force and its covariant work, with the pair jump
    * weighted by GFS_VAR_JUMP_X (see face_jump_weight). */
   double dpx=face_dp_side(w,s,c,i,g,f,vp_jump_mode(0));
   if(vp_mnm_mode()){double q;if(face_dp_mnm_side(w,s,c,i,g,f,0,&q))dpx=q;}
   const double pfx=s[i].P+dpx;
   for(int t=0;t<2;t++){
    const double v=s[i].v[t],nt=f->normal[t],z=f->centroid[t];
    uint_n+=nt*v;
    r[i].force[t]-=A*dpx*nt;
    if(j>=0){
     const double owned=A*pfx*z/d, other=A*pfx*(f->r[t]-z)/d;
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
   w->bv[i]+=A*g0;c[i].cov_work+=A*dpx*(g0-uint_n);
   const double comp=fmax(0.,-mu);
   vp_last_delta=0;
   const double av=vp_cyl_pair_viscosity(w,s,i,f,f->centroid,A,cs,csj);
   if(vp_faceq){vp_faceq[vp_faceq_off[i]+k]=av;vp_facedelta[vp_faceq_off[i]+k]=av>0?vp_last_delta:0;}
   const double heat=vp_share*av*A*comp;
   const double scale=vp_av_squeeze()==1?vp_squeeze_last:imp?fmin(1.,.5*(sqrt(s[i].V)+sqrt(sj->V))/d):.5*(sqrt(s[i].V)+sqrt(sj->V))/d;
   if(sq_x){   /* excess of the squeeze factor: recorded here, applied after the loop (locally implicit) */
    const long idx=sq_off[i]+k;const double F=vp_squeeze_last,cbar=.5*(cs+csj);
    sq_x[idx]=vp_squeeze_excess;sq_s[idx]=vp_squeeze_xshare;sq_c[idx]=comp;
    if(vp_squeeze_excess>0)sq_l[i]+=.5*(rho+sj->m/sj->V)*A*(F*(cbar+4*F*comp)-(cbar+4*comp))*(1/s[i].m+1/sqrt(s[i].m*sj->m));
   }
   const double deriv=.5*(rho+sj->m/sj->V)*A*fmax(.5*(cs+csj)+4*comp,scale*(.5*(cs+csj)+4*scale*comp));
   av_bound+=deriv*(1/s[i].m+1/sqrt(s[i].m*sj->m));
   for(int t=0;t<2;t++){
    double force=-av*A*f->normal[t];r[i].force[t]+=force;
    if(pair_ledger)pair_ledger[i][2+t]+=force;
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
    double cn=0,dv2=0,dpj=0;
    for(int t=0;t<2;t++)cn+=f->centroid[t]*f->centroid[t];
    if(j>=0){
     for(int t=0;t<2;t++){double q=vp_sign(f->mirror,t)*sj->v[t]-s[i].v[t];dv2+=q*q;}
     if(j<n&&!f->mirror)for(int t=0;t<2;t++)dpj+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
     if(j<n&&!vp_bound_coupled())hs_om2+=gamma*sj->P/sj->V*A*sqrt(cn)/d*hs_S[j]/sqrt(s[i].m);
     hs_om2+=(fabs(s[i].P+dp-sj->P-dpj)+av)*A/d*(1/s[i].m+1/sqrt(s[i].m*sj->m));
    }else dv2=0;   /* fixed solid facet: no pair to cross; a generator that reaches the solid is stopped by the
                    * contact rule of the runner (gfs_vp_cylinder_contact), so no kinematic step bound here */
    /* GFS_VAR_WALL_APPROACH=0 (same switch as 1D face_response.inc): no kinematic approach bound against the mirror
     * image behind a reflecting wall either; a generator that reaches the wall bounces (runner), and the bound
     * d/|dv| would only shrink the step geometrically in front of the wall (1D Noh, 2026-11-28). */
    {static int wa=-1;if(wa<0){const char*e=getenv("GFS_VAR_WALL_APPROACH");wa=!(e&&!strcmp(e,"0"));}
     if(!wa&&j>=0&&f->mirror)dv2=0;}
    const double hb=.5*(sqrt(s[i].V)+sqrt(sj->V));
    VP_DT(w->c.cfl*hb/(cs+csj+4*comp));VP_SIG(w->c.cfl*hb/(cs+csj+4*comp));BAUD(0,w->c.cfl*hb/(cs+csj+4*comp),i,j,d/sqrt(s[i].V),comp);
    if(dv2>0){VP_DT(w->c.cfl*d/sqrt(dv2));BAUD(1,w->c.cfl*d/sqrt(dv2),i,j,d/sqrt(s[i].V),sqrt(dv2));}
   }
  }
  /* GFS_VAR_HESSIAN_BOUND_FACTOR (default 1): DIAGNOSTIC. The row bound is that of the FIXED-weight
   * adiabatic Hessian (dV_k/dx_l = -(A/d)(c - x_l)); with dynamic weights the faces follow the fluid, not
   * the bisector, and without the ownership bound |c - x|/d is not limited, so this term can fall far
   * below the acoustic step (2D KH roll-up: 1/18). The factor multiplies the step it allows; >= 1e6
   * removes the term (acoustic, face-turning and viscosity bounds stay). */
  {static double hfac=-1;if(hfac<0){const char*e=getenv("GFS_VAR_HESSIAN_BOUND_FACTOR");hfac=e?atof(e):1;if(!(hfac>0))hfac=1;}
  if(hess&&vp_bound_coupled()){if(hs_jump)hs_jump[i]=hs_om2;}
  else if(hess&&hs_om2>0){if(hfac<1e6)VP_DT(hfac*2*w->c.cfl/sqrt(hs_om2));BAUD(2,2*w->c.cfl/sqrt(hs_om2),i,-1,0,sqrt(hs_om2));}}
  if(av_bound>0){VP_DT(1/av_bound);BAUD(3,1/av_bound,i,-1,0,av_bound);}
 }
 free(foff);free(pd);free(pf);free(symf);free(bq);      /* bo: after the squeeze excess */
 if(baud){double pm=1e300;int pi=-1,pj=-1;
  for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;if(f->j>i&&f->j<n){double q=f->distance/sqrt(.5*(s[i].V+s[f->j].V));if(q<pm){pm=q;pi=i;pj=f->j;}}}}
  fprintf(stderr,"[BOUND2D] acoustic=%.4g(i=%d d/h=%.3g) kinematic=%.4g(i=%d j=%d d/h=%.4g dv=%.4g) hessian=%.4g(i=%d om=%.4g) av=%.4g(i=%d) min_pair_d/h=%.4g(%d,%d)\n",
   ab[0],ai[0],ad[0],ab[1],ai[1],aj[1],ad[1],adv[1],ab[2],ai[2],adv[2],ab[3],ai[3],pm,pi,pj);}
#undef BAUD
 if(sq_x){
  /* locally implicit repulsion: every face's excess is scaled by 1/(1 + h max(Lambda_i, Lambda_j)); the row bound of
   * what is applied is then below 1/h for every cell, whatever the pair distance. Same factor for both cells of a
   * face: equal and opposite forces, heat = (applied pressure) x area x closing speed, shared as the viscosity. */
  static double cap=-1;if(cap<0){const char*e=getenv("GFS_MATERIAL_DT");cap=e?atof(e):0;if(!(cap>0))cap=0;}
  const double h=w->face_horizon>0?w->face_horizon:cap;
  long nsq=0;double smin=1;
  if(rhs_par){
   /* v226 (2026-12-06): what a face adds to its own cell in parallel; what a wall or exterior face adds to the sums of
    * the whole mesh afterwards, in the order of the serial loop (same expressions). */
   #pragma omp parallel for schedule(static) reduction(+:nsq) reduction(min:smin)
   for(int i=0;i<n;i++){
    const GfsFvGeometry*g=w->mesh.geometry+i;
    for(int k=0;k<g->faces;k++){
     const long idx=sq_off[i]+k;if(!(sq_x[idx]>0))continue;
     const GfsFvNativeFace*f=g->face+k;const int j=f->j;
     const double lam=j>=0&&j<n?fmax(sq_l[i],sq_l[j]):sq_l[i],sc=1/(1+h*lam),q=sc*sq_x[idx];
     for(int t=0;t<2;t++){const double force=-q*f->area*f->normal[t];r[i].force[t]+=force;}
     const double heat=sq_s[idx]*q*f->area*sq_c[idx];
     r[i].heat+=heat;
     nsq++;if(sc<smin)smin=sc;
    }
   }
   if(rhs_bnd)for(int i=0;i<n;i++){if(bo[i+1]==bo[i])continue;
    const GfsFvGeometry*g=w->mesh.geometry+i;
    for(int k=0;k<g->faces;k++){
     const GfsFvNativeFace*f=g->face+k;const int j=f->j;if(j>=0&&j<n)continue;
     const long idx=sq_off[i]+k;if(!(sq_x[idx]>0))continue;
     const double lam=sq_l[i],sc=1/(1+h*lam),q=sc*sq_x[idx];
     for(int t=0;t<2;t++){
      const double force=-q*f->area*f->normal[t];
      if(j<0)w->boundary.wall_av_force[t]+=force;
      if(j>=n)external_av+=force*s[i].v[t];
     }
     const double heat=sq_s[idx]*q*f->area*sq_c[idx];
     if(j<0)w->boundary.wall_heat+=heat;
     if(j>=n)external_av+=heat;
    }}
  }else
  for(int i=0;i<n;i++){
   const GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++){
    const long idx=sq_off[i]+k;if(!(sq_x[idx]>0))continue;
    const GfsFvNativeFace*f=g->face+k;const int j=f->j;
    const double lam=j>=0&&j<n?fmax(sq_l[i],sq_l[j]):sq_l[i],sc=1/(1+h*lam),q=sc*sq_x[idx];
    for(int t=0;t<2;t++){
     const double force=-q*f->area*f->normal[t];r[i].force[t]+=force;
     if(pair_ledger)pair_ledger[i][2+t]+=force;
     if(j<0)w->boundary.wall_av_force[t]+=force;
     if(j>=n)external_av+=force*s[i].v[t];
    }
    const double heat=sq_s[idx]*q*f->area*sq_c[idx];
    r[i].heat+=heat;
    if(j<0)w->boundary.wall_heat+=heat;
    if(j>=n)external_av+=heat;
    nsq++;if(sc<smin)smin=sc;
   }
  }
  {static long calls=0;if(calls++%4000==0)fprintf(stderr,"[squeeze] faces with excess %ld (two per pair), smallest implicit factor %.4g, h=%.4g\n",nsq,smin,h);}
 }
 free(bo);bo=NULL;
 double weight_heat=0,min_fraction=1,max_fraction=0;
 
 if(pair_ledger)for(int i=0;i<n;i++)for(int d=0;d<2;d++)pair_ledger[i][4+d]=r[i].force[d];
 vp_weight_external=0;
 if(!material_fraction_response(w,s,c,r,&weight_heat,&a->active)){free(hs_jump);free(c);a->failure=47;return 0;}
 external-=vp_weight_external;
 if(hs_jump){
  /* coupled bound: weight-absorbed levers (fraction.inc coupled_frequency) + the pressure-jump term kept from the loop above */
  double worst=0;int wi=-1;
  for(int i=0;i<n;i++){if(vp_bound_skip&&vp_bound_skip[i])continue;const double om2=vp_coupled_om2[i]+hs_jump[i];if(om2>worst){worst=om2;wi=i;}}
  /* GFS_VAR_COUPLED_BOUND_FACTOR (default 1): DIAGNOSTIC of how sharp the row bound is; multiplies the step it allows. */
  static double cfac=-1;if(cfac<0){const char*e=getenv("GFS_VAR_COUPLED_BOUND_FACTOR");cfac=e?atof(e):1;if(!(cfac>0))cfac=1;}
  if(worst>0)a->dt=fmin(a->dt,cfac*2*w->c.cfl/sqrt(worst));
  if(vp_cell_dt)for(int i=0;i<n;i++){const double om2=vp_coupled_om2[i]+hs_jump[i];if(om2>0)vp_cell_dt[i]=fmin(vp_cell_dt[i],cfac*2*w->c.cfl/sqrt(om2));}
  if(getenv("GFS_VAR_BOUND_AUDIT"))fprintf(stderr,"[BOUND2D coupled] step=%.4g cell=%d omega=%.4g (levers %.4g, jump %.4g)\n",worst>0?2*w->c.cfl/sqrt(worst):0,wi,sqrt(worst),wi>=0?sqrt(vp_coupled_om2[wi]):0,wi>=0?sqrt(hs_jump[wi]):0);
  free(hs_jump);hs_jump=NULL;
 }
 if(vp_ps_n==n&&vp_ps_om2){      /* GFS_VAR_PAIR_SPRING: step limit 2 cfl / omega of the springs of each cell */
  double worst=0;
  #pragma omp parallel for schedule(static) reduction(max:worst) if(n>vp_par_min())
  for(int i=0;i<n;i++){const double om2=vp_ps_om2[i];if(om2>worst)worst=om2;if(vp_cell_dt&&om2>0)vp_cell_dt[i]=fmin(vp_cell_dt[i],2*w->c.cfl/sqrt(om2));}
  if(worst>0)a->dt=fmin(a->dt,2*w->c.cfl/sqrt(worst));
 }
 if(pair_ledger)for(int i=0;i<n;i++)for(int d=0;d<2;d++)pair_ledger[i][6+d]=r[i].force[d];
 
 for(int i=0;i<n;i++){
  min_fraction=fmin(min_fraction,s[i].fraction);max_fraction=fmax(max_fraction,s[i].fraction);
 }
 if(w->re_diff>0){
  for(int i=0;i<n;i++)r[i].entropy_factor=1;
  if(w->cylinder&&!w->dye){if(!vp_physical_viscosity_open(w,s,r,a)){free(c);a->failure=13;return 0;}}      /* w->dye: GFS_MATERIAL_REYNOLDS physics, also in a region (block evaluation) */
  else{
  if(!vp_physical_viscosity(w,s,r,a)){free(c);a->failure=13;return 0;}
  if(!vp_re_scalar(w,s,r,a,NULL,NULL)){free(c);a->failure=14;return 0;}vp_visc_external=0;}
 }else vp_visc_external=0;
 /* GFS_VAR_MESH_SPRING=beta0 (2026-12-04, user: a restoring force that removes the offset between the generator and
  * the centre of mass of its cell; approved as a switch, default off). The term of Hess & Springel (2010, eq. 33):
  * every cell carries the energy e_i = k_i |c_i - x_i|^2, k_i = beta0 U_i / V_i^(2/D) (D = 2: beta0 P_i/(gamma-1)).
  * A face of cell i moves with the two generators that define it, normal speed
  * [(x_j - r).dx_j + (r - x_i).dx_i]/d at the point r, and the centre of mass follows by dc_i = (1/V_i) int (r - c_i) dn dA,
  * so over a straight face (centre cf, length A, tangent t), with a = cf - c_i, b = x_j - cf, s = c_i - x_i:
  *   d|s|^2/dx_j = (2/(V d)) [A b (a.s) - (A^3/12) t (t.s)],  d|s|^2/dx_i = -2 s + sum_f (2/(V d)) [A (cf - x_i)(a.s) + (A^3/12) t (t.s)].
  * Faces on a wall do not move. Forces = -k_i x these gradients (zero sum in a mesh without walls); the work of the
  * forces of cell i's term is exchanged with the thermal energy of cell i (reversible), so total energy is exact.
  * The dependence of k_i on the state and of c_i on the weights is not differentiated. The term is small against
  * the kinetic energy of an approach unless the approach is subsonic: beta0 U (|s|/l)^2 against m u^2/2. */
 {static double b0=-1;if(b0<0){const char*e=getenv("GFS_VAR_MESH_SPRING");b0=e?atof(e):0;if(!(b0>0))b0=0;}
  if(b0>0){
   double (*mf)[2]=calloc((size_t)n,sizeof(*mf)),*mh=calloc((size_t)n,sizeof(double));
   if(!mf||!mh){free(mf);free(mh);free(c);a->failure=48;return 0;}
   for(int i=0;i<n;i++){
    const GfsFvGeometry*g=w->mesh.geometry+i;const double V=g->V;
    /* GFS_VAR_MESH_SPRING_MODE=1: k_i = beta0 m_i |G_i|^2 (G = fitted velocity gradient): the energy scale of the
     * relative motion of neighbours instead of the thermal energy, so the restoring frequency is the strain rate of
     * the flow itself at any Mach number and nothing acts in a uniform flow */
    static int mode=-1;if(mode<0){const char*e=getenv("GFS_VAR_MESH_SPRING_MODE");mode=e?atoi(e):0;}
    double k=b0*s[i].P/(gamma-1);
    if(mode==1){double g2=0;for(int d=0;d<2;d++)for(int e=0;e<2;e++)g2+=w->velocity_gradient[i][d][e]*w->velocity_gradient[i][d][e];k=b0*s[i].m*g2;}
    /* GFS_VAR_MESH_SPRING_MODE=2: the same scale from the real neighbours only, |G|^2 = sum_f A |v_j - v_i|^2 / sum_f A d^2
     * (no wall images: a generator resting on the solid has an unbounded fitted gradient; a close pair enters with
     * its velocity difference, not divided by its distance) */
    /* GFS_VAR_MESH_SPRING_MODE=3: k = beta0 m <|v_j - v_i|^2> / V^(2/D), the face-weighted mean square velocity
     * difference to the real neighbours: e_i = beta0 x (relative kinetic energy of the cell) x (|s|/l)^2. No division
     * by a generator distance, so cells pressed together (on a wall, in a pair) do not raise it. */
    if(mode==3){double num=0,den=0;
     for(int q=0;q<g->faces;q++){const GfsFvNativeFace*f=g->face+q;const int j=f->j;if(j<0||(f->mirror&&j==i))continue;
      const GfsVarPressureState*sj=j<n?s+j:vp_cyl_state(w,s,j);
      const double dx=vp_sign(f->mirror,0)*sj->v[0]-s[i].v[0],dy=vp_sign(f->mirror,1)*sj->v[1]-s[i].v[1];
      num+=f->area*(dx*dx+dy*dy);den+=f->area;}
     k=den>0?b0*s[i].m*num/(den*V):0;}
    if(mode==2){double num=0,den=0;
     for(int q=0;q<g->faces;q++){const GfsFvNativeFace*f=g->face+q;const int j=f->j;if(j<0||(f->mirror&&j==i))continue;
      const GfsVarPressureState*sj=j<n?s+j:vp_cyl_state(w,s,j);
      const double dx=vp_sign(f->mirror,0)*sj->v[0]-s[i].v[0],dy=vp_sign(f->mirror,1)*sj->v[1]-s[i].v[1];
      num+=f->area*(dx*dx+dy*dy);den+=f->area*f->distance*f->distance;}
     k=den>0?b0*s[i].m*num/den:0;}
    if(!(k>0))continue;
    const double sx=g->centroid[0],sy=g->centroid[1];
    double gi[2]={-2*sx,-2*sy},stiff=1;
    for(int q=0;q<g->faces;q++){
     const GfsFvNativeFace*f=g->face+q;const int j=f->j;
     if(j<0||(f->mirror&&j==i))continue;      /* solid body or reflecting wall: the face does not move */
     const double A=f->area,d=f->distance,tx=-f->normal[1],ty=f->normal[0];
     const double ax=f->centroid[0]-sx,ay=f->centroid[1]-sy,as=ax*sx+ay*sy,ts=tx*sx+ty*sy,q3=A*A*A/12,pre=2/(V*d);
     const double gj[2]={pre*(A*(f->r[0]-f->centroid[0])*as-q3*tx*ts),pre*(A*(f->r[1]-f->centroid[1])*as-q3*ty*ts)};
     gi[0]+=pre*(A*f->centroid[0]*as+q3*tx*ts);gi[1]+=pre*(A*f->centroid[1]*as+q3*ty*ts);
     stiff+=pre*q3*hypot(sx,sy)/d;      /* rotation of a close pair swings its face: the stiff direction */
     if(j<n){
      const double sg0=vp_sign(f->mirror,0),sg1=vp_sign(f->mirror,1);
      mf[j][0]-=sg0*k*gj[0];mf[j][1]-=sg1*k*gj[1];
      mh[i]+=k*(gj[0]*sg0*s[j].v[0]+gj[1]*sg1*s[j].v[1]);
     }
    }
    mf[i][0]-=k*gi[0];mf[i][1]-=k*gi[1];mh[i]+=k*(gi[0]*s[i].v[0]+gi[1]*s[i].v[1]);
    VP_DT(w->c.cfl*2/sqrt(2*k*stiff/s[i].m));
   }
   for(int i=0;i<n;i++){r[i].force[0]+=mf[i][0];r[i].force[1]+=mf[i][1];c[i].cov_work-=mh[i];}
   free(mf);free(mh);
  }
 }
 vp_J(w,w->kd,w->vd);
 long double power=0,scale=0,energy=0;
 /* 2026-12-02: the per-cell part in parallel (covariant work, rates, step bounds); the sums of the power identity, the
  * heat and the energy are then formed in the serial order from the stored per-cell terms (bitwise the serial loop). */
 /* v223 (2026-12-06): the cylinder mode too (also every patch of the local ticks: its held cells are exterior samples).
  * There the weight power of a cell goes to the exterior sum instead of the power identity; it is stored per cell and
  * subtracted in the serial order. GFS_VAR_TAIL_CYL_SERIAL=1: the serial loop for the cylinder mode. */
 static int tcs=-1;if(tcs<0){const char*e=getenv("GFS_VAR_TAIL_CYL_SERIAL");tcs=(e&&!strcmp(e,"1"))||getenv("GFS_VAR_TRACE_BOX")!=NULL;}
 double*fin=(n>vp_par_min()&&!pair_ledger&&!(w->cylinder&&tcs))?malloc(4*(size_t)n*sizeof(double)):NULL;
 if(fin){
  static int nopair_h=-1;if(nopair_h<0){const char*e=getenv("GFS_VAR_CONTACT_NO_PAIR_FORCE");nopair_h=e&&!strcmp(e,"1");}
  int fbad=0;GfsVarPressureAudit*const a_out=a;
  #pragma omp parallel reduction(|:fbad)
  {
  GfsVarPressureAudit aloc=*a_out;GfsVarPressureAudit*a=&aloc;
  #pragma omp for schedule(static)
  for(int i=0;i<n;i++){
   const GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++){
    const GfsFvNativeFace*f=g->face+k;if(f->j<0)continue;
    double wj=f->j<n?r[f->j].Wdot:0;
    double dpw=face_dp_side(w,s,c,i,g,f,vp_jump_mode(1));
    if(vp_mnm_mode()>=2){double q;if(face_dp_mnm_side(w,s,c,i,g,f,1,&q))dpw=q;}
    c[i].cov_work+=.5*f->area/f->distance*dpw*(r[i].Wdot-wj);
   }
   double heat=r[i].heat;
   if((!w->re_diff && !nopair_h && !(vp_pair_spring()>0) && heat<0)||!isfinite(heat)){fbad=1;continue;}      /* pair spring: the separation returns stored heat */
   r[i].Kdot=(heat-c[i].cov_work)*s[i].K/s[i].U;r[i].entropy_factor=1;
   r[i].Vdot=w->bv[i]+w->vd[i];
   double udot=-s[i].P*r[i].Vdot+heat-c[i].cov_work;
   double phi_rate=w->pw[i]*r[i].Wdot;
   if(!w->cylinder)for(int d=0;d<2;d++)phi_rate+=w->px[i][d]*s[i].v[d];
   fin[4*i]=phi_rate;fin[4*i+1]=udot;
   for(int d=0;d<2;d++)fin[4*i+2+d]=r[i].force[d]*s[i].v[d];
   double h=sqrt(s[i].V);
   VP_DT(w->c.cfl*h/(sqrt(gamma*s[i].P*s[i].V/s[i].m)+h*fabs(r[i].Vdot)/s[i].V));
   VP_SIG(w->c.cfl*h/(sqrt(gamma*s[i].P*s[i].V/s[i].m)+h*fabs(r[i].Vdot)/s[i].V));
  }
  #pragma omp critical(vp_rhs_merge2)
  {a_out->dt=fmin(a_out->dt,aloc.dt);}
  }
  if(fbad){free(fin);free(c);a->failure=46;return 0;}
  for(int i=0;i<n;i++){
   a->heat_sum+=r[i].heat;
   const double phi_rate=fin[4*i],udot=fin[4*i+1];
   if(w->cylinder)external-=phi_rate;
   else{power+=phi_rate;scale+=fabs(phi_rate);}
   power+=udot;scale+=fabs(udot);energy+=s[i].U;
   for(int d=0;d<2;d++){
    double mechanical=fin[4*i+2+d];power+=mechanical;scale+=fabs(mechanical);
    energy+=.5L*s[i].m*s[i].v[d]*s[i].v[d];
   }
  }
  free(fin);
 }else
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;if(f->j<0)continue;
   double wj=f->j<n?r[f->j].Wdot:0;
   double dpw=face_dp_side(w,s,c,i,g,f,vp_jump_mode(1));
   if(vp_mnm_mode()>=2){double q;if(face_dp_mnm_side(w,s,c,i,g,f,1,&q))dpw=q;}
   c[i].cov_work+=.5*f->area/f->distance*dpw*(r[i].Wdot-wj);
  }
  double heat=r[i].heat;
  {static int nopair=-1;if(nopair<0){const char*e=getenv("GFS_VAR_CONTACT_NO_PAIR_FORCE");nopair=e&&!strcmp(e,"1");}
  if((!w->re_diff && !nopair && !(vp_pair_spring()>0) && heat<0)||!isfinite(heat)){free(c);a->failure=46;return 0;}}
  r[i].Kdot=(heat-c[i].cov_work)*s[i].K/s[i].U;r[i].entropy_factor=1;
  r[i].Vdot=w->bv[i]+w->vd[i];
  if(pair_ledger){pair_ledger[i][10]=w->bv[i];pair_ledger[i][11]=w->vd[i];}a->heat_sum+=heat;
  double udot=-s[i].P*r[i].Vdot+heat-c[i].cov_work;
  if(w->cylinder)external-=w->pw[i]*r[i].Wdot;
  else{
   double phi_rate=w->pw[i]*r[i].Wdot;
   for(int d=0;d<2;d++)phi_rate+=w->px[i][d]*s[i].v[d];
   power+=phi_rate;scale+=fabs(phi_rate);
  }
  /* GFS_VAR_TRACE_BOX="x0,x1,y0,y1": DIAGNOSTIC, budget of the cells in the box at every evaluation (2026-12-04, front
   * stagnation point of the viscous cylinder) */
  {static int tb=-1;static double bx[4];static long ev=0;
   if(tb<0){const char*e=getenv("GFS_VAR_TRACE_BOX");tb=e&&sscanf(e,"%lf,%lf,%lf,%lf",bx,bx+1,bx+2,bx+3)==4;}
   if(tb){if(i==0)ev++;
    if(s[i].x[0]>bx[0]&&s[i].x[0]<bx[1]&&s[i].x[1]>bx[2]&&s[i].x[1]<bx[3]){
     fprintf(stderr,"[TRACE] ev %ld n %d i %d x %.6f %.6f v %.5f %.5f m %.4e V %.5e P %.5f U %.5e W %.5e K %.5f | F %.4e %.4e Wdot %.4e heat %.4e visc %.4e cov %.4e bv %.4e vd %.4e udot %.4e\n",
      ev,n,i,s[i].x[0],s[i].x[1],s[i].v[0],s[i].v[1],s[i].m,s[i].V,s[i].P,s[i].U,s[i].W,s[i].K,r[i].force[0],r[i].force[1],r[i].Wdot,heat,w->re_diff>0&&w->visc?w->visc[i][6]:0.,c[i].cov_work,w->bv[i],w->vd[i],udot);
     for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;
      fprintf(stderr,"[TRACE]   face j %d A %.4e d %.4e n %.3f %.3f c %.4e %.4e dWdot %.4e\n",f->j,f->area,f->distance,f->normal[0],f->normal[1],f->centroid[0],f->centroid[1],f->j>=0&&f->j<n?r[i].Wdot-r[f->j].Wdot:0.);}
    }}}
 power+=udot;scale+=fabs(udot);energy+=s[i].U;
  for(int d=0;d<2;d++){
   double mechanical=r[i].force[d]*s[i].v[d];power+=mechanical;scale+=fabs(mechanical);
   energy+=.5L*s[i].m*s[i].v[d]*s[i].v[d];
  }
  double h=sqrt(s[i].V);
  VP_DT(w->c.cfl*h/(sqrt(gamma*s[i].P*s[i].V/s[i].m)+h*fabs(r[i].Vdot)/s[i].V));
  VP_SIG(w->c.cfl*h/(sqrt(gamma*s[i].P*s[i].V/s[i].m)+h*fabs(r[i].Vdot)/s[i].V));
 }
 if(dump_path&&pair_ledger==dump_ledger&&dump_ledger){FILE*fp=fopen(dump_path,"wb");
  if(fp){double nn=n;fwrite(&nn,8,1,fp);
   for(int i=0;i<n;i++){double row[7]={s[i].x[0],s[i].x[1],s[i].v[0],s[i].v[1],s[i].m,s[i].V,s[i].P};fwrite(row,8,7,fp);fwrite(dump_ledger[i],8,12,fp);}
   fclose(fp);}
  pair_ledger=NULL;}
 external+=external_av+(w->cylinder?vp_visc_external:0);w->boundary.external_power=external;w->boundary.external_av_power=external_av;
 a->energy=energy+potential;a->potential=potential;a->power_defect=power-external;a->power_scale=scale+fabsl(external);
 a->min_entropy_factor=1;
 free(hs_S);free(hs_self);
 free(c);
 if(getenv("GFS_VAR_FACE_AUDIT"))fprintf(stderr,"[VAR_FACE_WORK] cap_min=%.17g cap_max=%.17g weight_heat=%.17g heat=%.17g rank_loss=%d defect=%.17g scale=%.17g\n",min_fraction,max_fraction,weight_heat,a->heat_sum,rank_loss,a->power_defect,a->power_scale);
 /* a patch (region mode) is an open system whose rates are used for its inner cells only; the energy of the step is
  * closed by the host (slow part and remainders), so the power identity of the patch itself is not a condition */
 if(!isfinite(a->energy)||!isfinite(a->power_defect)||!(a->dt>0)||(!w->noclip&&fabs(a->power_defect)>2e-9*fmax(a->power_scale,1e-25))){a->failure=12;return 0;}
 if(vp_cell_dt&&vp_bin_cap()>0&&!(trial_dt>0))vp_bin_diag(w,a);
 if(trial_dt>0&&trial_dt>a->dt*(1+1e-12)){w->performance.cfl_early++;return -1;}
 return 1;
}
/* the incidence lists are valid only inside one evaluation (same geometry) */
static int face_response_rhs(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
 GfsVarPressureRate*r,GfsVarPressureAudit*a,double trial_dt){
 vp_incidence(w,s);
 const int ret=face_response_rhs_body(w,s,r,a,trial_dt);
 vp_inc_ok=0;
 return ret;
}
