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
 int n,nz,nf,nx,*row,*col,*fixed;
 double *mat,*work,*rhs,*sol,*lower,*upper,*kin,*rate,*lambda,*diag,*trace,*drive,*peff;
 SharedEdge *edge,*xedge;   /* xedge: faces to prescribed exterior samples (j >= n), weight rate 0 there */
 double *gdot,*sr,*lam,*load;   /* per edge: d(d^2)/dt, (W_i-W_j)/d^2, ownership multiplier; per cell: slip load */
 int *pair,*pairedge;            /* dominant-pair blocks of the local sweeps (partner cell, its edge; -1 = none) */
 double *slipz,*xslipz;          /* metric split: the two impedances of every edge / exterior edge in the slip matrix S */
 long double xheat;              /* exterior share of the slip heat booked by shared_constrained (local closure) */
 int *frow,*fcol;double *fmat;   /* both triangles of the matrix, row by row, for the parallel sweeps (shared_full) */
} SharedGraph;
/* Energy that leaves through faces to prescribed exterior samples in the weight response: the exterior
 * share of the slip heat and the work of the kinematic reaction on the prescribed generators. */
static long double vp_weight_external=0;
/* Fluid volume flux of every cell relative to the motion of its unweighted bisectors, sum_f A_f t_f (t_f = fluid
 * normal velocity at the face minus that of the bisector): with the bisector volume rate w->bv it is the rate of
 * the MATERIAL volume of the cell, dV_mat/dt = sum_f A_f (fluid velocity . n) (gfs_var_material_rate). */
static double *vp_vflux=NULL;static int vp_vflux_n=0;
/* GFS_VAR_VOLUME_GRAPH=1 (same law in 1D/2D/3D; Astra 2026-11-26): the weight rates are solved on the
 * volume operator H = dV/dW = B diag(A/2d) B^T instead of the face-velocity metric D^T (A Z) D.
 *   H w_kin = C t            the cell volume rates equal the reconstructed fluid volume flux,
 *   H p_eff = l = D^T A J    the face-pressure jumps as a cell potential,
 *   H (w - w_kin) = K p_eff  K = B diag(A/Z) B^T: acoustic volume flux A (p_i - p_j)/Z per face,
 * heat p_eff^T K p_eff = sum_f (A/Z)(p_i-p_j)^2 >= 0, and the generator reaction is the transpose of
 * w_kin with face force A (p_eff_i - p_eff_j). l.w = l.w_kin + heat exactly (H symmetric). The cell
 * volumes then change by the flux of the acoustic face velocity t + (p_i-p_j)/Z, as in the Riemann
 * scheme, and no face is weighted by 1/d. No ownership contact in this mode. */
/* GFS_VAR_TRACE_GRAD_FACTOR (kappa, default 1; same law in 1D/2D/3D): weight of the gradient terms of the one-sided
 * velocity traces in the kinematic target of the weight rates. kappa = 1/2 makes the target at the midpoint of two
 * generators the cubic Hermite value (u_i+u_j)/2 + d/8 (u'_i - u'_j), exact for cubic velocity profiles; kappa = 1 (mean
 * of the linear traces) overshoots the curvature term by a factor 2, kappa = 0 (mean of the generator values) misses it. */
/* GFS_VAR_TRACE_SPLIT=1 (TEST 2026-11-30, Fable's candidate A): the kinematic target separates the pair axis from the
 * tangential offset of the face centroid c = s d n + t: along the axis the generator velocities are interpolated
 * linearly (alpha_i = 1-s, alpha_j = s, no gradient: no curvature term), the tangential offset keeps the full
 * gradient of both sides with the same weights (g_i = (1-s) t, g_j = s t). Exact for affine fields for any s and t,
 * objective under rotation; the coefficients are frozen geometry, transposed in kinetic_transpose.inc. */
/* coefficients of the split target in i's coordinates: aj on the jump v_j - v_i, gi / gj the offsets on which the
 * gradients of i / j act. mode 1 (candidate A): linear on the axis; mode 2 (candidate B): cubic Hermite on the axis,
 * h00 = 2s^3-3s^2+1, h01 = 1-h00, h10 = s^3-2s^2+s, h11 = s^3-s^2; both keep the full tangential gradient. */
static void vp_split_coef(int mode,const double*n,const double*c,double d,double*aj,double*gi,double*gj){
 const double an=c[0]*n[0]+c[1]*n[1],sa=an/d,t[2]={c[0]-an*n[0],c[1]-an*n[1]};
 /* mode 2 is a cubic Hermite spline on the pair segment with linear (Taylor) extension outside it: for s < 0 the face
  * takes the linear trace of i, for s > 1 that of j (C1 at s = 0 and 1, affine-exact everywhere, no extrapolated cubic) */
 if(mode==2&&sa<0){*aj=0;for(int k=0;k<2;k++){gi[k]=c[k];gj[k]=0;}return;}
 if(mode==2&&sa>1){*aj=1;for(int k=0;k<2;k++){gi[k]=0;gj[k]=c[k]-n[k]*d;}return;}
 if(mode==2){const double h00=2*sa*sa*sa-3*sa*sa+1,h01=1-h00,h10=sa*sa*sa-2*sa*sa+sa,h11=sa*sa*sa-sa*sa;
  *aj=h01;for(int k=0;k<2;k++){gi[k]=d*h10*n[k]+h00*t[k];gj[k]=d*h11*n[k]+h01*t[k];}return;}
 *aj=sa;for(int k=0;k<2;k++){gi[k]=(1-sa)*t[k];gj[k]=sa*t[k];}
}
/* mode 4 (TEST, Fable consultation 5, rank 1): resolution-blended target. phi = unresolved cubic part of the pair
 * profile, min(1, |m_i+m_j-2D| / (|m_i-D|+|m_j-D|)) with m = n.G.n and D = n.(u_j-u_i)/d (0 if the denominator
 * vanishes); coefficients = (1-phi) Hermite spline (mode 2) + phi linear-trace mean (default). phi is frozen per
 * evaluation and kept per edge (interior: vp_phi_e, exterior: vp_phi_x) for the transpose. */
static double *vp_phi_e=NULL,*vp_phi_x=NULL;static long vp_phi_cap=0;static double vp_phi_cbar=0;
static double vp_phi_pair(const double*n,double d,const double (*Gi)[2],const double (*Gj)[2],int mirror,const double*vi,const double*vj){
 double mi=0,mj=0,D=0;
 for(int a=0;a<2;a++){D+=n[a]*(vp_sign(mirror,a)*vj[a]-vi[a]);for(int b=0;b<2;b++){mi+=n[a]*Gi[a][b]*n[b];mj+=n[a]*vp_sign(mirror,a)*vp_sign(mirror,b)*Gj[a][b]*n[b];}}
 D/=d;double den=fabs(mi-D)+fabs(mj-D);
 /* GFS_VAR_PHI_FLOOR=eps (dimensionless, one value for all tests): the unresolved fraction is measured against
  * eps (|G_i| + |G_j| + cbar/d) as well, so differences at the level of the noise of quiet or cold gas do not count
  * as unresolved (|G| = Frobenius norm; cbar = mean sound speed of the pair, passed in vj[2]) */
 static double eps=-1;if(eps<0){const char*e=getenv("GFS_VAR_PHI_FLOOR");eps=e?atof(e):0;}
 if(eps>0){double gi=0,gj=0;for(int a=0;a<2;a++)for(int b=0;b<2;b++){gi+=Gi[a][b]*Gi[a][b];gj+=Gj[a][b]*Gj[a][b];}
  den+=eps*(sqrt(gi)+sqrt(gj)+vp_phi_cbar/d);}
 return den>0?fmin(1.,fabs(mi+mj-2*D)/den):0.;
}
static void vp_blend_coef(const double*n,const double*c,const double*r,double d,double phi,double*aj,double*gi,double*gj){
 double a2,g2i[2],g2j[2];vp_split_coef(2,n,c,d,&a2,g2i,g2j);
 *aj=(1-phi)*a2+.5*phi;for(int k=0;k<2;k++){gi[k]=(1-phi)*g2i[k]+.5*phi*c[k];gj[k]=(1-phi)*g2j[k]+.5*phi*(c[k]-r[k]);}
}
static int vp_trace_split(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_TRACE_SPLIT");v=e?atoi(e):0;}return v;}
static double vp_trace_grad(void){static double k=-1;if(k<0){const char*e=getenv("GFS_VAR_TRACE_GRAD_FACTOR");k=e?atof(e):1;if(!(k>=0))k=1;}return k;}
static int vp_face_velocity_impedance(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_FACE_VELOCITY_IMPEDANCE");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_HEAT_EXACT=1 (TEST 2026-12-02): the heat of the weight slip is defined as its work l.y; the non-negative cell terms of
 * the sweep decomposition only distribute it (scaled by l.y / sum of terms). The decomposition and l.y agree in exact arithmetic;
 * near-coincident generator pairs (2x2 blocks with conductance ~ 1/d) make them differ by roundoff of order 1e-9. Defects above
 * 1e-6 of the scale still fail. */
static int vp_heat_exact(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_HEAT_EXACT");v=e&&!strcmp(e,"1");}return v;}
static int vp_volume_graph(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_VOLUME_GRAPH");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_METRIC_SPLIT=1 (Astra, second consultation 2026-11-26): the metric K of the kinematic fit
 * and the impedance S of the pressure-jump slip are separate matrices,
 *   R = D^T K D,  L = D^T S D,  R a = D^T K t (a = w_kin),  L b = l,  R y = l,  w = a + b,
 *   heat Q = (Db)^T S (Db) >= 0,  generator reaction F = T^T K D y,  so that l.w = v.F + Q.
 * K carries the geometric factor (GFS_VAR_VOLUME_MATCH), S the acoustic / shock impedance and the
 * uniform factor. On an independent face the slip is then J/Z whatever the pair distance. No ownership
 * contact in this mode (use it with no bound). shared_metric_pass: 0 one matrix with every factor,
 * 1 = K, 2 = S. */
/* GFS_VAR_WEIGHT_LOCAL=1: no global solve. L^-1 of the weight equation is replaced by the local
 * symmetric positive operator B = (1/2) diag(L)^-1 (damped Jacobi; 1/2 because the spectrum of
 * diag(L)^-1 L lies in [0,2], so one face shared by two cells is matched exactly and never overshot):
 *   w_kin = B D^T M t,   y = w - w_kin = B l.
 * The generator reaction stays the transpose of the same map, T^T M D y, so the power identity holds
 * for any symmetric B; the heat is l^T B l = sum_i l_i^2/(2 diag_i) >= 0, deposited in cell i. */
/* GFS_VAR_WEIGHT_LOCAL=m (m >= 1): m damped-Jacobi sweeps from zero with the same factor 1/2,
 * B_m = (1/2) sum_{k<m} (I - diag^-1 L/2)^k diag^-1: symmetric, positive, stencil of m neighbour rings. */
/* HALO EXCHANGE (2026-12-05, distributed blocks). A host that evaluates a block of a mesh distributed over MPI ranks
 * sets a function that overwrites the values of the halo cells in a per-cell array with the values their owners
 * computed. It is called with the increment x of every damped-Jacobi sweep of the local closure (the kinematic rates,
 * the slip of K and of S): the iterates kin and y are sums of these increments, so the cells of the block see the
 * iterates of the whole mesh, and the halo needs the stencil of one sweep instead of m sweeps. NULL (default): nothing
 * is called. The host must make every rank call it equally often (it is a collective exchange). */
static void(*vp_halo_sync)(void*,double*)=NULL;static void*vp_halo_ctx=NULL;
void gfs_var_halo_sync(void(*f)(void*,double*),void*ctx){vp_halo_sync=f;vp_halo_ctx=ctx;}
/* With the exchange the identities of the closure (slip work = deposited heat, l.y = sum of the heat terms) hold for the
 * whole mesh, not for a block: the halo cells carry the iterates of their owners. Their sums then run over the own
 * cells of every rank (own[i] = 1) and are added over the ranks by sum (ctx of gfs_var_halo_sync); the exterior share of
 * the block's outer faces (halo cells only; zero on the periodic whole mesh) is left out. */
static void(*vp_halo_sum)(void*,long double*,int)=NULL;static const unsigned char*vp_halo_own=NULL;
void gfs_var_halo_reduce(void(*sum)(void*,long double*,int),const unsigned char*own){vp_halo_sum=sum;vp_halo_own=own;}
/* ABORT (2026-12-06): a host callback that learns that another rank's evaluation failed sets this flag instead of
 * exchanging; the sweeps stop and the closure returns failure, so every rank leaves the evaluation together. */
static int vp_halo_abort=0;
void gfs_var_halo_abort(int v){vp_halo_abort=v;}
int gfs_var_halo_aborted(void){return vp_halo_abort;}
/* v230 (2026-12-06, patches of the local ticks across ranks): a patch is an open region, its outer faces to the held
 * cells carry a share of the slip heat (xheat of local_slip). With the exchange that share is summed over the exterior
 * faces of the OWN cells of every rank (vp_xheat_own, set by the last local_slip) and added over the ranks as a fourth
 * sum; the identity is then l.y = heat + exterior share, as for a patch on one rank. For the block of the whole
 * periodic mesh the own cells have no exterior face and the fourth sum is zero (the formulas below reduce to the
 * earlier ones, bit for bit). */
static long double vp_xheat_own=0;
static void vp_closure_sums(int n,const double*load,const double*y,const double*heat,long double out[4]){
 long double a=0,b=0,c=0;
 for(int i=0;i<n;i++){if(vp_halo_own&&!vp_halo_own[i])continue;a+=load[i]*y[i];b+=heat[i];c+=fabs(load[i]*y[i]);}
 out[0]=a;out[1]=b;out[2]=c;out[3]=vp_xheat_own;if(vp_halo_sum)vp_halo_sum(vp_halo_ctx,out,4);
}
static int vp_weight_local(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WEIGHT_LOCAL");v=e?atoi(e):0;if(v<0)v=0;}return v;}
static int vp_no_kinematic(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_NO_KINEMATIC");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_METRIC_SPLIT=2 (2026-11-29, local closure only): the fit metric K is the complete single matrix of
 * the default (every factor, also the pair impedance); the slip matrix S is the same without the d/chord factor. */
/* GFS_VAR_METRIC_SPLIT=3 (DIAGNOSTIC 2026-11-29): as 2, but the slip matrix keeps the factor where it is above one,
 * max(1, d/chord): acoustic contact speed for close pairs, the stiffer default face for pairs further apart than
 * their chord. Separates which side of the factor the 2D Noh result responds to. */
static int vp_metric_split(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_METRIC_SPLIT");v=e?atoi(e):0;if(v<0||v>3)v=0;}return v;}
static int shared_metric_pass=0;
void gfs_var_face_horizon(GfsVarPressureWorkspace*w,double h){if(w)w->face_horizon=h;}
static int shared_order(const void *a,const void*b){
 const int i=((const SharedEntry*)a)->j,j=((const SharedEntry*)b)->j;return (i>j)-(i<j);
}
static void shared_free(SharedGraph*g){
 free(g->row);free(g->col);free(g->fixed);free(g->mat);free(g->work);
 free(g->rhs);free(g->sol);free(g->lower);free(g->upper);free(g->kin);
 free(g->rate);free(g->lambda);free(g->diag);free(g->trace);free(g->drive);free(g->edge);free(g->peff);free(g->xedge);
 free(g->gdot);free(g->sr);free(g->lam);free(g->load);free(g->pair);free(g->pairedge);free(g->slipz);free(g->xslipz);
 free(g->frow);free(g->fcol);free(g->fmat);
}
static int shared_make_serial(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
                       FaceShapeCell*c,SharedGraph*g){
 int n=w->c.n,ne=w->row[n];g->n=n;
 #define SH_ALLOC(p,num) g->p=vp_calloc((size_t)(num),sizeof(*g->p));if(!g->p)return 0
 SH_ALLOC(row,n+1);SH_ALLOC(col,ne+n);SH_ALLOC(mat,ne+n);SH_ALLOC(work,ne+n);
 SH_ALLOC(fixed,n);SH_ALLOC(rhs,2*n);SH_ALLOC(sol,2*n);SH_ALLOC(lower,n);SH_ALLOC(upper,n);
 SH_ALLOC(kin,n);SH_ALLOC(rate,n);SH_ALLOC(lambda,n);SH_ALLOC(diag,n);SH_ALLOC(trace,n);
 SH_ALLOC(drive,n);SH_ALLOC(edge,ne);SH_ALLOC(peff,n);
 SH_ALLOC(gdot,ne+1);SH_ALLOC(sr,ne+1);SH_ALLOC(lam,ne+1);SH_ALLOC(load,n);SH_ALLOC(pair,n);SH_ALLOC(pairedge,n);
 {int nxe=0;
  #pragma omp parallel for schedule(static) reduction(+:nxe) if(n>vp_par_min())
  for(int i=0;i<n;i++)for(int k=0;k<w->mesh.geometry[i].faces;k++)nxe+=w->mesh.geometry[i].face[k].j>=n;
  SH_ALLOC(xedge,nxe+1);SH_ALLOC(slipz,2*ne+2);SH_ALLOC(xslipz,2*nxe+2);}
 #undef SH_ALLOC
 double h=w->face_horizon;
 if(vp_vflux_n<n){free(vp_vflux);vp_vflux=malloc((size_t)n*sizeof(double));vp_vflux_n=vp_vflux?n:0;if(!vp_vflux)return 0;}
 if(shared_metric_pass!=2)memset(vp_vflux,0,(size_t)n*sizeof(double));
 for(int i=0;i<n;i++){
  c[i].cap_motion=0;g->lower[i]=-HUGE_VAL;g->upper[i]=HUGE_VAL;
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  SharedEntry entry[geom->faces+1];int cnt=0;
  g->row[i]=g->nz;g->col[g->nz++]=i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<=i)continue;
   /* A prescribed exterior sample (j >= n) is a neighbour with given state and weight rate 0: the face
    * keeps the same impedance, kinematic target and pressure load as an interior face, only the
    * unknown of the far side is absent (it anchors the weight of cell i). */
   const int ext=j>=n;const GfsVarPressureState*sj=ext?vp_cyl_state(w,s,j):s+j;
   /* GFS_VAR_VOLUME_MATCH=1 (same law in 1D/2D/3D, h=V^(1/D)): face impedance scaled by d/h_pair,
    * M = A*Z*d/h in D^T M D (w-w_kin) = D^T A J. EMPIRICAL (2026-11-26): it changes the acoustic
    * compliance of a face (slip = (h/d) J/Z instead of the acoustic Riemann J/Z) and the weight each
    * face has in the kinematic fit. The earlier "volume matching" reading is wrong: it balances an
    * impedance-weighted divergence, and the instantaneous Vdot/V residual of the Gresho shear zone
    * rises (0.34 -> 0.88). Gresho is insensitive to an O(1) factor on it (0.5, 1, 2: L1 1.228, 1.234,
    * 1.238 %), 2D Sedov is not (radial density L1 f=1 3.93 %, f=2 2.46 %; f=0.5 runs away). */
   static int volume_match=-1;if(volume_match<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH");volume_match=e?atoi(e):0;}
   /* GFS_VAR_VOLUME_MATCH_FACTOR (default 1): robustness check of the O(1) convention only. */
   static double vmf=-1;if(vmf<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH_FACTOR");vmf=e?atof(e):1;if(!(vmf>0))vmf=1;}
   /* GFS_VAR_WEIGHT_IMPEDANCE_FACTOR (default 1): DIAGNOSTIC, uniform factor on the face impedance of
    * the weight equation (no d/h), to separate "less pressure-jump slip" from the d/h scaling.
    * GFS_VAR_VOLUME_MATCH=2: d over the mean chord of the two cells along the face normal,
    * l_i(n) = V_i / (1/2 sum_f' A_f' |n_f'.n|), instead of d/sqrt(V): a compressed slab keeps the
    * plane-wave impedance A*Z on its thin and on its long faces, a close pair in shear is softened. */
   static double wif=-1;if(wif<0){const char*e=getenv("GFS_VAR_WEIGHT_IMPEDANCE_FACTOR");wif=e?atof(e):1;if(!(wif>0))wif=1;}
   double hp=.5*(sqrt(s[i].V)+sqrt(sj->V));
   if(volume_match==2){
    double si=0,sjn=0;
    for(int q=0;q<geom->faces;q++)si+=geom->face[q].area*fabs(geom->face[q].normal[0]*f->normal[0]+geom->face[q].normal[1]*f->normal[1]);
    if(ext){if(si>0)hp=2*s[i].V/si;}   /* the sample has no cell geometry: the chord of cell i on both sides */
    else{
     const GfsFvGeometry*gj=w->mesh.geometry+j;
     for(int q=0;q<gj->faces;q++)sjn+=gj->face[q].area*fabs(gj->face[q].normal[0]*f->normal[0]+gj->face[q].normal[1]*f->normal[1]);
     if(si>0&&sjn>0)hp=s[i].V/si+s[j].V/sjn;   /* 1/2 (2V_i/si + 2V_j/sj) */
    }
   }
   /* GFS_VAR_VOLUME_MATCH_CLAMP (TEST 2026-11-30): 1 = the factor of the kinematic fit is min(1, d/chord) (a close
    * pair is softened, no face is stiffer than the acoustic impedance); 2 = max(1, d/chord) (the other half). */
   static int vclamp=-1;if(vclamp<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH_CLAMP");vclamp=e?atoi(e):0;}
   const double vfac=vclamp==1?fmin(1.,vmf*f->distance/hp):vclamp==2?fmax(1.,vmf*f->distance/hp):vmf*f->distance/hp;
   const double vm=(shared_metric_pass==1?1:wif)*(volume_match&&shared_metric_pass!=2?vfac
                    :volume_match&&shared_metric_pass==2&&vp_metric_split()==3?fmax(1.,vmf*f->distance/hp):1);
   /* GFS_VAR_WEIGHT_SHOCK_IMPEDANCE=1: the impedance of each cell at this face is the mass flux of
    * the wave that the total face pressure p* = pbar + q (mean of the two reconstructed traces plus the
    * pair viscosity, the pressure of the momentum equation) drives into it: the exact Riemann wave
    * function of the trace pressure (vp_wave_impedance), rho*c in the limit of no jump. A cold cell
    * reached by a shock then resists with rho0*D instead of its vanishing rho*c. =2: without q. */
   double fi=1,fj=1;
   if(vp_shock_impedance()&&shared_metric_pass!=1){
    double pi=s[i].P,pj=sj->P;
    for(int t=0;t<2;t++){pi+=c[i].gradp[t]*(f->centroid[t]-geom->centroid[t]);
     if(!ext)pj+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);}
    const double q=vp_shock_impedance()==1&&vp_faceq&&!f->mirror?vp_faceq[vp_faceq_off[i]+k]:0,ps=.5*(pi+pj)+q;
    fi=vp_wave_impedance(w->c.gamma,ps,pi);fj=vp_wave_impedance(w->c.gamma,ps,pj);
   }
   double zi=vm*fi*sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V);
   double zj=vm*fj*sqrt(w->c.gamma*sj->P*sj->m/sj->V);
   /* the same impedances with the factor of the slip matrix (what a second assembly with shared_metric_pass = 2
    * computes), kept per edge so that the slip graph is derived without assembling twice (shared_slip_graph) */
   const double vms=wif*(volume_match&&vp_metric_split()==3?fmax(1.,vmf*f->distance/hp):1);
   double zis=vms*fi*sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V);
   double zjs=vms*fj*sqrt(w->c.gamma*sj->P*sj->m/sj->V);
   if(vp_weight_pair_impedance()&&shared_metric_pass!=1){
    const double rhoi=s[i].m/s[i].V,rhoj=sj->m/sj->V,ci=sqrt(w->c.gamma*s[i].P/rhoi),cj=sqrt(w->c.gamma*sj->P/rhoj);
    const double delta=vp_facedelta&&!f->mirror?vp_facedelta[vp_faceq_off[i]+k]:0;double Zi,Zj;
    vp_pair_Z(delta,w->c.gamma,rhoi,rhoj,ci,cj,&Zi,&Zj);zi=vm*Zi;zj=vm*Zj;zis=vms*Zi;zjs=vms*Zj;
   }
   /* GFS_VAR_WEIGHT_UNIFORM_Z=z0 (DIAGNOSTIC 2026-11-27): every cell has the same impedance z0 in the weight graph.
    * The single matrix D^T M D serves the kinematic fit and the pressure slip; with M ~ rho c the kinematic fit of
    * a purely geometric quantity is weighted by the fluid state. This switch removes that weighting to test
    * whether it drives the weight growth seen where neighbours differ in density (Kepler taper, KH, RT). */
   {static double uz=-1;if(uz<0){const char*e=getenv("GFS_VAR_WEIGHT_UNIFORM_Z");uz=e?atof(e):0;if(!(uz>0))uz=0;}
    if(uz>0){zi=vm*uz;zj=vm*uz;zis=vms*uz;zjs=vms*uz;}}
   /* GFS_VAR_KIN_GEOM (compiled default since 2026-12-01 via the defaults table, =0 restores the impedance-weighted fit; tested 2026-11-30, volume-graph direction with the local closure): the metric of the KINEMATIC
    * fit is geometric, without the impedances (=1: A d/lbar, =2: A); the pressure-jump slip keeps the acoustic
    * impedances (zis, zjs). A uniform scale of K does not change the kinematic rates. */
   {static int kg=-1;if(kg<0){const char*e=getenv("GFS_VAR_KIN_GEOM");kg=e?atoi(e):0;}
    if(kg==1){zi=vm;zj=vm;}else if(kg==2){zi=zj=1;}}
   /* GFS_VAR_OWNERSHIP_BARRIER=1 (experiment 2026-11-27, parameter-free): the face between i and j cannot be
    * displaced beyond either generator, s = (W_i - W_j)/d^2 in (-1,1). Its impedance in the weight equation is
    * divided by (1 - s^2): the slip mobility of the face vanishes as it reaches a generator, and the pair then
    * follows the kinematic target only. Same symmetric positive operator, heat and reaction as before (one
    * factor on M). Motivation: cylinder wake, runs/JOBS.txt (an under-pressured cell lost all its territory to
    * its neighbours by slip and became an empty Laguerre cell). */
   {static int barrier=-1;if(barrier<0){const char*e=getenv("GFS_VAR_OWNERSHIP_BARRIER");barrier=e&&!strcmp(e,"1");}
    /* one-sided (as in 1D): only a pressure jump that pushes the face further towards the generator it is
     * approaching is resisted; a jump of the opposite sign moves it back freely */
    if(barrier&&shared_metric_pass!=1&&!f->mirror){
     const double sr=(s[i].W-sj->W)/(f->distance*f->distance);
     double jump=s[i].P+face_dp(geom,f,c+i)-sj->P;
     if(!ext)for(int t=0;t<2;t++)jump-=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
     if(sr*jump>0){const double room=fmax(1-sr*sr,1e-6);zi/=room;zj/=room;zis/=room;zjs/=room;}
    }}
   const int vg=vp_volume_graph();
   const double Z=f->area*(zi+zj),inv=0.5/f->distance,K=vg?f->area*inv:Z*inv*inv;
   if(!(K>0&&isfinite(K)))return 0;
   if(ext){
    if(vg||(vp_metric_split()&&!vp_weight_local()))return 0;   /* the local metric split handles exterior faces */
    g->xslipz[2*g->nx]=zis;g->xslipz[2*g->nx+1]=zjs;
    g->xedge[g->nx++]=(SharedEdge){i,j,f,zi,zj};g->diag[i]+=K;
   }else{
    double gd=0;for(int a=0;a<2;a++)gd+=2*f->r[a]*(vp_sign(f->mirror,a)*s[j].v[a]-s[i].v[a]);
    g->gdot[g->nf]=gd;g->sr[g->nf]=f->mirror?0:(s[i].W-s[j].W)/(f->distance*f->distance);
    g->slipz[2*g->nf]=zis;g->slipz[2*g->nf+1]=zjs;
    g->edge[g->nf++]=(SharedEdge){i,j,f,zi,zj};entry[cnt++]=(SharedEntry){j,K};
    g->diag[i]+=K;g->diag[j]+=K;
   }
   /* Fluid trace minus the unweighted part of the moving bisector.
    * Evaluate in i's frame so a uniform velocity cancels directly. */
   /* GFS_VAR_FACE_VELOCITY_IMPEDANCE=1 (same law in 1D/2D/3D): the fluid normal velocity at the face
    * is the acoustic Riemann contact velocity (z_i u_i + z_j u_j)/(z_i+z_j) of the two one-sided
    * reconstructions instead of their arithmetic mean. Equal for equal impedances; at a cold|hot
    * face the interface moves with the high-impedance side. kinetic_transpose.inc uses the same
    * weights. */
   const double li=vp_face_velocity_impedance()?zi/(zi+zj):.5,lj=1-li;
   double relative_normal=0;
   if(vp_trace_split()){
    double aj,gi[2],gj[2];
    if(vp_trace_split()==4||vp_trace_split()==5){
     const long need=(long)g->nf+g->nx+16;if(vp_phi_cap<need){vp_phi_cap=2*need;vp_phi_e=realloc(vp_phi_e,vp_phi_cap*sizeof(double));vp_phi_x=realloc(vp_phi_x,vp_phi_cap*sizeof(double));}
     /* mode 5 (TEST): the face keeps the linear-trace target where the pair viscosity of this face dissipates
      * (q > 0: an unresolved compression), the Hermite spline elsewhere; no new constant */
     vp_phi_cbar=.5*(sqrt(w->c.gamma*s[i].P*s[i].V/s[i].m)+sqrt(w->c.gamma*sj->P*sj->V/sj->m));
     const double phi=ext?1.:vp_trace_split()==5?((vp_faceq&&vp_faceq[vp_faceq_off[i]+k]>0)?1.:0.)
                     :vp_phi_pair(f->normal,f->distance,c[i].gradv,c[j].gradv,f->mirror,s[i].v,sj->v);
     if(ext)vp_phi_x[g->nx-1]=phi;else vp_phi_e[g->nf-1]=phi;
     vp_blend_coef(f->normal,f->centroid,f->r,f->distance,phi,&aj,gi,gj);
    }else vp_split_coef(vp_trace_split(),f->normal,f->centroid,f->distance,&aj,gi,gj);
    for(int a=0;a<2;a++){
     double jump=vp_sign(f->mirror,a)*sj->v[a]-s[i].v[a];
     double ti=0,tj=aj*jump;
     for(int d=0;d<2;d++){
      ti+=c[i].gradv[a][d]*gi[d];
      if(!ext)tj+=vp_sign(f->mirror,a)*vp_sign(f->mirror,d)*c[j].gradv[a][d]*gj[d];
     }
     relative_normal+=f->normal[a]*(ti+tj)-(f->r[a]-f->centroid[a])*jump/f->distance;
    }
   }else
   for(int a=0;a<2;a++){
    double jump=vp_sign(f->mirror,a)*sj->v[a]-s[i].v[a];
    double ti=0,tj=jump;
    for(int d=0;d<2;d++){
     ti+=vp_trace_grad()*c[i].gradv[a][d]*f->centroid[d];
     if(!ext)tj+=vp_trace_grad()*vp_sign(f->mirror,a)*vp_sign(f->mirror,d)*c[j].gradv[a][d]*(f->centroid[d]-f->r[d]);   /* samples are piecewise constant */
    }
    relative_normal+=f->normal[a]*(li*ti+lj*tj)-(f->r[a]-f->centroid[a])*jump/f->distance;
   }
   double load=vg?f->area*relative_normal:Z*inv*relative_normal;
   if(!f->mirror){vp_vflux[i]+=f->area*relative_normal;if(!ext)vp_vflux[j]-=f->area*relative_normal;}
   g->trace[i]+=load;if(!ext)g->trace[j]-=load;
  }
  qsort(entry,cnt,sizeof(*entry),shared_order);
  for(int k=0;k<cnt;k++){
   if(k&&entry[k].j==entry[k-1].j)g->mat[g->nz-1]-=entry[k].k;
   else{g->mat[g->nz]=-entry[k].k;g->col[g->nz++]=entry[k].j;}
  }
 }
 g->row[n]=g->nz;
 /* GFS_VAR_NO_KINEMATIC=1 (experiment, 2026-11-27): no kinematic target for the weights. The weight rate is
  * the pressure-jump slip alone, w_dot = B l (contact relaxation with heat l^T B l >= 0); the faces otherwise
  * move as bisectors of the generators. There is then no map from velocities to weight rates and no reaction
  * on the generators (kinetic_trace_transpose is skipped). Motivation: in sustained shear the kinematic
  * target transports the face offsets with the fluid (d(Wi-Wj)/dt contains 2 (Wi-Wj) n.S.n) and the weights
  * grow with the strain; in a cold disc nothing restores them (Kepler, runs/JOBS.txt). */
 for(int i=0;i<n;i++){
  if(!(g->diag[i]>0))return 0;
  if(vp_no_kinematic())g->trace[i]=0;
  g->mat[g->row[i]]=g->diag[i];g->drive[i]=g->trace[i]+c[i].drive;
 }
 /* Fixed-weight variational (GFS_VAR_FIXED_WEIGHT=1), same as the 3D LAG3D_VAR_FIXED_WEIGHT:
  * removing both loads gives rate = kin = 0, so the weights keep their stored values. */
 {static int fixed_weight=-1;
  if(fixed_weight<0){const char*e=getenv("GFS_VAR_FIXED_WEIGHT");fixed_weight=e&&!strcmp(e,"1");
   if(fixed_weight)fprintf(stderr,"[var2d] GFS_VAR_FIXED_WEIGHT=1: weight loads removed\n");}
  if(fixed_weight){memset(g->trace,0,(size_t)g->n*sizeof(*g->trace));memset(g->drive,0,(size_t)g->n*sizeof(*g->drive));}}
 return 1;
}
/* 2026-12-02: shared_make with the face loop in parallel. Each face (j > i) is evaluated once by the thread of its
 * cell i into slot t (serial edge numbering kept); the sums over faces (diag, trace, volume flux, matrix rows) are
 * then formed in the serial order, so the graph is bitwise the one of shared_make_serial. GFS_VAR_SERIAL_MAKE=1 or
 * the trace-split modes 4/5 (which grow a shared buffer) use the serial routine. */
static int shared_make_par(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
                       FaceShapeCell*c,SharedGraph*g){
 {static int sm=-1;if(sm<0){const char*e=getenv("GFS_VAR_SERIAL_MAKE");sm=e&&!strcmp(e,"1");}
  if(sm||w->c.n<=vp_par_min()||vp_trace_split()==4||vp_trace_split()==5)return shared_make_serial(w,s,c,g);}
 int n=w->c.n,ne=w->row[n];g->n=n;
 #define SH_ALLOC(p,num) g->p=vp_calloc((size_t)(num),sizeof(*g->p));if(!g->p)return 0
 SH_ALLOC(row,n+1);SH_ALLOC(col,ne+n);SH_ALLOC(mat,ne+n);SH_ALLOC(work,ne+n);
 SH_ALLOC(fixed,n);SH_ALLOC(rhs,2*n);SH_ALLOC(sol,2*n);SH_ALLOC(lower,n);SH_ALLOC(upper,n);
 SH_ALLOC(kin,n);SH_ALLOC(rate,n);SH_ALLOC(lambda,n);SH_ALLOC(diag,n);SH_ALLOC(trace,n);
 SH_ALLOC(drive,n);SH_ALLOC(edge,ne);SH_ALLOC(peff,n);
 SH_ALLOC(gdot,ne+1);SH_ALLOC(sr,ne+1);SH_ALLOC(lam,ne+1);SH_ALLOC(load,n);SH_ALLOC(pair,n);SH_ALLOC(pairedge,n);
 {int nxe=0;
  #pragma omp parallel for schedule(static) reduction(+:nxe) if(n>vp_par_min())
  for(int i=0;i<n;i++)for(int k=0;k<w->mesh.geometry[i].faces;k++)nxe+=w->mesh.geometry[i].face[k].j>=n;
  SH_ALLOC(xedge,nxe+1);SH_ALLOC(slipz,2*ne+2);SH_ALLOC(xslipz,2*nxe+2);}
 #undef SH_ALLOC
 double h=w->face_horizon;
 if(vp_vflux_n<n){free(vp_vflux);vp_vflux=malloc((size_t)n*sizeof(double));vp_vflux_n=vp_vflux?n:0;if(!vp_vflux)return 0;}
 if(shared_metric_pass!=2)memset(vp_vflux,0,(size_t)n*sizeof(double));

 static int volume_match=-1;if(volume_match<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH");volume_match=e?atoi(e):0;}
 static double vmf=-1;if(vmf<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH_FACTOR");vmf=e?atof(e):1;if(!(vmf>0))vmf=1;}
 static double wif=-1;if(wif<0){const char*e=getenv("GFS_VAR_WEIGHT_IMPEDANCE_FACTOR");wif=e?atof(e):1;if(!(wif>0))wif=1;}
 static int vclamp=-1;if(vclamp<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH_CLAMP");vclamp=e?atoi(e):0;}
 static double uz=-1;if(uz<0){const char*e=getenv("GFS_VAR_WEIGHT_UNIFORM_Z");uz=e?atof(e):0;if(!(uz>0))uz=0;}
 static int kg=-1;if(kg<0){const char*e=getenv("GFS_VAR_KIN_GEOM");kg=e?atoi(e):0;}
 static int barrier=-1;if(barrier<0){const char*e=getenv("GFS_VAR_OWNERSHIP_BARRIER");barrier=e&&!strcmp(e,"1");}
 (void)vp_shock_impedance();(void)vp_weight_pair_impedance();(void)vp_face_velocity_impedance();(void)vp_trace_grad();
 (void)vp_metric_split();(void)vp_weight_local();(void)vp_volume_graph();(void)vp_no_kinematic();
 int*toff=malloc((size_t)(n+1)*sizeof(int)),*eoff=malloc((size_t)(n+1)*sizeof(int)),*xoff=malloc((size_t)(n+1)*sizeof(int));
 if(!toff||!eoff||!xoff){free(toff);free(eoff);free(xoff);return 0;}
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++){const GfsFvGeometry*geom=w->mesh.geometry+i;int a=0,e=0,x=0;
  for(int k=0;k<geom->faces;k++){const int j=geom->face[k].j;if(j<=i)continue;a++;if(j>=n)x++;else e++;}
  toff[i+1]=a;eoff[i+1]=e;xoff[i+1]=x;}
 toff[0]=0;eoff[0]=g->nf;xoff[0]=g->nx;
 for(int i=0;i<n;i++){toff[i+1]+=toff[i];eoff[i+1]+=eoff[i];xoff[i+1]+=xoff[i];}
 const int nt=toff[n];
 double*pK=malloc((size_t)(nt+1)*sizeof(double)),*pload=malloc((size_t)(nt+1)*sizeof(double)),*pflux=malloc((size_t)(nt+1)*sizeof(double));
 if(!pK||!pload||!pflux){free(toff);free(eoff);free(xoff);free(pK);free(pload);free(pflux);return 0;}
 int bad=0;
 #pragma omp parallel for schedule(static) reduction(|:bad)
 for(int i=0;i<n;i++){
  c[i].cap_motion=0;g->lower[i]=-HUGE_VAL;g->upper[i]=HUGE_VAL;
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  int t=toff[i]-1,ei=eoff[i]-1,xi=xoff[i]-1;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<=i)continue;
   t++;if(j>=n)xi++;else ei++;
   const int ext=j>=n;const GfsVarPressureState*sj=ext?vp_cyl_state(w,s,j):s+j;
   /* GFS_VAR_VOLUME_MATCH=1 (same law in 1D/2D/3D, h=V^(1/D)): face impedance scaled by d/h_pair,
    * M = A*Z*d/h in D^T M D (w-w_kin) = D^T A J. EMPIRICAL (2026-11-26): it changes the acoustic
    * compliance of a face (slip = (h/d) J/Z instead of the acoustic Riemann J/Z) and the weight each
    * face has in the kinematic fit. The earlier "volume matching" reading is wrong: it balances an
    * impedance-weighted divergence, and the instantaneous Vdot/V residual of the Gresho shear zone
    * rises (0.34 -> 0.88). Gresho is insensitive to an O(1) factor on it (0.5, 1, 2: L1 1.228, 1.234,
    * 1.238 %), 2D Sedov is not (radial density L1 f=1 3.93 %, f=2 2.46 %; f=0.5 runs away). */
   
   /* GFS_VAR_VOLUME_MATCH_FACTOR (default 1): robustness check of the O(1) convention only. */
   
   /* GFS_VAR_WEIGHT_IMPEDANCE_FACTOR (default 1): DIAGNOSTIC, uniform factor on the face impedance of
    * the weight equation (no d/h), to separate "less pressure-jump slip" from the d/h scaling.
    * GFS_VAR_VOLUME_MATCH=2: d over the mean chord of the two cells along the face normal,
    * l_i(n) = V_i / (1/2 sum_f' A_f' |n_f'.n|), instead of d/sqrt(V): a compressed slab keeps the
    * plane-wave impedance A*Z on its thin and on its long faces, a close pair in shear is softened. */
   
   double hp=.5*(sqrt(s[i].V)+sqrt(sj->V));
   if(volume_match==2){
    double si=0,sjn=0;
    for(int q=0;q<geom->faces;q++)si+=geom->face[q].area*fabs(geom->face[q].normal[0]*f->normal[0]+geom->face[q].normal[1]*f->normal[1]);
    if(ext){if(si>0)hp=2*s[i].V/si;}   /* the sample has no cell geometry: the chord of cell i on both sides */
    else{
     const GfsFvGeometry*gj=w->mesh.geometry+j;
     for(int q=0;q<gj->faces;q++)sjn+=gj->face[q].area*fabs(gj->face[q].normal[0]*f->normal[0]+gj->face[q].normal[1]*f->normal[1]);
     if(si>0&&sjn>0)hp=s[i].V/si+s[j].V/sjn;   /* 1/2 (2V_i/si + 2V_j/sj) */
    }
   }
   /* GFS_VAR_VOLUME_MATCH_CLAMP (TEST 2026-11-30): 1 = the factor of the kinematic fit is min(1, d/chord) (a close
    * pair is softened, no face is stiffer than the acoustic impedance); 2 = max(1, d/chord) (the other half). */
   
   const double vfac=vclamp==1?fmin(1.,vmf*f->distance/hp):vclamp==2?fmax(1.,vmf*f->distance/hp):vmf*f->distance/hp;
   const double vm=(shared_metric_pass==1?1:wif)*(volume_match&&shared_metric_pass!=2?vfac
                    :volume_match&&shared_metric_pass==2&&vp_metric_split()==3?fmax(1.,vmf*f->distance/hp):1);
   /* GFS_VAR_WEIGHT_SHOCK_IMPEDANCE=1: the impedance of each cell at this face is the mass flux of
    * the wave that the total face pressure p* = pbar + q (mean of the two reconstructed traces plus the
    * pair viscosity, the pressure of the momentum equation) drives into it: the exact Riemann wave
    * function of the trace pressure (vp_wave_impedance), rho*c in the limit of no jump. A cold cell
    * reached by a shock then resists with rho0*D instead of its vanishing rho*c. =2: without q. */
   double fi=1,fj=1;
   if(vp_shock_impedance()&&shared_metric_pass!=1){
    double pi=s[i].P,pj=sj->P;
    for(int t=0;t<2;t++){pi+=c[i].gradp[t]*(f->centroid[t]-geom->centroid[t]);
     if(!ext)pj+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);}
    const double q=vp_shock_impedance()==1&&vp_faceq&&!f->mirror?vp_faceq[vp_faceq_off[i]+k]:0,ps=.5*(pi+pj)+q;
    fi=vp_wave_impedance(w->c.gamma,ps,pi);fj=vp_wave_impedance(w->c.gamma,ps,pj);
   }
   double zi=vm*fi*sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V);
   double zj=vm*fj*sqrt(w->c.gamma*sj->P*sj->m/sj->V);
   /* the same impedances with the factor of the slip matrix (what a second assembly with shared_metric_pass = 2
    * computes), kept per edge so that the slip graph is derived without assembling twice (shared_slip_graph) */
   const double vms=wif*(volume_match&&vp_metric_split()==3?fmax(1.,vmf*f->distance/hp):1);
   double zis=vms*fi*sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V);
   double zjs=vms*fj*sqrt(w->c.gamma*sj->P*sj->m/sj->V);
   if(vp_weight_pair_impedance()&&shared_metric_pass!=1){
    const double rhoi=s[i].m/s[i].V,rhoj=sj->m/sj->V,ci=sqrt(w->c.gamma*s[i].P/rhoi),cj=sqrt(w->c.gamma*sj->P/rhoj);
    const double delta=vp_facedelta&&!f->mirror?vp_facedelta[vp_faceq_off[i]+k]:0;double Zi,Zj;
    vp_pair_Z(delta,w->c.gamma,rhoi,rhoj,ci,cj,&Zi,&Zj);zi=vm*Zi;zj=vm*Zj;zis=vms*Zi;zjs=vms*Zj;
   }
   /* GFS_VAR_WEIGHT_UNIFORM_Z=z0 (DIAGNOSTIC 2026-11-27): every cell has the same impedance z0 in the weight graph.
    * The single matrix D^T M D serves the kinematic fit and the pressure slip; with M ~ rho c the kinematic fit of
    * a purely geometric quantity is weighted by the fluid state. This switch removes that weighting to test
    * whether it drives the weight growth seen where neighbours differ in density (Kepler taper, KH, RT). */
   {
    if(uz>0){zi=vm*uz;zj=vm*uz;zis=vms*uz;zjs=vms*uz;}}
   /* GFS_VAR_KIN_GEOM (compiled default since 2026-12-01 via the defaults table, =0 restores the impedance-weighted fit; tested 2026-11-30, volume-graph direction with the local closure): the metric of the KINEMATIC
    * fit is geometric, without the impedances (=1: A d/lbar, =2: A); the pressure-jump slip keeps the acoustic
    * impedances (zis, zjs). A uniform scale of K does not change the kinematic rates. */
   {
    if(kg==1){zi=vm;zj=vm;}else if(kg==2){zi=zj=1;}}
   /* GFS_VAR_OWNERSHIP_BARRIER=1 (experiment 2026-11-27, parameter-free): the face between i and j cannot be
    * displaced beyond either generator, s = (W_i - W_j)/d^2 in (-1,1). Its impedance in the weight equation is
    * divided by (1 - s^2): the slip mobility of the face vanishes as it reaches a generator, and the pair then
    * follows the kinematic target only. Same symmetric positive operator, heat and reaction as before (one
    * factor on M). Motivation: cylinder wake, runs/JOBS.txt (an under-pressured cell lost all its territory to
    * its neighbours by slip and became an empty Laguerre cell). */
   {
    /* one-sided (as in 1D): only a pressure jump that pushes the face further towards the generator it is
     * approaching is resisted; a jump of the opposite sign moves it back freely */
    if(barrier&&shared_metric_pass!=1&&!f->mirror){
     const double sr=(s[i].W-sj->W)/(f->distance*f->distance);
     double jump=s[i].P+face_dp(geom,f,c+i)-sj->P;
     if(!ext)for(int t=0;t<2;t++)jump-=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
     if(sr*jump>0){const double room=fmax(1-sr*sr,1e-6);zi/=room;zj/=room;zis/=room;zjs/=room;}
    }}
   const int vg=vp_volume_graph();
   const double Z=f->area*(zi+zj),inv=0.5/f->distance,K=vg?f->area*inv:Z*inv*inv;
   if(!(K>0&&isfinite(K))){bad=1;continue;}
   if(ext){
    if(vg||(vp_metric_split()&&!vp_weight_local())){bad=1;continue;}
    g->xslipz[2*xi]=zis;g->xslipz[2*xi+1]=zjs;
    g->xedge[xi]=(SharedEdge){i,j,f,zi,zj};
   }else{
    double gd=0;for(int a=0;a<2;a++)gd+=2*f->r[a]*(vp_sign(f->mirror,a)*s[j].v[a]-s[i].v[a]);
    g->gdot[ei]=gd;g->sr[ei]=f->mirror?0:(s[i].W-s[j].W)/(f->distance*f->distance);
    g->slipz[2*ei]=zis;g->slipz[2*ei+1]=zjs;
    g->edge[ei]=(SharedEdge){i,j,f,zi,zj};
   }
   pK[t]=K;
   /* Fluid trace minus the unweighted part of the moving bisector.
    * Evaluate in i's frame so a uniform velocity cancels directly. */
   /* GFS_VAR_FACE_VELOCITY_IMPEDANCE=1 (same law in 1D/2D/3D): the fluid normal velocity at the face
    * is the acoustic Riemann contact velocity (z_i u_i + z_j u_j)/(z_i+z_j) of the two one-sided
    * reconstructions instead of their arithmetic mean. Equal for equal impedances; at a cold|hot
    * face the interface moves with the high-impedance side. kinetic_transpose.inc uses the same
    * weights. */
   const double li=vp_face_velocity_impedance()?zi/(zi+zj):.5,lj=1-li;
   double relative_normal=0;
   if(vp_trace_split()){
    double aj,gi[2],gj[2];
    if(vp_trace_split()==4||vp_trace_split()==5){
     const long need=(long)g->nf+g->nx+16;if(vp_phi_cap<need){vp_phi_cap=2*need;vp_phi_e=realloc(vp_phi_e,vp_phi_cap*sizeof(double));vp_phi_x=realloc(vp_phi_x,vp_phi_cap*sizeof(double));}
     /* mode 5 (TEST): the face keeps the linear-trace target where the pair viscosity of this face dissipates
      * (q > 0: an unresolved compression), the Hermite spline elsewhere; no new constant */
     vp_phi_cbar=.5*(sqrt(w->c.gamma*s[i].P*s[i].V/s[i].m)+sqrt(w->c.gamma*sj->P*sj->V/sj->m));
     const double phi=ext?1.:vp_trace_split()==5?((vp_faceq&&vp_faceq[vp_faceq_off[i]+k]>0)?1.:0.)
                     :vp_phi_pair(f->normal,f->distance,c[i].gradv,c[j].gradv,f->mirror,s[i].v,sj->v);
     if(ext)vp_phi_x[xi]=phi;else vp_phi_e[ei]=phi;
     vp_blend_coef(f->normal,f->centroid,f->r,f->distance,phi,&aj,gi,gj);
    }else vp_split_coef(vp_trace_split(),f->normal,f->centroid,f->distance,&aj,gi,gj);
    for(int a=0;a<2;a++){
     double jump=vp_sign(f->mirror,a)*sj->v[a]-s[i].v[a];
     double ti=0,tj=aj*jump;
     for(int d=0;d<2;d++){
      ti+=c[i].gradv[a][d]*gi[d];
      if(!ext)tj+=vp_sign(f->mirror,a)*vp_sign(f->mirror,d)*c[j].gradv[a][d]*gj[d];
     }
     relative_normal+=f->normal[a]*(ti+tj)-(f->r[a]-f->centroid[a])*jump/f->distance;
    }
   }else
   for(int a=0;a<2;a++){
    double jump=vp_sign(f->mirror,a)*sj->v[a]-s[i].v[a];
    double ti=0,tj=jump;
    for(int d=0;d<2;d++){
     ti+=vp_trace_grad()*c[i].gradv[a][d]*f->centroid[d];
     if(!ext)tj+=vp_trace_grad()*vp_sign(f->mirror,a)*vp_sign(f->mirror,d)*c[j].gradv[a][d]*(f->centroid[d]-f->r[d]);   /* samples are piecewise constant */
    }
    relative_normal+=f->normal[a]*(li*ti+lj*tj)-(f->r[a]-f->centroid[a])*jump/f->distance;
   }
   double load=vg?f->area*relative_normal:Z*inv*relative_normal;
   pflux[t]=relative_normal;pload[t]=load;
  }
 }
 if(bad){free(toff);free(eoff);free(xoff);free(pK);free(pload);free(pflux);return 0;}
 if(vp_inc_ok&&n==w->c.n){   /* rows and per-cell sums in parallel, each in the serial order (incidence lists) */
  const long T=vp_fo[n];
  int*tix=malloc((size_t)(T+1)*sizeof(int)),*ucnt=malloc((size_t)(n+1)*sizeof(int));SharedEntry*ent=malloc((size_t)(nt+1)*sizeof(SharedEntry));
  if(!tix||!ucnt||!ent){free(tix);free(ucnt);free(ent);free(toff);free(eoff);free(xoff);free(pK);free(pload);free(pflux);return 0;}
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++){
   const GfsFvGeometry*geom=w->mesh.geometry+i;int t=toff[i],cnt=0;SharedEntry*e=ent+toff[i];
   for(int k=0;k<geom->faces;k++){const int j=geom->face[k].j;
    if(j<=i){tix[vp_fo[i]+k]=-1;continue;}
    tix[vp_fo[i]+k]=t;if(j<n)e[cnt++]=(SharedEntry){j,pK[t]};t++;}
   qsort(e,cnt,sizeof(*e),shared_order);
   int u=0;for(int k=0;k<cnt;k++)if(!(k&&e[k].j==e[k-1].j))u++;
   ucnt[i]=u;
  }
  const int nz0=g->nz;
  {int z=nz0;for(int i=0;i<n;i++){g->row[i]=z;z+=1+ucnt[i];}g->nz=z;}
  g->nf=eoff[n];g->nx=xoff[n];
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++){
   int z=g->row[i];g->col[z++]=i;const SharedEntry*e=ent+toff[i];const int cnt=(eoff[i+1]-eoff[i]);
   for(int k=0;k<cnt;k++){
    if(k&&e[k].j==e[k-1].j)g->mat[z-1]-=e[k].k;
    else{g->mat[z]=-e[k].k;g->col[z++]=e[k].j;}
   }
  }
  #pragma omp parallel for schedule(static)
  for(int t=0;t<n;t++)for(long q=vp_io[t];q<vp_io[t+1];q++){
   const long sl=vp_inc[q]>>2;const int role=(int)(vp_inc[q]&3),i=vp_own[sl],tx=tix[sl];if(tx<0)continue;
   const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-vp_fo[i]);
   const double relative_normal=pflux[tx];
   if(role&1){g->diag[t]+=pK[tx];if(!f->mirror)vp_vflux[t]+=f->area*relative_normal;g->trace[t]+=pload[tx];}
   else{g->diag[t]+=pK[tx];if(!f->mirror)vp_vflux[t]-=f->area*relative_normal;g->trace[t]-=pload[tx];}
  }
  free(tix);free(ucnt);free(ent);
 }else
 for(int i=0;i<n;i++){   /* the sums in the serial order */
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  SharedEntry entry[geom->faces+1];int cnt=0,t=toff[i];
  g->row[i]=g->nz;g->col[g->nz++]=i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<=i)continue;
   const int ext=j>=n;const double K=pK[t];
   if(ext){g->nx++;g->diag[i]+=K;}
   else{g->nf++;entry[cnt++]=(SharedEntry){j,K};g->diag[i]+=K;g->diag[j]+=K;}
   {const double relative_normal=pflux[t];if(!f->mirror){vp_vflux[i]+=f->area*relative_normal;if(!ext)vp_vflux[j]-=f->area*relative_normal;}}
   g->trace[i]+=pload[t];if(!ext)g->trace[j]-=pload[t];
   t++;
  }
  qsort(entry,cnt,sizeof(*entry),shared_order);
  for(int k=0;k<cnt;k++){
   if(k&&entry[k].j==entry[k-1].j)g->mat[g->nz-1]-=entry[k].k;
   else{g->mat[g->nz]=-entry[k].k;g->col[g->nz++]=entry[k].j;}
  }
 }
 free(toff);free(eoff);free(xoff);free(pK);free(pload);free(pflux);
 g->row[n]=g->nz;
 /* GFS_VAR_NO_KINEMATIC=1 (experiment, 2026-11-27): no kinematic target for the weights. The weight rate is
  * the pressure-jump slip alone, w_dot = B l (contact relaxation with heat l^T B l >= 0); the faces otherwise
  * move as bisectors of the generators. There is then no map from velocities to weight rates and no reaction
  * on the generators (kinetic_trace_transpose is skipped). Motivation: in sustained shear the kinematic
  * target transports the face offsets with the fluid (d(Wi-Wj)/dt contains 2 (Wi-Wj) n.S.n) and the weights
  * grow with the strain; in a cold disc nothing restores them (Kepler, runs/JOBS.txt). */
 {const int nokin=vp_no_kinematic();int dbad=0;
  #pragma omp parallel for schedule(static) reduction(|:dbad) if(n>vp_par_min())
  for(int i=0;i<n;i++){
   if(!(g->diag[i]>0)){dbad=1;continue;}
   if(nokin)g->trace[i]=0;
   g->mat[g->row[i]]=g->diag[i];g->drive[i]=g->trace[i]+c[i].drive;
  }
  if(dbad)return 0;}
 /* Fixed-weight variational (GFS_VAR_FIXED_WEIGHT=1), same as the 3D LAG3D_VAR_FIXED_WEIGHT:
  * removing both loads gives rate = kin = 0, so the weights keep their stored values. */
 {static int fixed_weight=-1;
  if(fixed_weight<0){const char*e=getenv("GFS_VAR_FIXED_WEIGHT");fixed_weight=e&&!strcmp(e,"1");
   if(fixed_weight)fprintf(stderr,"[var2d] GFS_VAR_FIXED_WEIGHT=1: weight loads removed\n");}
  if(fixed_weight){memset(g->trace,0,(size_t)g->n*sizeof(*g->trace));memset(g->drive,0,(size_t)g->n*sizeof(*g->drive));}}
 return 1;
}
/* GFS_VAR_CHECK_MAKE=1 (TEST): build the graph both ways and report the first difference */
static int shared_make(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
                       FaceShapeCell*c,SharedGraph*g){
 static int ck=-1;if(ck<0){const char*e=getenv("GFS_VAR_CHECK_MAKE");ck=e&&!strcmp(e,"1");}
 if(!ck)return shared_make_par(w,s,c,g);
 SharedGraph gs=*g;const int n=w->c.n;
 const int okp=shared_make_par(w,s,c,g);
 double*vf=malloc((size_t)n*sizeof(double));memcpy(vf,vp_vflux,(size_t)n*sizeof(double));
 if(shared_metric_pass==2){/* vflux accumulates on top: restore the input of the parallel call is not possible; compare graph only */}
 const int oks=shared_make_serial(w,s,c,&gs);
 static long calls=0;calls++;
 #define CK(cond,...) if(!(cond)){fprintf(stderr,"[CHECK_MAKE] call %ld pass %d: " ,calls,shared_metric_pass);fprintf(stderr,__VA_ARGS__);fprintf(stderr,"\n");goto out;}
 CK(okp==oks,"ok %d %d",okp,oks);
 if(okp){
  CK(g->nz==gs.nz&&g->nf==gs.nf&&g->nx==gs.nx,"counts nz %d %d nf %d %d nx %d %d",g->nz,gs.nz,g->nf,gs.nf,g->nx,gs.nx);
  for(int i=0;i<=n;i++)CK(g->row[i]==gs.row[i],"row %d",i);
  for(int k=0;k<g->nz;k++){CK(g->col[k]==gs.col[k],"col %d",k);CK(g->mat[k]==gs.mat[k],"mat %d %.17g %.17g",k,g->mat[k],gs.mat[k]);}
  for(int i=0;i<n;i++){CK(g->diag[i]==gs.diag[i],"diag %d %.17g %.17g",i,g->diag[i],gs.diag[i]);CK(g->trace[i]==gs.trace[i],"trace %d %.17g %.17g",i,g->trace[i],gs.trace[i]);
   CK(g->drive[i]==gs.drive[i],"drive %d",i);CK(shared_metric_pass==2||vf[i]==vp_vflux[i],"vflux %d %.17g %.17g",i,vf[i],vp_vflux[i]);}
  for(int k=0;k<g->nf;k++){CK(g->edge[k].i==gs.edge[k].i&&g->edge[k].j==gs.edge[k].j&&g->edge[k].f==gs.edge[k].f&&g->edge[k].left_z==gs.edge[k].left_z&&g->edge[k].right_z==gs.edge[k].right_z,"edge %d",k);
   CK(g->gdot[k]==gs.gdot[k]&&g->sr[k]==gs.sr[k]&&g->slipz[2*k]==gs.slipz[2*k]&&g->slipz[2*k+1]==gs.slipz[2*k+1],"edge data %d",k);}
 }
 out:
 #undef CK
 shared_free(&gs);free(vf);return okp;
}
static void shared_L(const SharedGraph*g,const double*x,double*y){
 memset(y,0,(size_t)g->n*sizeof(*y));
 for(int i=0;i<g->n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){
  int j=g->col[k];double a=(-g->mat[k])*(x[i]-x[j]);y[i]+=a;y[j]-=a;
 }
}
/* GFS_VAR_PAIR_BLOCK=1 (2026-11-27): dominant-pair blocks in the local sweeps. An edge whose conductance K is
 * more than half of the diagonal of BOTH its cells (a close pair: K ~ 1/d^2) makes point relaxation useless for
 * the common weight of the two cells (each sweep moves it by res/diag with diag ~ K). Such a pair is relaxed as a
 * 2x2 block: D_b = block diagonal, T = I - D_b^-1 L/2, B_m = (1/2) sum_{k<m} T^k D_b^-1. At most one such edge per
 * cell (it carries more than half of the diagonal), no parameter. B_m stays symmetric positive and
 *   l^T y = (1/2) sum_k h_k,  h_2j = x^T D_b x,  h_2j+1 = (1/2) [ sum_other K (x_i + x_j)^2 + sum_block K (x_i - x_j)^2 ],
 * every term non-negative and local. */
static int vp_pair_block(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_PAIR_BLOCK");v=e&&!strcmp(e,"1");}return v;}
/* Both triangles of the matrix row by row (2026-11-30), so that a sweep can be computed row-wise in parallel. The
 * entries of row t are stored in the order in which the serial edge loop
 *   for i: for k in row i (j = col[k] > i): res[i] -= mat[k] y[j]; res[j] -= mat[k] y[i]
 * reaches res[t]: first the lower neighbours i < t in ascending i, then the upper ones in column order. Summing a
 * row in this order gives the same bits as the serial loop. */
static int shared_full_serial(SharedGraph*g){
 if(g->frow)return 1;
 const int n=g->n,m=2*(g->nz-n);
 g->frow=calloc((size_t)n+2,sizeof(int));g->fcol=malloc((size_t)(m+1)*sizeof(int));g->fmat=malloc((size_t)(m+1)*sizeof(double));
 int *pos=malloc((size_t)(n+1)*sizeof(int));
 if(!g->frow||!g->fcol||!g->fmat||!pos){free(pos);return 0;}
 for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){g->frow[i+1]++;g->frow[g->col[k]+1]++;}
 for(int i=0;i<n;i++){g->frow[i+1]+=g->frow[i];pos[i]=g->frow[i];}
 for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){const int j=g->col[k];g->fcol[pos[j]]=i;g->fmat[pos[j]++]=g->mat[k];}
 for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){g->fcol[pos[i]]=g->col[k];g->fmat[pos[i]++]=g->mat[k];}
 free(pos);return 1;
}
/* 2026-12-02: the same two-triangle rows built in parallel; the lower neighbours of row t are the cells i < t whose
 * face points at t (incidence lists), ascending, each with the entry of row i for column t (same order and values). */
static int shared_full(SharedGraph*g){
 if(g->frow)return 1;
 const int n=g->n;
 if(!vp_inc_ok||n!=vp_inc_n||n<=vp_par_min())return shared_full_serial(g);
 int*low=malloc((size_t)(n+1)*sizeof(int));if(!low)return shared_full_serial(g);
 #pragma omp parallel for schedule(static)
 for(int t=0;t<n;t++){int c=0,last=-1;
  for(long q=vp_io[t];q<vp_io[t+1];q++){if((vp_inc[q]&3)!=2)continue;const int i=vp_own[vp_inc[q]>>2];if(i<t&&i!=last){c++;last=i;}}
  low[t]=c;}
 const int m=2*(g->nz-n);
 g->frow=calloc((size_t)n+2,sizeof(int));g->fcol=malloc((size_t)(m+1)*sizeof(int));g->fmat=malloc((size_t)(m+1)*sizeof(double));
 if(!g->frow||!g->fcol||!g->fmat){free(low);return 0;}
 for(int t=0;t<n;t++)g->frow[t+1]=g->frow[t]+low[t]+(g->row[t+1]-g->row[t]-1);
 int bad=0;
 if(g->frow[n]!=m)bad=1;
 if(!bad){
  #pragma omp parallel for schedule(static) reduction(|:bad)
  for(int t=0;t<n;t++){int p=g->frow[t],last=-1;
   for(long q=vp_io[t];q<vp_io[t+1];q++){if((vp_inc[q]&3)!=2)continue;const int i=vp_own[vp_inc[q]>>2];if(!(i<t&&i!=last))continue;last=i;
    int lo=g->row[i]+1,hi=g->row[i+1]-1,at=-1;
    while(lo<=hi){const int mid=(lo+hi)/2;if(g->col[mid]==t){at=mid;break;}if(g->col[mid]<t)lo=mid+1;else hi=mid-1;}
    if(at<0){bad=1;break;}
    g->fcol[p]=i;g->fmat[p++]=g->mat[at];}
   for(int k=g->row[t]+1;k<g->row[t+1];k++){g->fcol[p]=g->col[k];g->fmat[p++]=g->mat[k];}
   if(p!=g->frow[t+1])bad=1;
  }
 }
 free(low);
 if(bad){free(g->frow);free(g->fcol);free(g->fmat);g->frow=NULL;g->fcol=NULL;g->fmat=NULL;return shared_full_serial(g);}
 return 1;
}
/* res = b - diag u - (off-diagonal part) u, row-wise in parallel; same bits as the serial edge loop */
/* GFS_VAR_CENTROID_FIT=lambda (2026-12-07, closure (D) of Docs/GENERATOR_VELOCITY_CLOSURE_2026-12-07.md; default 0 = off).
 * The kinematic weight rates a minimise, besides the face term sum_f M_f (face speed - fluid speed)^2, the centroid term
 *   sum_i omega_i | cdot_i(v, a) - v_i |^2 ,   cdot_i = g0_i + v_i + sum_f beta_if (a_i - a_j) ,
 *   beta_if = A_f (c_f - c_i) / (2 d_f V_i) ,   g0_i = (centroid velocity of cell i from the generator motion alone) - v_i ,
 *   omega_i = lambda 2 V_i diag_i   (diag_i = sum of the face stiffnesses M_f / 4 d_f^2 of the cell: same units as the face term).
 * Normal equations (K + N^T omega N) a = t - N^T omega g0, solved by the same damped-Jacobi sweeps: the operator is added to
 * shared_residual for the fit graph, its absolute row sum to the diagonal (the sweeps stay contractive). Local closure with
 * the metric split only (K-stage heat is not used there). The reaction of g0 on the generators is in fraction.inc. */
static const SharedGraph*vp_cen_g=NULL;static int vp_cen_have=0,vp_cen_cap=0;static long vp_cen_fcap=0;
static double *vp_cen_cb=NULL;
static double(*vp_cen_b)[2]=NULL,*vp_cen_w=NULL,(*vp_cen_g0)[2]=NULL,(*vp_cen_z)[2]=NULL;static const long*vp_cen_fo=NULL;static const GfsFvGeometry*vp_cen_geom=NULL;
static double vp_cen_lambda(void){static double v=-1;if(v<0){const char*e=getenv("GFS_VAR_CENTROID_FIT");v=e?atof(e):0;if(!(v>0)||!isfinite(v))v=0;}return v;}
/* z_i = omega_i (g_i + sum_f beta_if (u_i - u_j)) (u may be NULL: z = omega g) */
static void vp_cen_forward(int n,const double*u,const double(*gv)[2],double(*z)[2]){
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++){const GfsFvGeometry*g=vp_cen_geom+i;double q0=gv?gv[i][0]:0,q1=gv?gv[i][1]:0;
  if(u&&vp_cen_w[i]>0)for(int k=0;k<g->faces;k++){const long sl=vp_cen_fo[i]+k;const int j=g->face[k].j;if(vp_cen_b[sl][0]==0&&vp_cen_b[sl][1]==0)continue;
   const double du=u[i]-u[j];q0+=vp_cen_b[sl][0]*du;q1+=vp_cen_b[sl][1]*du;}
  z[i][0]=vp_cen_w[i]*q0;z[i][1]=vp_cen_w[i]*q1;}
}
/* out_i += sign * (N^T z)_i ; with absolute != 0: out_i += sum of |N_ri| z_r[0] (row-sum bound, z_r[0] = scalar) */
static void vp_cen_adjoint(int n,const double(*z)[2],double sign,int absolute,double*out){
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int t=0;t<n;t++){double acc=0;
  for(long q=vp_io[t];q<vp_io[t+1];q++){const long sl=vp_inc[q]>>2;const int role=(int)(vp_inc[q]&3),i=vp_own[sl];
   const double b0=vp_cen_b[sl][0],b1=vp_cen_b[sl][1];if(b0==0&&b1==0)continue;
   if(absolute){const double nb=hypot(b0,b1);if(role&1)acc+=nb*z[t][0];if(role&2)acc+=nb*z[i][0];}
   else{if(role&1)acc+=b0*z[t][0]+b1*z[t][1];if(role&2)acc-=b0*z[i][0]+b1*z[i][1];}}
  out[t]+=sign*acc;}
}
static void shared_residual(const SharedGraph*g,const double*b,const double*u,double*res){
 const int n=g->n;
 if(g==vp_cen_g){      /* fit graph with the centroid term: res = b - K u - N^T omega N u */
  vp_cen_forward(n,u,NULL,vp_cen_z);
  #pragma omp parallel for schedule(static) if(n>vp_par_min())
  for(int i=0;i<n;i++){double r=b[i]-(g->diag[i]-vp_cen_cb[i])*u[i];for(int k=g->frow[i];k<g->frow[i+1];k++)r-=g->fmat[k]*u[g->fcol[k]];res[i]=r;}
  /* g->diag was raised by the row-sum bound vp_cen_cb of N^T omega N (block solve); K's own diagonal is diag - cb */
  vp_cen_adjoint(n,vp_cen_z,-1.,0,res);
  return;}
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++){
  double r=b[i]-g->diag[i]*u[i];
  for(int k=g->frow[i];k<g->frow[i+1];k++)r-=g->fmat[k]*u[g->fcol[k]];
  res[i]=r;
 }
}
static double shared_edge_K(const SharedEdge e){const double d=e.f->distance;return e.f->area*(e.left_z+e.right_z)/(4*d*d);}
static void shared_pairs(SharedGraph*g){
 #pragma omp parallel for schedule(static) if(g->n>vp_par_min())
 for(int i=0;i<g->n;i++){g->pair[i]=-1;g->pairedge[i]=-1;}
 if(!vp_pair_block())return;
 /* 2026-12-02: the test K > diag/2 in parallel; the greedy assignment then visits the candidates in edge order */
 unsigned char*cand=g->nf>vp_par_min()?malloc((size_t)g->nf):NULL;
 if(cand){
  #pragma omp parallel for schedule(static)
  for(int k=0;k<g->nf;k++){const SharedEdge e=g->edge[k];const double K=shared_edge_K(e);
   cand[k]=!(e.i==e.j||!(K>.5*fmax(g->diag[e.i],g->diag[e.j])));}
 }
 for(int k=0;k<g->nf;k++){
  if(cand&&!(k&7)&&k+8<=g->nf){unsigned long long z;memcpy(&z,cand+k,8);if(!z){k+=7;continue;}}
  const SharedEdge e=g->edge[k];
  if(cand){if(!cand[k])continue;}
  else{const double K=shared_edge_K(e);if(e.i==e.j||!(K>.5*fmax(g->diag[e.i],g->diag[e.j])))continue;}
  if(g->pair[e.i]>=0||g->pair[e.j]>=0)continue;
  g->pair[e.i]=e.j;g->pair[e.j]=e.i;g->pairedge[e.i]=g->pairedge[e.j]=k;
 }
 free(cand);
}
/* x = D_b^-1 res */
static void shared_block_solve(const SharedGraph*g,const double*res,double*x){
 #pragma omp parallel for schedule(static) if(g->n>vp_par_min())
 for(int i=0;i<g->n;i++){
  const int j=g->pair[i];
  if(j<0){x[i]=res[i]/g->diag[i];continue;}
  if(j<i)continue;
  const double K=shared_edge_K(g->edge[g->pairedge[i]]),di=g->diag[i],dj=g->diag[j],det=di*dj-K*K;
  x[i]=(dj*res[i]+K*res[j])/det;x[j]=(K*res[i]+di*res[j])/det;
 }
}
/* Slip graph of the metric split from the assembled graph g: same faces, the impedances g->slipz. It is what
 * shared_make gives with shared_metric_pass = 2 (same expressions, same order), without the chords, impedances
 * and loads being evaluated a second time. Only what local_slip and shared_pairs read is filled. */
static int shared_slip_graph_serial(const SharedGraph*g,SharedGraph*g2){
 const int n=g->n;
 #define SL_ALLOC(p,num) g2->p=vp_calloc((size_t)(num),sizeof(*g2->p));if(!g2->p)return 0
 SL_ALLOC(row,n+1);SL_ALLOC(col,g->nz+1);SL_ALLOC(mat,g->nz+1);SL_ALLOC(diag,n);SL_ALLOC(edge,g->nf+1);SL_ALLOC(xedge,g->nx+1);
 SL_ALLOC(rhs,2*n);SL_ALLOC(sol,2*n);SL_ALLOC(peff,n);SL_ALLOC(load,n);SL_ALLOC(pair,n);SL_ALLOC(pairedge,n);
 #undef SL_ALLOC
 g2->n=n;g2->nf=g->nf;g2->nx=g->nx;g2->nz=g->nz;
 memcpy(g2->row,g->row,(size_t)(n+1)*sizeof(int));memcpy(g2->col,g->col,(size_t)g->nz*sizeof(int));
 for(int k=0;k<g->nx;k++){
  SharedEdge e=g->xedge[k];e.left_z=g->xslipz[2*k];e.right_z=g->xslipz[2*k+1];g2->xedge[k]=e;
  const double Z=e.f->area*(e.left_z+e.right_z),inv=0.5/e.f->distance,K=Z*inv*inv;
  if(!(K>0&&isfinite(K)))return 0;
  g2->diag[e.i]+=K;
 }
 int e0=0;
 for(int i=0;i<n;i++){
  int cnt=0,e1=e0;while(e1<g->nf&&g->edge[e1].i==i)e1++;
  SharedEntry entry[e1-e0+1];
  for(int k=e0;k<e1;k++){
   SharedEdge e=g->edge[k];e.left_z=g->slipz[2*k];e.right_z=g->slipz[2*k+1];g2->edge[k]=e;
   const double Z=e.f->area*(e.left_z+e.right_z),inv=0.5/e.f->distance,K=Z*inv*inv;
   if(!(K>0&&isfinite(K)))return 0;
   entry[cnt++]=(SharedEntry){e.j,K};g2->diag[i]+=K;g2->diag[e.j]+=K;
  }
  qsort(entry,cnt,sizeof(*entry),shared_order);
  int nz=g->row[i]+1;
  for(int k=0;k<cnt;k++){
   if(k&&entry[k].j==entry[k-1].j)g2->mat[nz-1]-=entry[k].k;
   else{if(nz>=g->row[i+1]||g->col[nz]!=entry[k].j)return 0;g2->mat[nz++]=-entry[k].k;}
  }
  if(nz!=g->row[i+1])return 0;
  e0=e1;
 }
 if(e0!=g->nf)return 0;
 for(int i=0;i<n;i++){if(!(g2->diag[i]>0))return 0;g2->mat[g2->row[i]]=g2->diag[i];}
 return 1;
}
/* 2026-12-02: rows of the slip graph per row in parallel, diagonals gathered per cell in edge order (incidence lists) */
static int shared_slip_graph(const SharedGraph*g,SharedGraph*g2){
 const int n=g->n;
 {static int xs=-1;if(xs<0){const char*e=getenv("GFS_VAR_SLIP_EXT_SERIAL");xs=e&&!strcmp(e,"1");}
  if(!vp_inc_ok||n!=vp_inc_n||(g->nx&&xs)||n<=vp_par_min())return shared_slip_graph_serial(g,g2);}
 #define SL_ALLOC(p,num) g2->p=vp_calloc((size_t)(num),sizeof(*g2->p));if(!g2->p)return 0
 SL_ALLOC(row,n+1);SL_ALLOC(col,g->nz+1);SL_ALLOC(mat,g->nz+1);SL_ALLOC(diag,n);SL_ALLOC(edge,g->nf+1);SL_ALLOC(xedge,g->nx+1);
 SL_ALLOC(rhs,2*n);SL_ALLOC(sol,2*n);SL_ALLOC(peff,n);SL_ALLOC(load,n);SL_ALLOC(pair,n);SL_ALLOC(pairedge,n);
 #undef SL_ALLOC
 g2->n=n;g2->nf=g->nf;g2->nx=g->nx;g2->nz=g->nz;
 memcpy(g2->row,g->row,(size_t)(n+1)*sizeof(int));memcpy(g2->col,g->col,(size_t)g->nz*sizeof(int));
 /* v223 (2026-12-06): faces to prescribed exterior samples (the cylinder, and every patch of the local ticks) no longer
  * send the whole routine to the serial one. They add to the diagonal of their cell before any edge does, in their
  * order, as in the serial routine. GFS_VAR_SLIP_EXT_SERIAL=1: the serial routine. */
 for(int k=0;k<g->nx;k++){
  SharedEdge e=g->xedge[k];e.left_z=g->xslipz[2*k];e.right_z=g->xslipz[2*k+1];g2->xedge[k]=e;
  const double Z=e.f->area*(e.left_z+e.right_z),inv=0.5/e.f->distance,K=Z*inv*inv;
  if(!(K>0&&isfinite(K)))return 0;
  g2->diag[e.i]+=K;
 }
 const long T=vp_fo[n];int*ek=malloc((size_t)(T+1)*sizeof(int));if(!ek)return 0;
 int bad=0;
 #pragma omp parallel for schedule(static)
 for(long q=0;q<T;q++)ek[q]=-1;
 #pragma omp parallel for schedule(static) reduction(|:bad)
 for(int k=0;k<g->nf;k++){SharedEdge e=g->edge[k];const long d=e.f-vp_inc_geom[e.i].face;
  if(d<0||d>=vp_inc_geom[e.i].faces){bad=1;continue;}ek[vp_fo[e.i]+d]=k;
  e.left_z=g->slipz[2*k];e.right_z=g->slipz[2*k+1];g2->edge[k]=e;
  const double Z=e.f->area*(e.left_z+e.right_z),inv=0.5/e.f->distance,K=Z*inv*inv;
  if(!(K>0&&isfinite(K)))bad=1;}
 if(bad){free(ek);return 0;}
 #pragma omp parallel for schedule(static) reduction(|:bad)
 for(int i=0;i<n;i++){
  const int nfc=vp_inc_geom[i].faces;SharedEntry entry[nfc+1];int cnt=0;
  for(int q=0;q<nfc;q++){const int k=ek[vp_fo[i]+q];if(k<0)continue;
   const SharedEdge e=g2->edge[k];const double Z=e.f->area*(e.left_z+e.right_z),inv=0.5/e.f->distance,K=Z*inv*inv;
   entry[cnt++]=(SharedEntry){e.j,K};}
  qsort(entry,cnt,sizeof(*entry),shared_order);
  int nz=g->row[i]+1;
  for(int k=0;k<cnt;k++){
   if(k&&entry[k].j==entry[k-1].j)g2->mat[nz-1]-=entry[k].k;
   else{if(nz>=g->row[i+1]||g->col[nz]!=entry[k].j){bad=1;break;}g2->mat[nz++]=-entry[k].k;}
  }
  if(!bad&&nz!=g->row[i+1])bad=1;
 }
 if(bad){free(ek);return 0;}
 #pragma omp parallel for schedule(static)
 for(int t=0;t<n;t++)for(long q=vp_io[t];q<vp_io[t+1];q++){const int k=ek[vp_inc[q]>>2];if(k<0)continue;
  const SharedEdge e=g2->edge[k];if(e.i!=t&&e.j!=t)continue;
  const double Z=e.f->area*(e.left_z+e.right_z),inv=0.5/e.f->distance,K=Z*inv*inv;g2->diag[t]+=K;}
 free(ek);
 for(int i=0;i<n;i++){if(!(g2->diag[i]>0))return 0;g2->mat[g2->row[i]]=g2->diag[i];}
 return 1;
}
/* m sweeps of the slip problem for a given load: y = B_m load with the non-negative heat decomposition
 *   load^T y = (1/2) sum_k h_k,  h_2j = sum_i diag_i x_j,i^2,  h_2j+1 = sum_f (K_f/2)(x_j,i + x_j,j)^2
 * (cell terms to their cell, face terms to the two cells by impedance, the exterior share to *xheat). */
static void local_slip_serial(const SharedGraph*g,int sweeps,const double*load,double*res,double*x,double*y,double*heat,long double*xheat){
 const int n=g->n;long double xh=0,xo=0;
 for(int i=0;i<n;i++){y[i]=0;heat[i]=0;}
 for(int it=0;it<sweeps;it++){
  if(g->frow)shared_residual(g,load,y,res);
  else{
   for(int i=0;i<n;i++)res[i]=load[i]-g->diag[i]*y[i];
   for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){
    int j=g->col[k];res[i]-=g->mat[k]*y[j];res[j]-=g->mat[k]*y[i];
   }
  }
  shared_block_solve(g,res,x);
  if(vp_halo_sync){vp_halo_sync(vp_halo_ctx,x);if(vp_halo_abort)break;}
  #pragma omp parallel for schedule(static) if(n>vp_par_min())
  for(int i=0;i<n;i++)y[i]+=.5*x[i];   /* x = x_it */
  if(2*it<sweeps)for(int i=0;i<n;i++){
   const int j=g->pair[i];
   if(j<0){heat[i]+=.5*g->diag[i]*x[i]*x[i];continue;}
   const SharedEdge e=g->edge[g->pairedge[i]];const double K=shared_edge_K(e),Z=e.left_z+e.right_z;
   heat[i]+=.5*(g->diag[i]-K)*x[i]*x[i];
   if(i<j){const double hp=.5*K*(x[i]-x[j])*(x[i]-x[j]);heat[e.i]+=hp*e.left_z/Z;heat[e.j]+=hp*e.right_z/Z;}
  }
  if(2*it+1<sweeps)for(int k=0;k<g->nf;k++){
   SharedEdge e=g->edge[k];const double Z=e.left_z+e.right_z,d=e.f->distance;
   const double q=g->pairedge[e.i]==k?x[e.i]-x[e.j]:x[e.i]+x[e.j];
   const double hf=.5*.5*e.f->area*Z/(4*d*d)*q*q;
   heat[e.i]+=hf*e.left_z/Z;heat[e.j]+=hf*e.right_z/Z;
  }
  if(2*it+1<sweeps)for(int k=0;k<g->nx;k++){   /* exterior faces: x = 0 on the prescribed side */
   SharedEdge e=g->xedge[k];const double Z=e.left_z+e.right_z,d=e.f->distance,q=x[e.i];
   const double hf=.5*.5*e.f->area*Z/(4*d*d)*q*q;
   heat[e.i]+=hf*e.left_z/Z;xh+=hf*e.right_z/Z;if(vp_halo_own&&vp_halo_own[e.i])xo+=hf*e.right_z/Z;
  }
 }
 *xheat=xh;vp_xheat_own=xo;
}
/* 2026-12-02: local_slip with the heat sums gathered per cell in parallel. Every cell adds its terms in the order
 * of the serial loops (pair loop by cell, then the edge loop by edge index), so the heat is bitwise the serial one.
 * GFS_VAR_SERIAL_SLIP=1 uses local_slip_serial. */
static void local_slip(const SharedGraph*g,int sweeps,const double*load,double*res,double*x,double*y,double*heat,long double*xheat){
 const int n=g->n,nf=g->nf;
 {static int ss=-1;if(ss<0){const char*e=getenv("GFS_VAR_SERIAL_SLIP");ss=e&&!strcmp(e,"1");}
  if(ss||n<=vp_par_min()||!g->frow){local_slip_serial(g,sweeps,load,res,x,y,heat,xheat);return;}}
 int*ioff=vp_calloc((size_t)n+1,sizeof(int)),*inc=malloc((size_t)(2*nf+1)*sizeof(int)),*pos=malloc((size_t)(n+1)*sizeof(int));
 double*hf=malloc((size_t)(nf+1)*sizeof(double));
 if(!ioff||!inc||!pos||!hf){free(ioff);free(inc);free(pos);free(hf);local_slip_serial(g,sweeps,load,res,x,y,heat,xheat);return;}
 /* v223: counted and filled in parallel, then each list put in the order of the edge index (the serial order) */
 #pragma omp parallel for schedule(static)
 for(int k=0;k<nf;k++){
  #pragma omp atomic
  ioff[g->edge[k].i+1]++;
  #pragma omp atomic
  ioff[g->edge[k].j+1]++;}
 for(int i=0;i<n;i++){ioff[i+1]+=ioff[i];pos[i]=ioff[i];}
 #pragma omp parallel for schedule(static)
 for(int k=0;k<nf;k++){int a,b;
  #pragma omp atomic capture
  a=pos[g->edge[k].i]++;
  inc[a]=2*k;
  #pragma omp atomic capture
  b=pos[g->edge[k].j]++;
  inc[b]=2*k+1;}
 #pragma omp parallel for schedule(static)
 for(int t=0;t<n;t++){int*e=inc+ioff[t];const int m=ioff[t+1]-ioff[t];
  for(int a=1;a<m;a++){const int x=e[a];int b=a-1;while(b>=0&&e[b]>x){e[b+1]=e[b];b--;}e[b+1]=x;}}
 long double xh=0,xo=0;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++){y[i]=0;heat[i]=0;}
 for(int it=0;it<sweeps;it++){
  shared_residual(g,load,y,res);
  shared_block_solve(g,res,x);
  if(vp_halo_sync){vp_halo_sync(vp_halo_ctx,x);if(vp_halo_abort)break;}
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++)y[i]+=.5*x[i];   /* x = x_it */
  if(2*it<sweeps){
   #pragma omp parallel for schedule(static)
   for(int t=0;t<n;t++){
    const int j=g->pair[t];
    if(j<0){heat[t]+=.5*g->diag[t]*x[t]*x[t];continue;}
    const SharedEdge e=g->edge[g->pairedge[t]];const double K=shared_edge_K(e),Z=e.left_z+e.right_z;
    const int lo=e.i<e.j?e.i:e.j;
    const double hp=.5*K*(x[lo==e.i?e.i:e.j]-x[lo==e.i?e.j:e.i])*(x[lo==e.i?e.i:e.j]-x[lo==e.i?e.j:e.i]);
    if(t==lo){heat[t]+=.5*(g->diag[t]-K)*x[t]*x[t];heat[t]+=hp*(t==e.i?e.left_z:e.right_z)/Z;}
    else{heat[t]+=hp*(t==e.i?e.left_z:e.right_z)/Z;heat[t]+=.5*(g->diag[t]-K)*x[t]*x[t];}
   }
  }
  if(2*it+1<sweeps){
   #pragma omp parallel for schedule(static)
   for(int k=0;k<nf;k++){
    SharedEdge e=g->edge[k];const double Z=e.left_z+e.right_z,d=e.f->distance;
    const double q=g->pairedge[e.i]==k?x[e.i]-x[e.j]:x[e.i]+x[e.j];
    hf[k]=.5*.5*e.f->area*Z/(4*d*d)*q*q;
   }
   #pragma omp parallel for schedule(static)
   for(int t=0;t<n;t++)for(int q=ioff[t];q<ioff[t+1];q++){
    const int k=inc[q]>>1;const SharedEdge e=g->edge[k];const double Z=e.left_z+e.right_z;
    heat[t]+=hf[k]*((inc[q]&1)?e.right_z:e.left_z)/Z;
   }
   for(int k=0;k<g->nx;k++){   /* exterior faces: x = 0 on the prescribed side */
    SharedEdge e=g->xedge[k];const double Z=e.left_z+e.right_z,d=e.f->distance,q=x[e.i];
    const double hf=.5*.5*e.f->area*Z/(4*d*d)*q*q;
    heat[e.i]+=hf*e.left_z/Z;xh+=hf*e.right_z/Z;if(vp_halo_own&&vp_halo_own[e.i])xo+=hf*e.right_z/Z;
   }
  }
 }
 *xheat=xh;vp_xheat_own=xo;
 free(ioff);free(inc);free(pos);free(hf);
}
/* GFS_VAR_OWNERSHIP_LOCAL=1 (2026-11-27): local form of the ownership constraint "the face between two
 * generators lies between them", sigma (W_i - W_j) <= d^2. For an edge at the limit whose free rates would carry
 * the face further (nu = sigma (w_i' - w_j') - d(d^2)/dt > 0) a multiplier lambda >= 0 is taken from the direct
 * conductance of the edge (lambda = nu K_f / number of active edges of the cell: never more than the exact
 * multiplier of a single edge). It enters as a load, l' = l - A^T lambda, and the slip is recomputed with the same
 * sweeps, y' = B l'; the two generators receive the reaction -/+ 2 lambda r (they are pushed apart). For ANY
 * lambda the total energy is conserved: the load change takes lambda sigma (w_i'-w_j') from the thermal energy,
 * the reaction does the work lambda d(d^2)/dt, and the difference lambda nu_res (the part of the violation that
 * is left) is heat; nu_res >= 0 is enforced by halving all multipliers (at most twice) or dropping them. */
static int vp_ownership_local(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_OWNERSHIP_LOCAL");v=e&&!strcmp(e,"1");}return v;}
#include "kinetic_linear.inc"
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
/* The velocity and pressure loads have the same matrix as every contact
 * response. Its verified sparse factor can serve all of them. */
static int shared_load_pair(GfsVarPressureWorkspace *w,SharedGraph *g);
static int shared_free_motion(GfsVarPressureWorkspace *w,SharedGraph *g, FaceSolveHistory *h,int *count){
 int n=g->n,nz=g->nz;
 if(h && h->valid && h->nz==nz && !memcmp(h->row,g->row,(n+1)*sizeof(int)) &&
    !memcmp(h->col,g->col,nz*sizeof(int)) && !memcmp(h->mat,g->mat,nz*sizeof(double)) &&
    !memcmp(h->loads,g->drive,n*sizeof(double)) && !memcmp(h->loads+n,g->trace,n*sizeof(double))){
  memcpy(g->sol,h->free_solution,2*(size_t)n*sizeof(double));
  return 1;
 }
 int ok=shared_load_pair(w,g);
 if(!ok)return 0;
 (*count)+=2;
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
#include "../ext/face_difference/path_obstacle.inc"
static int shared_constrained(GfsVarPressureWorkspace*w,SharedGraph*g,GfsVarPressureAudit*a,int*factor_count){
 if(current_path(g))return path_obstacle(g,a,factor_count);
 const int n=g->n;SharedFactor fact={0};int ok=0,active=0;
 const char *solver=getenv("LAG_VAR_GRAPH_PCG"),*profile=getenv("LAG_VAR_GRAPH_PROFILE");
 fact.try_iterative=solver && !strcmp(solver,"1");
 fact.profile=profile && !strcmp(profile,"1");
 if(vp_weight_local()){
  const int sweeps=vp_weight_local();
  /* y_m = (1/2) sum_{k<m} T^k diag^-1 l, T = I - diag^-1 L/2. With x_j = T^j diag^-1 l the heat is
   *   l^T y_m = (1/2) sum_{k<m} h_k,  h_2j = sum_i diag_i x_j,i^2,  h_2j+1 = sum_f (K_f/2)(x_j,i + x_j,j)^2
   * (I - diag^-1 L/2 is half the signless graph operator), every term non-negative and local. The cell
   * terms go to their cell, the face terms to the two cells by impedance (stored in peff). */
  double *res=g->sol,*y=g->sol+n,*x=g->rhs,*heat=g->peff;   /* scratch */
  long double xheat=0,cheat=0;
  for(int i=0;i<n;i++){g->kin[i]=0;g->lambda[i]=0;g->fixed[i]=0;g->load[i]=g->drive[i]-g->trace[i];}
  shared_pairs(g);
  {static long calls=0;if(vp_pair_block()&&calls++%4000==0){int np=0;for(int i=0;i<n;i++)np+=g->pair[i]>i;fprintf(stderr,"[weight local] dominant pairs relaxed as blocks: %d\n",np);}}
  if(!shared_full(g))return 0;
  for(int it=0;it<sweeps;it++){
   shared_residual(g,g->trace,g->kin,res);
   shared_block_solve(g,res,x);
   if(vp_halo_sync){vp_halo_sync(vp_halo_ctx,x);if(vp_halo_abort)break;}
   #pragma omp parallel for schedule(static) if(n>vp_par_min())
   for(int i=0;i<n;i++)g->kin[i]+=.5*x[i];
  }
  /* GFS_VAR_VOLUME_CORRECT=m (DIAGNOSTIC, frozen-state audit, no transpose yet; Astra consultation 4 candidate 2): m damped
   * Jacobi steps of the volume residual on the kinematic rates, a <- a + 1/2 diag(H)^-1 (C T v - H a), with
   * (H a)_i = sum_f A_f (a_i - a_j)/(2 d_f) and C T v = vp_vflux (volume rate that the face target implies) */
  {static int vc=-1;if(vc<0){const char*e=getenv("GFS_VAR_VOLUME_CORRECT");vc=e?atoi(e):0;}
   if(vc>0&&vp_vflux){double*Ha=malloc((size_t)n*sizeof(double)),*dH=malloc((size_t)n*sizeof(double));
    if(Ha&&dH)for(int it=0;it<vc;it++){
     for(int i=0;i<n;i++){Ha[i]=0;dH[i]=0;}
     for(int k=0;k<g->nf;k++){const SharedEdge e=g->edge[k];const double A=e.f->area,d=e.f->distance;if(e.f->mirror)continue;
      const double q=A*(g->kin[e.i]-g->kin[e.j])/(2*d);Ha[e.i]+=q;Ha[e.j]-=q;dH[e.i]+=A/(2*d);dH[e.j]+=A/(2*d);}
     for(int i=0;i<n;i++)if(dH[i]>0)g->kin[i]+=.5*(vp_vflux[i]-Ha[i])/dH[i];
    }
    free(Ha);free(dH);}}
  if(vp_halo_abort)return 0;      /* distributed blocks: another rank failed */
  local_slip(g,sweeps,g->load,res,x,y,heat,&xheat);
  if(vp_halo_abort)return 0;
  for(int k=0;k<g->nf;k++)g->lam[k]=0;
  if(vp_ownership_local()){
   int any=0,*na=g->fixed;double *nu=g->work;   /* work has ne+n entries */
   for(int k=0;k<g->nf;k++){
    nu[k]=0;if(!(fabs(g->sr[k])>=1))continue;
    const SharedEdge e=g->edge[k];const double sg=g->sr[k]>0?1:-1;
    const double v=sg*((g->kin[e.i]+y[e.i])-(g->kin[e.j]+y[e.j]))-g->gdot[k];
    if(v>0){nu[k]=sg*v;na[e.i]++;na[e.j]++;any++;}
   }
   if(any){
    /* multipliers by a few Uzawa passes with the direct conductance of each edge as step (each pass = one
     * set of slip sweeps): lambda_f <- max(0, lambda_f + residual_f K_f / n_active). Afterwards an edge that
     * ends over-corrected (residual < 0, which would be negative heat) has its multiplier halved, at most
     * twice, then dropped. */
    int ok=0,kept=0;
    #define OWN_RES(k,sg) ((sg)*((g->kin[g->edge[k].i]+y[g->edge[k].i])-(g->kin[g->edge[k].j]+y[g->edge[k].j]))-g->gdot[k])
    #define OWN_APPLY() do{for(int i=0;i<n;i++)g->load[i]=g->drive[i]-g->trace[i];\
      for(int k=0;k<g->nf;k++)if(g->lam[k]!=0){g->load[g->edge[k].i]-=g->lam[k];g->load[g->edge[k].j]+=g->lam[k];}\
      local_slip(g,sweeps,g->load,res,x,y,heat,&xheat);}while(0)
    for(int pass=0;pass<3;pass++){
     for(int k=0;k<g->nf;k++){
      if(nu[k]==0)continue;
      const SharedEdge e=g->edge[k];const double sg=nu[k]>0?1:-1,d=e.f->distance,K=e.f->area*(e.left_z+e.right_z)/(4*d*d);
      double l=fabs(g->lam[k])+OWN_RES(k,sg)*K/(na[e.i]>na[e.j]?na[e.i]:na[e.j]);
      g->lam[k]=l>0?sg*l:0;
     }
     OWN_APPLY();
    }
    for(int fix=0;fix<4&&!ok;fix++){
     int bad=0;
     for(int k=0;k<g->nf;k++){
      if(g->lam[k]==0)continue;
      if(OWN_RES(k,g->lam[k]>0?1:-1)<0){g->lam[k]=fix<2?.5*g->lam[k]:0;bad++;}
     }
     if(!bad){ok=1;break;}
     if(fix==3)for(int k=0;k<g->nf;k++)g->lam[k]=0;
     OWN_APPLY();
     if(fix==3)ok=1;
    }
    for(int k=0;k<g->nf;k++){
     if(g->lam[k]==0)continue;
     const SharedEdge e=g->edge[k];const double sg=g->lam[k]>0?1:-1,Z=e.left_z+e.right_z;
     const double left=OWN_RES(k,sg),hc=fabs(g->lam[k])*left;
     if(left<0){fprintf(stderr,"[weight local] ownership: over-corrected edge left after the fixes\n");return 0;}
     heat[e.i]+=hc*e.left_z/Z;heat[e.j]+=hc*e.right_z/Z;cheat+=hc;kept++;
    }
    #undef OWN_RES
    #undef OWN_APPLY
    {static long calls=0;if(calls++%2000==0)
      fprintf(stderr,"[weight local] ownership: %d edges at the limit with a violating rate, %d multipliers kept\n",any,kept);}
    for(int i=0;i<n;i++)g->fixed[i]=0;
   }
  }
  vp_weight_external+=xheat;g->xheat=xheat;
  if(vp_halo_sync){long double v[4];vp_closure_sums(n,g->load,y,heat,v);if(vp_halo_abort)return 0;      /* distributed blocks (see vp_closure_sums) */
   const long double xo=v[3];long double ly=v[0],hs=v[1]+xo-cheat,sc=v[2];
   if(vp_heat_exact()&&hs-xo+cheat>0&&fabsl(ly-hs)<=1e-6L*fmaxl(sc,1e-300L)){const long double f=(ly-xo+cheat)/(hs-xo+cheat);for(int i=0;i<n;i++)heat[i]=(double)(heat[i]*f);hs=ly;}
   if(fabsl(ly-hs)>1e-9L*fmaxl(sc,1e-300L)&&!vp_volume_graph()){fprintf(stderr,"[weight local] heat identity defect %Lg of %Lg (all ranks)\n",ly-hs,sc);return 0;}}
  else{long double ly=0,hs=xheat-cheat,sc=0;
   for(int i=0;i<n;i++){ly+=g->load[i]*y[i];hs+=heat[i];sc+=fabs(g->load[i]*y[i]);}
   if(vp_heat_exact()&&hs-(xheat-cheat)>0&&fabsl(ly-hs)<=1e-6L*fmaxl(sc,1e-300L)){   /* GFS_VAR_HEAT_EXACT: heat = slip work l.y exactly */
    const long double f=(ly-(xheat-cheat))/(hs-(xheat-cheat));for(int i=0;i<n;i++)heat[i]=(double)(heat[i]*f);hs=ly;}
   if(fabsl(ly-hs)>1e-9L*fmaxl(sc,1e-300L)&&!vp_volume_graph()&&!vp_cen_g){fprintf(stderr,"[weight local] heat identity defect %Lg of %Lg\n",ly-hs,sc);return 0;}}      /* centroid fit: the K-stage heat is not used (metric split) */
  for(int i=0;i<n;i++){
   g->rate[i]=g->kin[i]+y[i];
   if(g->rate[i]<g->lower[i]||g->rate[i]>g->upper[i]){fprintf(stderr,"[weight local] bound active at cell %d (not supported)\n",i);return 0;}
  }
  a->active=0;return 1;
 }
 if(g->nx){fprintf(stderr,"[weight graph] prescribed exterior neighbours need the local closure (GFS_VAR_WEIGHT_LOCAL)\n");return 0;}
 FaceSolveHistory *history=shared_history(w,g);
 int *previous=history?history->mask[w->face_horizon>0]:NULL;
 if(!shared_free_motion(w,g,history,factor_count))goto done;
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
void gfs_var_stage_origin(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){w->blend_base=s;}
#include "contact.inc"
static int shared_load_pair(GfsVarPressureWorkspace *w,SharedGraph *g){
    ContactCache *cache=contact_cache_matrix(w,g);
    return cache && response_column(&cache->factor,g,g->drive,g->sol) &&
                    response_column(&cache->factor,g,g->trace,g->sol+g->n);
}
/* Discover candidate support inequalities on the free endpoint drift.
 * The predicted state is used solely for enumeration. The exact contact
 * solver still selects crossings and the actual trial still has its audit. */
static void contact_predict_support(GfsVarPressureWorkspace *w,
                                    const GfsVarPressureState *state,
                                    const SharedGraph *graph) {
    const double h = w->face_horizon;
    if (!(h > 0.) || w->cylinder || w->c.bc[0] != 0 ||
        (w->c.bc[1] != 0 && w->c.bc[1] != 1)) return;
    GfsVarPressureState *endpoint = malloc((size_t)graph->n * sizeof(*endpoint));
    if (!endpoint) return;
    const GfsVarPressureState *origin = w->blend_base ? w->blend_base : state;
    const double started = omp_get_wtime();
    const int before = w->cut_count;
    int valid = 1;
    for (int i = 0; i < graph->n && valid; i++) {
        endpoint[i].W = origin[i].W + h * graph->rate[i];
        for (int d = 0; d < 2; d++) {
            const double dx = h * state[i].v[d];
            const double length = w->c.L[d];
            const double x = origin[i].x[d] + dx;
            if (!isfinite(x) || fabs(dx) >= .5 * length ||
                (w->c.bc[d] && !(x > 0. && x < length))) {
                valid = 0;
                break;
            }
            endpoint[i].x[d] = w->c.bc[d] ? x : x - length * floor(x / length);
        }
    }
    if (valid) {
        w->clearance_predicting = 1;
        clearance_check(w, endpoint);
        w->clearance_predicting = 0;
        fprintf(stderr,"[support prediction] h=%.17g stage=%d added=%d seconds=%.9g\n",
                h,w->blend_base!=NULL,w->cut_count-before,omp_get_wtime()-started);
    }
    free(endpoint);
}

static int vp_cen_setup(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,SharedGraph*g){
 const int n=g->n;vp_cen_g=NULL;vp_cen_have=0;
 if(!(vp_cen_lambda()>0)||!vp_weight_local()||vp_metric_split()<2||vp_halo_sync||n!=w->c.n)return 1;
 if(!(vp_inc_ok&&vp_inc_n==n&&vp_inc_geom==w->mesh.geometry)){static int told=0;if(!told++)fprintf(stderr,"[centroid fit] needs the incidence lists (mesh above GFS_VAR_PAR_MIN cells): not applied\n");return 1;}
 const long T=vp_fo[n];
 if(vp_cen_cap<n){free(vp_cen_w);free(vp_cen_g0);free(vp_cen_z);free(vp_cen_cb);vp_cen_w=malloc((size_t)n*sizeof(double));vp_cen_cb=malloc((size_t)n*sizeof(double));
  vp_cen_g0=malloc((size_t)n*sizeof(*vp_cen_g0));vp_cen_z=malloc((size_t)n*sizeof(*vp_cen_z));vp_cen_cap=vp_cen_w&&vp_cen_g0&&vp_cen_z&&vp_cen_cb?n:0;if(!vp_cen_cap)return 0;}
 if(vp_cen_fcap<T+1){free(vp_cen_b);vp_cen_b=malloc((size_t)(T+1)*sizeof(*vp_cen_b));vp_cen_fcap=vp_cen_b?T+1:0;if(!vp_cen_fcap)return 0;}
 vp_cen_fo=vp_fo;vp_cen_geom=w->mesh.geometry;const double lam=vp_cen_lambda();
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++){
  const GfsFvGeometry*gm=w->mesh.geometry+i;const double V=gm->V;int ext=0;double M[2]={0,0},Vd=0,sig[2]={0,0},rho=0;
  for(int k=0;k<gm->faces;k++){
   const GfsFvNativeFace*f=gm->face+k;const int j=f->j;const long sl=vp_fo[i]+k;vp_cen_b[sl][0]=vp_cen_b[sl][1]=0;
   if(j<0)continue;if(j>=n){ext=1;continue;}
   double vj[2];for(int d=0;d<2;d++)vj[d]=vp_sign(f->mirror,d)*s[j].v[d];
   for(int m=0;m<f->count;m++){const GfsFvPoint*P=gm->point+f->point+m;const double*x=P->x;
    const double gen=P->weight*((x[0]*s[i].v[0]+x[1]*s[i].v[1])+((f->r[0]-x[0])*vj[0]+(f->r[1]-x[1])*vj[1]))/f->distance;
    Vd+=gen;M[0]+=x[0]*gen;M[1]+=x[1]*gen;}
   if(!f->mirror&&j!=i&&V>0){for(int d=0;d<2;d++){vp_cen_b[sl][d]=f->area*(f->centroid[d]-gm->centroid[d])/(2*f->distance*V);sig[d]+=vp_cen_b[sl][d];}rho+=hypot(vp_cen_b[sl][0],vp_cen_b[sl][1]);}
  }
  if(ext||!(V>0)){vp_cen_w[i]=0;vp_cen_g0[i][0]=vp_cen_g0[i][1]=0;for(int k=0;k<gm->faces;k++){vp_cen_b[vp_fo[i]+k][0]=vp_cen_b[vp_fo[i]+k][1]=0;}vp_cen_z[i][0]=0;continue;}
  vp_cen_w[i]=lam*2*V*g->diag[i];
  for(int d=0;d<2;d++)vp_cen_g0[i][d]=(M[d]-gm->centroid[d]*Vd)/V-s[i].v[d];
  vp_cen_z[i][0]=vp_cen_w[i]*(hypot(sig[0],sig[1])+rho);      /* omega_r rho_r for the row-sum bound */
  vp_cen_z[i][1]=hypot(sig[0],sig[1]);
 }
 /* row-sum bound of N^T omega N on the diagonal: cb_i = omega_i sigma_i rho_i + sum over faces pointing at i of |beta| omega_r rho_r */
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++)vp_cen_cb[i]=vp_cen_z[i][0]*vp_cen_z[i][1];
 {double(*zz)[2]=vp_cen_z;      /* incoming faces only (role 2): the own-face part of the adjoint is the sigma term above */
  #pragma omp parallel for schedule(static) if(n>vp_par_min())
  for(int t=0;t<n;t++){double acc=0;for(long q=vp_io[t];q<vp_io[t+1];q++){if(!(vp_inc[q]&2))continue;const long sl=vp_inc[q]>>2;const int i=vp_own[sl];acc+=hypot(vp_cen_b[sl][0],vp_cen_b[sl][1])*zz[i][0];}
   vp_cen_cb[t]+=acc;}}
 /* right-hand side t2 = -N^T omega g0 on trace and drive (the slip load drive - trace is unchanged); raised diagonal */
 vp_cen_forward(n,NULL,(const double(*)[2])vp_cen_g0,vp_cen_z);
 vp_cen_adjoint(n,(const double(*)[2])vp_cen_z,-1.,0,g->trace);
 vp_cen_adjoint(n,(const double(*)[2])vp_cen_z,-1.,0,g->drive);
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++)g->diag[i]+=vp_cen_cb[i];
 vp_cen_g=g;vp_cen_have=1;
 {static long calls=0;if(calls++%2000==0){double sw=0,sg=0;for(int i=0;i<n;i++){sw+=vp_cen_w[i]>0;sg+=vp_cen_g0[i][0]*vp_cen_g0[i][0]+vp_cen_g0[i][1]*vp_cen_g0[i][1];}
   fprintf(stderr,"[centroid fit] lambda %.3g, cells %d of %d, rms |cdot_gen - v| %.4e\n",lam,(int)sw,n,sqrt(sg/fmax(sw,1)));}}
 return 1;
}
static int pressure_network(GfsVarPressureWorkspace *w,GfsVarPressureState *s,FaceShapeCell *c,
                            SharedGraph *g,GfsVarPressureAudit *a,double *deposition,int *solves){
    shared_metric_pass=vp_metric_split()==1?1:0;
    const int made=shared_make(w,s,c,g);shared_metric_pass=0;
    if(made&&!vp_cen_setup(w,s,g)){fprintf(stderr,"[centroid fit] allocation failed\n");return 0;}
    const int solved=made&&shared_constrained(w,g,a,solves);
    vp_cen_g=NULL;      /* the operator belongs to the fit graph of this evaluation only */
    if(!solved){fprintf(stderr,"[free pressure graph failed]\n");return 0;}
    const int recorded=w->cut_count;
    if(vp_metric_split()&&vp_weight_local()){
        /* Metric split with the local closure (2026-11-29). g holds the fit metric K: kin = B_K trace and
         * y_K = B_K l (= rate - kin) were made by shared_constrained. The slip itself is b = B_S l on the graph
         * of the face impedances without the d/chord factor: the pressure jump of a face then drives it at the
         * acoustic contact speed whatever the pair distance (with the factor: chord/d times that speed, a
         * pressure relaxation at the rate c/d which the step bound does not contain). Power identity:
         *   l.(kin + b) = (K D y_K).t + l.B_S l;  reaction T^T K D y_K (kinetic_trace_transpose, peff = y_K);
         * heat l.B_S l >= 0 by the decomposition of local_slip. */
        const int n=g->n,sweeps=vp_weight_local();SharedGraph g2={0};
        int ok;
        if(vp_metric_split()>=2)ok=shared_slip_graph(g,&g2);   /* K = the complete matrix: derive S from it */
        else{
            double *keep=malloc((size_t)n*sizeof(double));if(!keep)return 0;
            memcpy(keep,vp_vflux,(size_t)n*sizeof(double));
            shared_metric_pass=2;ok=shared_make(w,s,c,&g2);shared_metric_pass=0;
            memcpy(vp_vflux,keep,(size_t)n*sizeof(double));free(keep);
        }
        if(ok){
            double *res=g2.sol,*y=g2.sol+n,*x=g2.rhs,*heat=g2.peff;long double xheat=0,ly=0,hs=0,sc=0;
            /* exterior faces: shared_constrained booked the exterior share of the K-slip heat (not a heat here);
             * it is replaced by the share of the S-slip */
            vp_weight_external-=g->xheat;
            for(int i=0;i<n;i++)g2.load[i]=g->load[i];
            shared_pairs(&g2);
            if(!shared_full(&g2)){shared_free(&g2);return 0;}
            local_slip(&g2,sweeps,g2.load,res,x,y,heat,&xheat);
            if(vp_halo_abort){shared_free(&g2);return 0;}
            vp_weight_external+=xheat;
            if(vp_halo_sync){long double v[4];vp_closure_sums(n,g2.load,y,heat,v);ly=v[0];hs=v[1];sc=v[2];xheat=v[3];      /* distributed blocks: the exterior share of the own cells of all ranks */
             if(vp_halo_abort){shared_free(&g2);return 0;}
             if(vp_heat_exact()&&hs>0&&fabsl(ly-hs-xheat)<=1e-6L*fmaxl(sc,1e-300L)){const long double f=(ly-xheat)/hs;for(int i=0;i<n;i++)heat[i]=(double)(heat[i]*f);
              vp_closure_sums(n,g2.load,y,heat,v);hs=v[1];if(vp_halo_abort){shared_free(&g2);return 0;}}}
            else{
            for(int i=0;i<n;i++){ly+=g2.load[i]*y[i];hs+=heat[i];sc+=fabs(g2.load[i]*y[i]);}
            if(vp_heat_exact()&&hs>0&&fabsl(ly-hs-xheat)<=1e-6L*fmaxl(sc,1e-300L)){   /* GFS_VAR_HEAT_EXACT: heat = slip work exactly */
             const long double f=(ly-xheat)/hs;long double h2=0;for(int i=0;i<n;i++){heat[i]=(double)(heat[i]*f);h2+=heat[i];}hs=h2;}
            }
            if(fabsl(ly-hs-xheat)>1e-9L*fmaxl(sc,1e-300L)){fprintf(stderr,"[weight local] metric split: heat identity defect %Lg of %Lg\n",ly-hs-xheat,sc);ok=0;}
            for(int i=0;ok&&i<n;i++){
                g->peff[i]=g->rate[i]-g->kin[i];g->rate[i]=g->kin[i]+y[i];deposition[i]+=heat[i];
                if(!isfinite(g->rate[i])||!isfinite(deposition[i]))ok=0;
            }
            a->active=0;
        }
        shared_free(&g2);w->cut_count=recorded;return ok;
    }
    if(vp_metric_split()){
        const int n=g->n;SharedGraph g2={0};
        double *rhs=malloc((size_t)n*sizeof(double)),*x=malloc((size_t)n*sizeof(double));
        if(!rhs||!x){free(rhs);free(x);return 0;}
        for(int i=0;i<n;i++){g->peff[i]=g->rate[i]-g->kin[i];rhs[i]=(double)c[i].drive;}   /* y = R^-1 l; l */
        shared_metric_pass=2;int ok=shared_make(w,s,c,&g2);shared_metric_pass=0;
        ResponseFactor f2={0};f2.order=w->ordering;f2.order_ready=&w->ordering_ready;
        ok=ok&&response_column(&f2,&g2,rhs,x);
        if(ok){
            double m=0;for(int i=0;i<n;i++)m+=x[i]/n;
            for(int i=0;i<n;i++){g->rate[i]=g->kin[i]+x[i]-m;if(!isfinite(g->rate[i]))ok=0;}
            (*solves)++;
            for(int k=0;k<g2.nf;k++){SharedEdge e=g2.edge[k];
                const double speed=(x[e.i]-x[e.j])/(2*e.f->distance),power=e.f->area*speed*speed;
                deposition[e.i]+=e.left_z*power;deposition[e.j]+=e.right_z*power;}
            for(int i=0;i<n;i++)if(!isfinite(deposition[i]))ok=0;
            a->active=0;
        }
        response_release(&f2,&g2);shared_free(&g2);free(rhs);free(x);w->cut_count=recorded;return ok;
    }
    /* GFS_VAR_CONTACT_OFF=1: DIAGNOSTIC ONLY (Fable Gresho audit 2026-11-26): no pair ownership
     * bound s(Wi-Wj)<=d^2; the free pressure graph alone. */
    static int contact_off=-1;if(contact_off<0){const char*e=getenv("GFS_VAR_CONTACT_OFF");contact_off=e&&!strcmp(e,"1");}
    /* with the local closure the volume graph keeps its geometric metric K = A/(2d) but uses the local sweeps
     * (DIAGNOSTIC 2026-11-30: frozen-state audit of the volume-graph direction; transposes not adapted) */
    if(vp_volume_graph()&&!vp_weight_local()){
        const int n=g->n;
        double *rhs=calloc((size_t)n,sizeof(double)),*x=malloc((size_t)n*sizeof(double));
        ContactCache *cache=contact_cache_matrix(w,g);
        if(!rhs||!x||!cache){free(rhs);free(x);return 0;}
        for(int i=0;i<n;i++)g->peff[i]=g->rate[i]-g->kin[i];
        for(int k=0;k<g->nf;k++){SharedEdge e=g->edge[k];
            const double flux=e.f->area*(g->peff[e.i]-g->peff[e.j])/(e.left_z+e.right_z);
            rhs[e.i]+=flux;rhs[e.j]-=flux;}
        int ok=response_column(&cache->factor,g,rhs,x);
        if(ok){double m=0;for(int i=0;i<n;i++)m+=x[i]/n;
            for(int i=0;i<n;i++){g->rate[i]=g->kin[i]+x[i]-m;if(!isfinite(g->rate[i]))ok=0;}
            (*solves)++;
            for(int k=0;k<g->nf;k++){SharedEdge e=g->edge[k];const double Z=e.left_z+e.right_z,dp=g->peff[e.i]-g->peff[e.j];
                const double q=e.f->area*dp*dp/Z;deposition[e.i]+=q*e.left_z/Z;deposition[e.j]+=q*e.right_z/Z;}
            for(int i=0;i<n;i++)if(!isfinite(deposition[i]))ok=0;
            a->active=0;}
        free(rhs);free(x);w->cut_count=recorded;return ok;
    }
    /* the forward prediction registers ownership cuts ahead of the stage; without an ownership bound
     * (GFS_VAR_OWNERSHIP_SCALE >= 1e6, the convention of the 1D operator) there is nothing to register */
    if(!contact_off&&getenv("LAG_FORWARD_SUPPORT_TEST")&&vp_ownership_scale()<1e6)contact_predict_support(w,s,g);
    int response=contact_off||vp_weight_local()?0:contact_average(w,s,c,g,a,deposition,solves);
    w->cut_count=recorded;
    if(response)return response>0;
    if(vp_weight_local()){
        for(int i=0;i<g->n;i++){
            deposition[i]+=g->peff[i];
            if(!isfinite(deposition[i]))return 0;
        }
        return 1;
    }
    for(int k=0;k<g->nf;k++){
        SharedEdge e=g->edge[k];
        double speed=((g->rate[e.i]-g->rate[e.j])-(g->kin[e.i]-g->kin[e.j]))/(2*e.f->distance);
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
