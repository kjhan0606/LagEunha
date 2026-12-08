/* PHYSICAL VISCOSITY ON A MESH WITH A SOLID BODY AND EXTERIOR SAMPLES (2026-12-04, user: a cylinder run that can be
 * compared with the literature). The same Newtonian stress as vp_physical_viscosity (affine-exact least-squares
 * gradient with A/d weights and its exact transpose), plus:
 *   wall face (j < 0): the neighbour is the image of the cell across the wall. GFS_VAR_WALL_NOSLIP=1: image velocity
 *     -v_i (zero velocity at the wall, the image construction is affine exact); otherwise the reflected velocity
 *     (slip, no tangential stress). The image has no freedom of its own: its share of the transpose acts on cell i.
 *     The wall is at rest, so it takes momentum (the drag) and no energy.
 *   exterior sample (j >= n): prescribed state; the force on it is dropped and its power is booked as external power.
 * Q_i = V_i tau_i : G_i >= 0 and sum_i (v_i . F_i + Q_i) = external power exactly.
 * GFS_VAR_VISCOSITY_NU = kinematic viscosity. No dye in this form.
 * HEAT CONDUCTION (2026-12-05, user: "열전도 추가"). Without it the viscous heat of the cells that stay at a no-slip
 * wall only accumulates (Re 20 cylinder, t = 2.9: entropy +65 %, density 0.55 - 0.67 in the first layer at uniform
 * pressure). Fourier flux between face neighbours, two-point form (the face is normal to the line of the generators):
 *   Q_ij = chi (rho_i + rho_j)/2 A (u_j - u_i) / d,   u = P V / ((gamma - 1) m),
 * antisymmetric by construction (total thermal energy unchanged); the wall is adiabatic; the flux from a prescribed
 * sample is booked as external power. chi = nu as in the periodic form (vp_re_scalar.inc: one diffusivity), or
 * chi = gamma nu / Pr with GFS_VAR_PRANDTL = Pr (inf: no conduction). Its explicit bound joins the cell bound.
 * CONDUCTANCE LIMIT OF A CLOSE PAIR (2026-12-05, user: "(가)"). On a no-slip wall the flow itself brings generators of
 * the stagnation streamline together (Re 20: d / cell size 2e-4 at t = 4.3, cells of normal volume), and the
 * conductance A/d of that face made the explicit bound collapse (finest tick 3e-4 -> 1e-7). Two cells much closer than
 * their size exchange heat faster than a step can resolve; the conductance of a face is limited to what one step can
 * carry: kappa_f (1/m_i + 1/m_j) <= x0 / h, x0 = 1/2, h = the step the rates are applied over (set by the runner with
 * gfs_var_diffusion_horizon: the macro-step ceiling for a whole-mesh evaluation, the tick for a patch tick; 0 = no
 * limit). Faces below the limit are untouched (no change of the resolved conduction); both cells of a face see the
 * same conductance (antisymmetric flux). The limited faces are left out of the explicit bound of a cell: they add at
 * most x0 each to h x (row sum), so with the bound of the other faces (<= 1) the forward step stays stable.
 * (v193 divided every conductance by 1 + h lambda and read the face horizon, which is 0 in whole-mesh evaluations:
 * the limit acted in the patches only.) GFS_VAR_CONDUCTION_IMPLICIT=0: no limit (v187 - v192).
 * STRESS LIMIT OF A THIN CELL (2026-12-05, same rule for the viscosity). A cell that is thin in one direction (all its
 * neighbours in that direction are close: a pair at the wall, a pair of the stagnation streamline) has a viscous rate
 * ~ nu / d^2 that a step cannot carry (bound 2e-5 at t = 4.7). The stress of a cell is multiplied by
 * phi_i = min(1, x1 / (h M_i)), x1 = 1, M_i = the largest row contribution of that stress (its own cell or a
 * neighbour). Force = exact transpose of the gradient applied to the limited stress and Q_i = V_i phi_i tau_i : G_i,
 * so sum (v.F + Q) = external power and Q >= 0 hold exactly as before. Cells with phi = 1 are untouched. The
 * contributions of limited stresses are left out of the explicit bound (each adds at most x1 to h x row sum).
 * Level x1 (GFS_VAR_STRESS_LIMIT_X): with 1/4 the viscous drag of the Re 20 cylinder fell by 15 % when the limit was
 * switched on (Cd viscous 1.30 -> 1.04-1.09); with 1 and with 4 it stays (1.25-1.28 and 1.18-1.27 over t = 4-4.5), and
 * 1 is as fast as 1/4 (same macro step, 8 ticks) with fewer rejected steps. Default 1 since v197.
 * LOCAL TICKS (2026-12-04). A patch of the local ticks is the same open system (prescribed samples around it, wall
 * faces of the solid), so the patch operator evaluates this routine too and the viscous force of a ticked cell is
 * integrated with its ticks. Its explicit diffusion bound is a bound of the cell (thin cells: ~ d^2 / nu), which
 * makes the cell a seed of a patch like any other bound. Before this the patch operator was inviscid, the viscous
 * force was held over the macro step and grew exponentially on the strip cells ahead of the stagnation point.
 * An alias slot (periodic image of a patch cell) passes its force to that cell. */
static double vp_visc_external=0,vp_wall_force[4]={0,0,0,0};
static double *vp_cell_dt;     /* per-cell step bounds of the evaluation (face_response.inc) */
static double vp_diff_h=0;      /* step over which diffusive rates are applied (runner) */
void gfs_var_diffusion_horizon(double h){vp_diff_h=h>0&&isfinite(h)?h:0;}
static int vp_own_cell(const long*foff,int n,long sl){int lo=0,hi=n-1;while(lo<hi){const int mid=(lo+hi+1)/2;if(foff[mid]<=sl)lo=mid;else hi=mid-1;}return lo;}
static int vp_physical_viscosity_open(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,GfsVarPressureRate*r,GfsVarPressureAudit*a){
 const int n=w->c.n;const double nu=w->re_diff;vp_visc_external=0;
 if(!(nu>0))return 1;
 static int noslip=-1,report=-1;static double prandtl=-1;
 if(prandtl<0){const char*e=getenv("GFS_VAR_PRANDTL");prandtl=e&&*e?strtod(e,NULL):0;if(!(prandtl>=0))prandtl=0;}
 const double chi=prandtl>0?w->c.gamma*nu/prandtl:nu,g1=w->c.gamma-1;
 static int cimp=-1;if(cimp<0){const char*e=getenv("GFS_VAR_CONDUCTION_IMPLICIT");cimp=e&&!strcmp(e,"1");      /* default since v221 (2026-12-06): no limits; =1 restores the limits of v193-v197 */}
 const double hz=cimp?vp_diff_h:0,x0=.5;
 static double x1=-1;if(x1<0){const char*e=getenv("GFS_VAR_STRESS_LIMIT_X");x1=e?atof(e):1;if(!(x1>0))x1=1;}      /* level of the stress limit; default 1 (see the header) */
 if(noslip<0){const char*e=getenv("GFS_VAR_WALL_NOSLIP");noslip=e&&!strcmp(e,"1");e=getenv("GFS_VAR_WALL_FORCE");report=e?atoi(e):0;}
 long double ext=0,fw[4]={0,0,0,0};int bad=0;
 memset(w->visc,0,(size_t)n*sizeof(*w->visc));
#pragma omp parallel for if(n>1024) reduction(|:bad) schedule(static)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;double xx=0,xy=0,yy=0,t[4]={0};
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j;const double z=f->area/f->distance,x=f->r[0],y=f->r[1];double dv[2];
   if(!(f->distance>0)||!(f->area>=0)){bad=1;continue;}
   if(j<0){
    if(noslip){dv[0]=-2*s[i].v[0];dv[1]=-2*s[i].v[1];}
    else{const double vn=s[i].v[0]*f->normal[0]+s[i].v[1]*f->normal[1];dv[0]=-2*vn*f->normal[0];dv[1]=-2*vn*f->normal[1];}
   }else{const GfsVarPressureState*sj=vp_cyl_state(w,s,j);for(int d=0;d<2;d++)dv[d]=vp_sign(f->mirror,d)*sj->v[d]-s[i].v[d];}
   xx+=z*x*x;xy+=z*x*y;yy+=z*y*y;
   for(int d=0;d<2;d++){t[2*d]+=z*dv[d]*x;t[2*d+1]+=z*dv[d]*y;}
  }
  const double det=xx*yy-xy*xy;
  if(!(det>0)||!isfinite(det)){bad=1;continue;}
  double*b=w->visc[i];b[0]=yy/det;b[1]=-xy/det;b[2]=xx/det;
  double G[4];for(int d=0;d<2;d++){G[2*d]=t[2*d]*b[0]+t[2*d+1]*b[1];G[2*d+1]=t[2*d]*b[1]+t[2*d+1]*b[2];}
  const double div=G[0]+G[3],mnu=s[i].m*nu;
  b[3]=mnu*(2*G[0]-(2./3)*div);b[4]=mnu*(G[1]+G[2]);b[5]=mnu*(2*G[3]-(2./3)*div);
  const double ex=G[0]-div/3,ey=G[3]-div/3,ez=-div/3,exy=.5*(G[1]+G[2]);
  b[6]=2*mnu*(ex*ex+ey*ey+ez*ez+2*exy*exy);
  if(!(b[6]>=0)||!isfinite(b[6])){bad=1;continue;}
 }
 if(bad)return 0;
 /* face forces in parallel (slot foff[i]+k), then summed into both cells in the serial order */
 long*foff=malloc((size_t)(n+1)*sizeof(long));double*pq=NULL,*lam=calloc((size_t)n,sizeof(double)),*Si=malloc((size_t)n*sizeof(double)),*lamc=calloc((size_t)n,sizeof(double)),*lbest=calloc((size_t)n,sizeof(double)),*lv=calloc((size_t)n,sizeof(double)),*phi=malloc((size_t)n*sizeof(double));
 if(foff){foff[0]=0;for(int i=0;i<n;i++)foff[i+1]=foff[i]+w->mesh.geometry[i].faces;pq=malloc(2*(size_t)foff[n]*sizeof(double)+8);}
 if(!foff||!pq||!lam||!Si||!lamc||!lbest||!lv||!phi){free(foff);free(pq);free(lam);free(Si);free(lamc);free(lbest);free(lv);free(phi);return 0;}
 /* GFS_VAR_DIFF_LIMIT_ROWSUM=1 (TEST, 2026-12-06, Astra consultation 8): the limits act on ROW SUMS, so that no cell can
  * receive more than the step carries from several limited contributions together, and nothing is left out of the bound.
  * Conduction: psi_i = min(1, x0 / sum_f h k0_f (1/m_i + 1/m_j)), face factor min(psi_i, psi_j) (symmetric: exact
  * transfer). Stress: R_k = full row sum of the viscous operator of cell k (own term + the terms of every cell whose
  * stencil contains k); phi_i = min(1, x1/(h R_k)) over cell i and its neighbours k, so every scaled row sum is <= x1/h;
  * the heat of cell i is scaled with its stress (exact identity). Heun stability: h lambda <= 2 max row sum h <= 2 x1. */
 static int rs=-1;if(rs<0){const char*e=getenv("GFS_VAR_DIFF_LIMIT_ROWSUM");rs=e&&!strcmp(e,"1");}
 double*phis=NULL,*psi=NULL;
 if(rs&&hz>0){
  double*Rr=calloc((size_t)n,sizeof(double)),*Xr=calloc((size_t)n,sizeof(double));phis=malloc((size_t)n*sizeof(double));psi=malloc((size_t)n*sizeof(double));
  if(!Rr||!Xr||!phis||!psi){free(Rr);free(Xr);free(phis);free(psi);free(foff);free(pq);free(lam);free(Si);free(lamc);free(lbest);free(lv);free(phi);return 0;}
  #pragma omp parallel for if(n>1024) schedule(static)
  for(int i=0;i<n;i++){      /* S_i and the own term, as in the loop below */
   const GfsFvGeometry*g=w->mesh.geometry+i;const double*b=w->visc[i];double S=0,gx=0,gy=0,Sw=0,X=0;
   for(int k=0;k<g->faces;k++){
    const GfsFvNativeFace*f=g->face+k;const double z=f->area/f->distance;
    const double ax=z*(b[0]*f->r[0]+b[1]*f->r[1]),ay=z*(b[1]*f->r[0]+b[2]*f->r[1]);
    S+=hypot(ax,ay);gx+=ax;gy+=ay;if(f->j<0)Sw+=hypot(ax,ay);
    if(chi>0&&f->j>=0){const GfsVarPressureState*sj=vp_cyl_state(w,s,f->j);const int jc=f->j<n?f->j:(w->alias&&w->alias[f->j]>=0?w->alias[f->j]:-1);
     const double k0=chi*.5*(s[i].m/s[i].V+sj->m/sj->V)*f->area/f->distance;X+=hz*k0*(jc>=0?1/s[i].m+1/s[jc].m:1/s[i].m);}
   }
   Si[i]=S+hypot(gx,gy);Rr[i]=2*nu*Si[i]*(hypot(gx,gy)+Sw);Xr[i]=X;
  }
  for(int i=0;i<n;i++){      /* the terms of cell i in the rows of its neighbours (serial: deterministic sums) */
   const GfsFvGeometry*g=w->mesh.geometry+i;const double*b=w->visc[i];
   for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;const int j=f->j,ja=j<0?-1:j<n?j:(w->alias&&w->alias[j]>=0?w->alias[j]:-1);if(ja<0)continue;
    const double z=f->area/f->distance;Rr[ja]+=2*nu*s[i].m/s[ja].m*Si[i]*z*hypot(b[0]*f->r[0]+b[1]*f->r[1],b[1]*f->r[0]+b[2]*f->r[1]);}
  }
  #pragma omp parallel for if(n>1024) schedule(static)
  for(int i=0;i<n;i++){
   const GfsFvGeometry*g=w->mesh.geometry+i;double f0=hz*Rr[i]>x1?x1/(hz*Rr[i]):1;
   for(int k=0;k<g->faces;k++){const int j=g->face[k].j,ja=j<0?-1:j<n?j:(w->alias&&w->alias[j]>=0?w->alias[j]:-1);if(ja>=0&&hz*Rr[ja]>x1)f0=fmin(f0,x1/(hz*Rr[ja]));}
   phis[i]=f0;psi[i]=Xr[i]>x0?x0/Xr[i]:1;
  }
  free(Rr);free(Xr);
 }
#pragma omp parallel for if(n>1024) schedule(static)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;double*b=w->visc[i];double S=0,gx=0,gy=0,Sw=0;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const double z=f->area/f->distance;
   const double ax=z*(b[0]*f->r[0]+b[1]*f->r[1]),ay=z*(b[1]*f->r[0]+b[2]*f->r[1]);
   S+=hypot(ax,ay);gx+=ax;gy+=ay;if(f->j<0)Sw+=hypot(ax,ay);
  }
  Si[i]=S+hypot(gx,gy);
  double own=2*nu*Si[i]*(hypot(gx,gy)+Sw),M=own;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j,ja=j<0?-1:j<n?j:(w->alias&&w->alias[j]>=0?w->alias[j]:-1);if(ja<0)continue;
   const double z=f->area/f->distance;
   M=fmax(M,2*nu*s[i].m/s[ja].m*Si[i]*z*hypot(b[0]*f->r[0]+b[1]*f->r[1],b[1]*f->r[0]+b[2]*f->r[1]));
  }
  phi[i]=phis?phis[i]:((hz>0&&hz*M>x1)?x1/(hz*M):1);
  if(phi[i]<1){b[3]*=phi[i];b[4]*=phi[i];b[5]*=phi[i];b[6]*=phi[i];}
  r[i].heat+=b[6];
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const double z=f->area/f->distance;
   const double ax=z*(b[0]*f->r[0]+b[1]*f->r[1]),ay=z*(b[1]*f->r[0]+b[2]*f->r[1]);
   pq[2*(foff[i]+k)]=b[3]*ax+b[4]*ay;pq[2*(foff[i]+k)+1]=b[4]*ax+b[5]*ay;
  }
  lam[i]=phi[i]*own;if(phi[i]<1&&!phis)lv[i]=lam[i];
  /* explicit diffusion bound, cell by cell (row sums of G^T 2 nu m G / m; 8 nu / h^2 on a square lattice): the row of
   * cell k takes its own stress (above) and the stress of every cell i of which it is a neighbour (below) */
 }
 /* v259 (2026-12-08, user: raise the parallel efficiency; 10 % of the Re 20 cylinder wall time was this serial scatter):
  * the per-face terms are computed in parallel, every cell then gathers its own and its incoming slots in slot order
  * (= the order of the serial loop, own before incoming at the same slot), so each cell receives the same additions
  * in the same order (bit-identical); the global sums (wall force, exterior work) take a serial pass over the boundary
  * faces only, in the serial order. GFS_VAR_VISC_OPEN_SERIAL=1: the serial loop. */
 static int vos=-1;if(vos<0){const char*e=getenv("GFS_VAR_VISC_OPEN_SERIAL");vos=e&&!strcmp(e,"1");}
 int done_par=0;
 if(!vos&&n>1024){
  const long T=foff[n];
  double*fq=malloc((size_t)T*sizeof(double)+8),*fki=malloc((size_t)T*sizeof(double)+8),*fkj=malloc((size_t)T*sizeof(double)+8),*fad=malloc((size_t)T*sizeof(double)+8);
  int*fja=malloc((size_t)T*sizeof(int)+8);unsigned char*flim=malloc((size_t)T+8);
  int*cnt=calloc((size_t)n+1,sizeof(int));long*io=malloc((size_t)(n+1)*sizeof(long));unsigned char*bnd=calloc((size_t)n+1,1);
  if(fq&&fki&&fkj&&fad&&fja&&flim&&cnt&&io&&bnd){
   #pragma omp parallel for schedule(static)
   for(int i=0;i<n;i++){
    const GfsFvGeometry*g=w->mesh.geometry+i;
    for(int k=0;k<g->faces;k++){
     const long sl=foff[i]+k;const GfsFvNativeFace*f=g->face+k;const int j=f->j;
     fja[sl]=-1;fq[sl]=0;fki[sl]=fkj[sl]=fad[sl]=0;flim[sl]=0;
     if(j<0){bnd[i]=1;continue;}
     if(chi>0){
      const GfsVarPressureState*sj=vp_cyl_state(w,s,j);const int jc=j<n?j:(w->alias&&w->alias[j]>=0?w->alias[j]:-1);
      const double k0=chi*.5*(s[i].m/s[i].V+sj->m/sj->V)*f->area/f->distance;
      const double x=hz*k0*(jc>=0?1/s[i].m+1/s[jc].m:1/s[i].m);const int lim=psi?0:x>x0;
      const double kf=psi?k0*(jc>=0?fmin(psi[i],psi[jc]):psi[i]):(lim?k0*x0/x:k0);
      fq[sl]=kf*(sj->P*sj->V/sj->m-s[i].P*s[i].V/s[i].m)/g1;flim[sl]=(unsigned char)lim;
      fki[sl]=kf/s[i].m;fkj[sl]=jc>=0?kf/s[jc].m:0;
     }
     const int ja=j<n?j:(w->alias&&w->alias[j]>=0?w->alias[j]:-1);fja[sl]=ja;if(ja<0)bnd[i]=1;
     if(ja>=0){const double z=f->area/f->distance,*bb=w->visc[i];
      fad[sl]=phi[i]*2*nu*s[i].m/s[ja].m*Si[i]*z*hypot(bb[0]*f->r[0]+bb[1]*f->r[1],bb[1]*f->r[0]+bb[2]*f->r[1]);
      #pragma omp atomic
      cnt[ja]++;}
    }
   }
   io[0]=0;for(int t=0;t<n;t++)io[t+1]=io[t]+cnt[t];
   long*inc=malloc((size_t)io[n]*sizeof(long)+8);int*pos=calloc((size_t)n+1,sizeof(int));
   if(inc&&pos){
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;
     for(int k=0;k<g->faces;k++){const long sl=foff[i]+k;const int ja=fja[sl];if(ja<0)continue;int m;
      #pragma omp atomic capture
      m=pos[ja]++;
      inc[io[ja]+m]=sl;}}
    #pragma omp parallel for schedule(static)
    for(int t=0;t<n;t++){long*e=inc+io[t];const int m=(int)(io[t+1]-io[t]);
     for(int x=1;x<m;x++){const long v=e[x];int y=x-1;while(y>=0&&e[y]>v){e[y+1]=e[y];y--;}e[y+1]=v;}}
    {
     #pragma omp parallel for schedule(static)
     for(int t=0;t<n;t++){
      long a0=foff[t],a1=foff[t+1],b0=io[t],b1=io[t+1];const GfsFvGeometry*g=w->mesh.geometry+t;
      while(a0<a1||b0<b1){
       const int take_own=a0<a1&&(b0>=b1||a0<=inc[b0]);
       if(take_own){      /* own slot of t (its side of the face) */
        const long sl=a0++;const GfsFvNativeFace*f=g->face+(sl-foff[t]);const int j=f->j;const double fx=pq[2*sl],fy=pq[2*sl+1];
        if(j<0){
         if(noslip){r[t].force[0]+=2*fx;r[t].force[1]+=2*fy;}
         else{const double fn=fx*f->normal[0]+fy*f->normal[1];r[t].force[0]+=2*fn*f->normal[0];r[t].force[1]+=2*fn*f->normal[1];}
        }else{
         r[t].force[0]+=fx;r[t].force[1]+=fy;
         if(chi>0){const int jc=fja[sl];const double q=fq[sl];
          if(jc>=0){r[t].heat+=.5*q;lamc[t]+=fki[sl];if(flim[sl])lbest[t]+=fki[sl];}
          else{r[t].heat+=q;lamc[t]+=2*fki[sl];if(flim[sl])lbest[t]+=2*fki[sl];}}
        }
       }else{      /* incoming slot: t is the neighbour (or the alias of the neighbour) */
        const long sl=inc[b0++];const int i=vp_own_cell(foff,n,sl);const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-foff[i]);
        const double fx=pq[2*sl],fy=pq[2*sl+1];
        if(chi>0){r[t].heat-=.5*fq[sl];lamc[t]+=fkj[sl];if(flim[sl])lbest[t]+=fkj[sl];}
        r[t].force[0]-=vp_sign(f->mirror,0)*fx;r[t].force[1]-=vp_sign(f->mirror,1)*fy;
        lam[t]+=fad[sl];if(phi[i]<1&&!phis)lv[t]+=fad[sl];
       }
      }
     }
     /* global sums in the serial order of (cell, face), over the cells with a wall or exterior face only (bnd) */
     for(int i=0;i<n;i++){if(!bnd[i])continue;const GfsFvGeometry*g=w->mesh.geometry+i;
      for(int k=0;k<g->faces;k++){const long sl=foff[i]+k;const GfsFvNativeFace*f=g->face+k;const int j=f->j;const double fx=pq[2*sl],fy=pq[2*sl+1];
       if(j<0){
        if(noslip){fw[0]-=2*fx;fw[1]-=2*fy;}
        else{const double fn=fx*f->normal[0]+fy*f->normal[1];fw[0]-=2*fn*f->normal[0];fw[1]-=2*fn*f->normal[1];}
        fw[2]+=s[i].P*f->area*f->normal[0];fw[3]+=s[i].P*f->area*f->normal[1];
       }else{
        if(chi>0&&fja[sl]<0)ext+=fq[sl];
        if(fja[sl]<0){const GfsVarPressureState*sj=vp_cyl_state(w,s,j);ext+=fx*vp_sign(f->mirror,0)*sj->v[0]+fy*vp_sign(f->mirror,1)*sj->v[1];}
       }}}
     done_par=1;
    }
   }
   free(inc);free(pos);
  }
  free(fq);free(fki);free(fkj);free(fad);free(fja);free(flim);free(cnt);free(io);free(bnd);
 }
 if(!done_par)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const int j=f->j;const double fx=pq[2*(foff[i]+k)],fy=pq[2*(foff[i]+k)+1];
   if(j<0){
    if(noslip){r[i].force[0]+=2*fx;r[i].force[1]+=2*fy;fw[0]-=2*fx;fw[1]-=2*fy;}
    else{const double fn=fx*f->normal[0]+fy*f->normal[1];r[i].force[0]+=2*fn*f->normal[0];r[i].force[1]+=2*fn*f->normal[1];fw[0]-=2*fn*f->normal[0];fw[1]-=2*fn*f->normal[1];}
    fw[2]+=s[i].P*f->area*f->normal[0];fw[3]+=s[i].P*f->area*f->normal[1];      /* pressure of the cell on the wall (normal points out of the cell) */
   }else{
    r[i].force[0]+=fx;r[i].force[1]+=fy;
    if(chi>0){      /* conduction: each side of a face carries half of the flux (a face listed by one side only stays conservative) */
     const GfsVarPressureState*sj=vp_cyl_state(w,s,j);const int jc=j<n?j:(w->alias&&w->alias[j]>=0?w->alias[j]:-1);
     const double k0=chi*.5*(s[i].m/s[i].V+sj->m/sj->V)*f->area/f->distance;
     const double x=hz*k0*(jc>=0?1/s[i].m+1/s[jc].m:1/s[i].m);const int lim=psi?0:x>x0;
     const double kf=psi?k0*(jc>=0?fmin(psi[i],psi[jc]):psi[i]):(lim?k0*x0/x:k0);
     const double q=kf*(sj->P*sj->V/sj->m-s[i].P*s[i].V/s[i].m)/g1;
     if(jc>=0){r[i].heat+=.5*q;r[jc].heat-=.5*q;lamc[i]+=kf/s[i].m;lamc[jc]+=kf/s[jc].m;
      if(lim){lbest[i]+=kf/s[i].m;lbest[jc]+=kf/s[jc].m;}}
     else{r[i].heat+=q;ext+=q;lamc[i]+=2*kf/s[i].m;if(lim)lbest[i]+=2*kf/s[i].m;}
    }
    const int ja=j<n?j:(w->alias&&w->alias[j]>=0?w->alias[j]:-1);
    if(ja>=0){const int j=ja;r[j].force[0]-=vp_sign(f->mirror,0)*fx;r[j].force[1]-=vp_sign(f->mirror,1)*fy;
     const double z=f->area/f->distance,*b=w->visc[i];
     const double add=phi[i]*2*nu*s[i].m/s[j].m*Si[i]*z*hypot(b[0]*f->r[0]+b[1]*f->r[1],b[1]*f->r[0]+b[2]*f->r[1]);
     lam[j]+=add;if(phi[i]<1&&!phis)lv[j]+=add;}
    else{const GfsVarPressureState*sj=vp_cyl_state(w,s,j);ext+=fx*vp_sign(f->mirror,0)*sj->v[0]+fy*vp_sign(f->mirror,1)*sj->v[1];}
   }
  }
 }
 /* GFS_VAR_VISC_BOUND_DIAG=N (DIAGNOSTIC, whole mesh, every N calls): the cells with the largest viscous and conductive bound */
 {static int vd=-1;static long vc=0;if(vd<0){const char*e=getenv("GFS_VAR_VISC_BOUND_DIAG");vd=e?atoi(e):0;}
  if(vd>0&&!w->noclip&&vc++%vd==0){int iv=0,ic=0;for(int i=1;i<n;i++){if(lam[i]-lv[i]>lam[iv]-lv[iv])iv=i;if(lamc[i]-lbest[i]>lamc[ic]-lbest[ic])ic=i;}
   for(int pass=0;pass<2;pass++){const int i=pass?ic:iv;const GfsFvGeometry*g=w->mesh.geometry+i;
    fprintf(stderr,"[VISC_BOUND] %s cell %d x %.5f %.5f wall %.5f V %.3e sqrtV %.4f lam %.4e (1/lam %.3e) lamc %.4e lbest %.4e (1/(lamc-lbest) %.3e) horizon %.3e faces %d\n",pass?"conduction":"viscosity",i,s[i].x[0],s[i].x[1],hypot(s[i].x[0]-2.5,s[i].x[1]-2.)-.5,s[i].V,sqrt(s[i].V),lam[i],1/lam[i],lamc[i],lbest[i],1/(lamc[i]-lbest[i]),hz,g->faces);
    for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;const double z=f->area/f->distance,*b=w->visc[i];
     fprintf(stderr,"[VISC_BOUND]   face j %d A %.4e d %.4e |a| %.4e\n",f->j,f->area,f->distance,z*hypot(b[0]*f->r[0]+b[1]*f->r[1],b[1]*f->r[0]+b[2]*f->r[1]));}}}}
 double bound=0;
 #pragma omp parallel for schedule(static) reduction(max:bound) if(n>1024)
 for(int i=0;i<n;i++){const double l=fmax(lam[i]-lv[i],lamc[i]-lbest[i]);bound=fmax(bound,l);if(vp_cell_dt&&l>0)vp_cell_dt[i]=fmin(vp_cell_dt[i],1/l);}
 free(foff);free(pq);free(lam);free(Si);free(lamc);free(lbest);free(lv);free(phi);free(phis);free(psi);
 vp_visc_external=(double)ext;
 if(bound>0)a->dt=fmin(a->dt,1/bound);
 if(w->noclip)return 1;      /* a patch: the wall force and its report belong to the whole mesh */
 for(int d=0;d<4;d++)vp_wall_force[d]=(double)fw[d];
 if(report>0){static long ev=0;if(ev++%report==0)fprintf(stderr,"[WALL_FORCE] viscous %.9e %.9e pressure %.9e %.9e\n",vp_wall_force[0],vp_wall_force[1],vp_wall_force[2],vp_wall_force[3]);}
 return 1;
}
