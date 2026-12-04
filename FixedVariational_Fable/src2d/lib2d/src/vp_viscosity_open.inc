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
 * LOCAL TICKS (2026-12-04). A patch of the local ticks is the same open system (prescribed samples around it, wall
 * faces of the solid), so the patch operator evaluates this routine too and the viscous force of a ticked cell is
 * integrated with its ticks. Its explicit diffusion bound is a bound of the cell (thin cells: ~ d^2 / nu), which
 * makes the cell a seed of a patch like any other bound. Before this the patch operator was inviscid, the viscous
 * force was held over the macro step and grew exponentially on the strip cells ahead of the stagnation point.
 * An alias slot (periodic image of a patch cell) passes its force to that cell. */
static double vp_visc_external=0,vp_wall_force[4]={0,0,0,0};
static double *vp_cell_dt;     /* per-cell step bounds of the evaluation (face_response.inc) */
static int vp_physical_viscosity_open(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,GfsVarPressureRate*r,GfsVarPressureAudit*a){
 const int n=w->c.n;const double nu=w->re_diff;vp_visc_external=0;
 if(!(nu>0))return 1;
 static int noslip=-1,report=-1;static double prandtl=-1;
 if(prandtl<0){const char*e=getenv("GFS_VAR_PRANDTL");prandtl=e&&*e?strtod(e,NULL):0;if(!(prandtl>=0))prandtl=0;}
 const double chi=prandtl>0?w->c.gamma*nu/prandtl:nu,g1=w->c.gamma-1;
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
  r[i].heat+=b[6];
 }
 if(bad)return 0;
 /* face forces in parallel (slot foff[i]+k), then summed into both cells in the serial order */
 long*foff=malloc((size_t)(n+1)*sizeof(long));double*pq=NULL,*lam=calloc((size_t)n,sizeof(double)),*Si=malloc((size_t)n*sizeof(double)),*lamc=calloc((size_t)n,sizeof(double));
 if(foff){foff[0]=0;for(int i=0;i<n;i++)foff[i+1]=foff[i]+w->mesh.geometry[i].faces;pq=malloc(2*(size_t)foff[n]*sizeof(double)+8);}
 if(!foff||!pq||!lam||!Si||!lamc){free(foff);free(pq);free(lam);free(Si);free(lamc);return 0;}
#pragma omp parallel for if(n>1024) schedule(static)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;const double*b=w->visc[i];double S=0,gx=0,gy=0,Sw=0;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;const double z=f->area/f->distance;
   const double ax=z*(b[0]*f->r[0]+b[1]*f->r[1]),ay=z*(b[1]*f->r[0]+b[2]*f->r[1]);
   pq[2*(foff[i]+k)]=b[3]*ax+b[4]*ay;pq[2*(foff[i]+k)+1]=b[4]*ax+b[5]*ay;
   S+=hypot(ax,ay);gx+=ax;gy+=ay;if(f->j<0)Sw+=hypot(ax,ay);
  }
  Si[i]=S+hypot(gx,gy);lam[i]=2*nu*Si[i]*(hypot(gx,gy)+Sw);
  /* explicit diffusion bound, cell by cell (row sums of G^T 2 nu m G / m; 8 nu / h^2 on a square lattice): the row of
   * cell k takes its own stress (above) and the stress of every cell i of which it is a neighbour (below) */
 }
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
     const double kf=chi*.5*(s[i].m/s[i].V+sj->m/sj->V)*f->area/f->distance,q=kf*(sj->P*sj->V/sj->m-s[i].P*s[i].V/s[i].m)/g1;
     if(jc>=0){r[i].heat+=.5*q;r[jc].heat-=.5*q;lamc[i]+=kf/s[i].m;lamc[jc]+=kf/s[jc].m;}
     else{r[i].heat+=q;ext+=q;lamc[i]+=2*kf/s[i].m;}
    }
    const int ja=j<n?j:(w->alias&&w->alias[j]>=0?w->alias[j]:-1);
    if(ja>=0){const int j=ja;r[j].force[0]-=vp_sign(f->mirror,0)*fx;r[j].force[1]-=vp_sign(f->mirror,1)*fy;
     const double z=f->area/f->distance,*b=w->visc[i];
     lam[j]+=2*nu*s[i].m/s[j].m*Si[i]*z*hypot(b[0]*f->r[0]+b[1]*f->r[1],b[1]*f->r[0]+b[2]*f->r[1]);}
    else{const GfsVarPressureState*sj=vp_cyl_state(w,s,j);ext+=fx*vp_sign(f->mirror,0)*sj->v[0]+fy*vp_sign(f->mirror,1)*sj->v[1];}
   }
  }
 }
 double bound=0;
 for(int i=0;i<n;i++){const double l=fmax(lam[i],lamc[i]);bound=fmax(bound,l);if(vp_cell_dt&&l>0)vp_cell_dt[i]=fmin(vp_cell_dt[i],1/l);}
 free(foff);free(pq);free(lam);free(Si);free(lamc);
 vp_visc_external=(double)ext;
 if(bound>0)a->dt=fmin(a->dt,1/bound);
 if(w->noclip)return 1;      /* a patch: the wall force and its report belong to the whole mesh */
 for(int d=0;d<4;d++)vp_wall_force[d]=(double)fw[d];
 if(report>0){static long ev=0;if(ev++%report==0)fprintf(stderr,"[WALL_FORCE] viscous %.9e %.9e pressure %.9e %.9e\n",vp_wall_force[0],vp_wall_force[1],vp_wall_force[2],vp_wall_force[3]);}
 return 1;
}
