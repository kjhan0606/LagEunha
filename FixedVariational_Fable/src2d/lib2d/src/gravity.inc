/* GFS_VAR_CENTRAL_GM=GM (with GFS_VAR_CENTRAL_CX, _CY, _EPS): softened point-mass potential
 * phi(x) = -GM / sqrt(|x - x0|^2 + eps^2). Same law as the uniform field: the potential energy of a cell is
 * m phi(centroid), and its shape derivative is the uniform-field one with the acceleration -grad phi taken
 * at the centroid of that cell (d/dt of m phi(c) = m grad phi(c) . dc/dt, and dc/dt is the face integral
 * below). */
static int vp_central_gravity(double *gm,double x0[2],double *eps){
 static int v=-1;static double G,C[2],E;
 if(v<0){
  const char*e=getenv("GFS_VAR_CENTRAL_GM"),*cx=getenv("GFS_VAR_CENTRAL_CX"),*cy=getenv("GFS_VAR_CENTRAL_CY"),*ep=getenv("GFS_VAR_CENTRAL_EPS");
  G=e?atof(e):0;C[0]=cx?atof(cx):0;C[1]=cy?atof(cy):0;E=ep?atof(ep):0;v=G>0;
  if(v)fprintf(stderr,"[var2d] central gravity GM=%g at (%g,%g), softening %g\n",G,C[0],C[1],E);
 }
 *gm=G;x0[0]=C[0];x0[1]=C[1];*eps=E;return v;
}
/* Shape derivative of the existing mass-centroid gravitational potential. */
static long double face_gravity(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){
 int n=w->c.n;
 memset(w->px,0,n*sizeof(*w->px));memset(w->pw,0,n*sizeof(*w->pw));
 double gm,x0[2],eps;const int central=vp_central_gravity(&gm,x0,&eps);
 if(!central && w->c.gravity[0]==0 && w->c.gravity[1]==0)return 0;
 long double potential=0;
 /* GFS_VAR_GRAVITY_AT_GENERATOR=1 (2026-11-27): the mass of a cell sits at its generator for the potential
  * energy, as it already does for the kinetic energy (m v_i^2/2): Phi = sum m_i phi(x_i), force m_i g(x_i) on
  * the generator, no dependence on the weights. With the centroid potential below the weights carry a
  * gravitational load (-dPhi/dW) that only a pressure gradient can balance; in a rotationally supported flow
  * the balance is inertial and lives at the generator, so the load is unopposed and the faces slip at
  * ~ g h / c (cold Kepler disc: weights run away, slip heating). */
 {static int atgen=-1;if(atgen<0){const char*e=getenv("GFS_VAR_GRAVITY_AT_GENERATOR");atgen=e&&!strcmp(e,"1");}
  if(atgen){
   /* GFS_VAR_GRAVITY_WALL_LEVERAGE (default on with the generator potential, 2026-11-27): a generator next to a
    * reflecting wall moves only the faces it shares with real cells; the wall face (the bisector with its own
    * image) stays. Its pressure force therefore has half the normal leverage of an interior generator, and a
    * hydrostatic column cannot carry the full weight m g placed on it (measured in RT: the wall rows sink at
    * the slip speed g h / 2c until they reach the wall). The uniform field of such a cell is taken at the
    * midpoint between the generator and its foot on the wall: normal force
    * m g_n / 2, tangential force unchanged, still a potential of the positions alone (no weight load). */
   static int lever=-1;if(lever<0){const char*e=getenv("GFS_VAR_GRAVITY_WALL_LEVERAGE");lever=!(e&&!strcmp(e,"0"));}
   for(int i=0;i<n;i++){
    double acc[2]={w->c.gravity[0],w->c.gravity[1]};
    double xt[2]={s[i].x[0],s[i].x[1]};
    if(lever&&(acc[0]!=0||acc[1]!=0)){
     const GfsFvGeometry*g=w->mesh.geometry+i;
     for(int k=0;k<g->faces;k++){
      const GfsFvNativeFace*f=g->face+k;
      if(f->j>=0)continue;                      /* a wall facet has no neighbour */
      const double an=acc[0]*f->normal[0]+acc[1]*f->normal[1];
      const double dist=f->centroid[0]*f->normal[0]+f->centroid[1]*f->normal[1];   /* generator to wall */
      for(int d=0;d<2;d++){acc[d]-=.5*an*f->normal[d];xt[d]+=.5*dist*f->normal[d];}
     }
    }
    for(int d=0;d<2;d++)potential-=s[i].m*w->c.gravity[d]*xt[d];
    if(central){
     const double rc[2]={s[i].x[0]-x0[0],s[i].x[1]-x0[1]},q=rc[0]*rc[0]+rc[1]*rc[1]+eps*eps,iq=1/sqrt(q);
     potential-=s[i].m*gm*iq;for(int d=0;d<2;d++)acc[d]-=gm*rc[d]*iq*iq*iq;
    }
    for(int d=0;d<2;d++)w->px[i][d]=-s[i].m*acc[d];
   }
   return potential;
  }}
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;
  double acc[2]={w->c.gravity[0],w->c.gravity[1]};
  for(int d=0;d<2;d++){
   potential-=s[i].m*w->c.gravity[d]*(s[i].x[d]+g->centroid[d]);
  }
  if(central){
   const double rc[2]={s[i].x[0]+g->centroid[0]-x0[0],s[i].x[1]+g->centroid[1]-x0[1]};
   const double q=rc[0]*rc[0]+rc[1]*rc[1]+eps*eps,iq=1/sqrt(q);
   potential-=s[i].m*gm*iq;
   for(int d=0;d<2;d++)acc[d]-=gm*rc[d]*iq*iq*iq;
  }
  /* The physical-face Reynolds derivative below already includes the
   * centroid translation. Adding a separate m*grad(Phi) double-counts it. */
  double rho=s[i].m/s[i].V;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;
   if(j<0)continue; /* An immobile wall sweeps no volume. */
   for(int q=0;q<f->count;q++){
    GfsFvPoint*pt=g->point+f->point+q;double value=0;
    for(int d=0;d<2;d++)value-=acc[d]*(pt->x[d]-g->centroid[d]);
    double fac=pt->weight*rho*value/f->distance;
    w->pw[i]+=.5*fac;w->pw[j]-=.5*fac;
    for(int d=0;d<2;d++){
     w->px[i][d]+=fac*pt->x[d];w->px[j][d]+=fac*(f->r[d]-pt->x[d])*vp_sign(f->mirror,d);
    }
   }
  }
 }
 return potential;
}
/* Gravitational force on every generator at the state of the last evaluation (minus the position conjugate of
 * the potential). The runner needs it separately: gravity exchanges kinetic and potential energy, and must not
 * enter the kinetic-energy closure of the thermal energy (gfs_vp_stage). Returns 0 when there is no gravity. */
int gfs_var_gravity_force(const GfsVarPressureWorkspace*w,double (*out)[2]){
 double gm,x0[2],eps;
 if(!w||!out||(!vp_central_gravity(&gm,x0,&eps)&&w->c.gravity[0]==0&&w->c.gravity[1]==0))return 0;
 for(int i=0;i<w->c.n;i++){out[i][0]=-w->px[i][0];out[i][1]=-w->px[i][1];}
 return 1;
}
/* EXPERIMENT 2026-11-27 (GFS_VAR_VOLUME_PROJECT in the runner): position-level volume matching. With the
 * geometry of state s current, move the weights by `sweeps` damped-Jacobi sweeps (from zero) of
 *   H dW = target - V,   H = B diag(A/2d) B^T  (dV_i = sum_f A_f (dW_i - dW_j) / (2 d_f)),
 * so that the geometric volumes relax towards the given material volumes. The thermal energy, mass and velocity
 * of every cell are untouched (no work): only the partition error accumulated by the rate equation is removed.
 * Cells with skip[i] != 0 keep their weight. Returns the rms relative volume error before the correction. */
double gfs_var_volume_projection(GfsVarPressureWorkspace*w,GfsVarPressureState*s,const double*target,const unsigned char*skip,int sweeps){
 const int n=w->c.n;double *dw=calloc((size_t)n,sizeof(double)),*res=malloc((size_t)n*sizeof(double)),*diag=calloc((size_t)n,sizeof(double));
 if(!dw||!res||!diag){free(dw);free(res);free(diag);return -1;}
 long double e=0;int cnt=0;
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;if(f->j<0)continue;diag[i]+=f->area/(2*f->distance);}
  if(!(skip&&skip[i])){const double q=g->V/target[i]-1;e+=q*q;cnt++;}
 }
 for(int it=0;it<sweeps;it++){
  for(int i=0;i<n;i++){
   const GfsFvGeometry*g=w->mesh.geometry+i;double r=target[i]-g->V;
   for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;const int j=f->j;if(j<0)continue;
    r-=f->area/(2*f->distance)*(dw[i]-(j<n?dw[j]:0));}
   res[i]=(skip&&skip[i])||!(diag[i]>0)?0:r/diag[i];
  }
  for(int i=0;i<n;i++)dw[i]+=.5*res[i];
 }
 for(int i=0;i<n;i++)if(!(skip&&skip[i])){s[i].W+=dw[i];s[i].fraction=s[i].W;}
 free(dw);free(res);free(diag);
 return cnt?sqrt((double)(e/cnt)):0;
}
