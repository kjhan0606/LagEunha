/* Shape derivative of the existing mass-centroid gravitational potential. */
static long double face_gravity(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){
 int n=w->c.n;
 memset(w->px,0,n*sizeof(*w->px));memset(w->pw,0,n*sizeof(*w->pw));
 if(w->c.gravity[0]==0 && w->c.gravity[1]==0)return 0;
 long double potential=0;
 for(int i=0;i<n;i++){
  GfsFvGeometry*g=w->mesh.geometry+i;
  for(int d=0;d<2;d++){
   potential-=s[i].m*w->c.gravity[d]*(s[i].x[d]+g->centroid[d]);
  }
  /* The physical-face Reynolds derivative below already includes the
   * centroid translation. Adding a separate m*grad(Phi) double-counts it. */
  double rho=s[i].m/s[i].V;
  for(int k=0;k<g->faces;k++){
   GfsFvNativeFace*f=g->face+k;int j=f->j;
   if(j<0)continue; /* An immobile wall sweeps no volume. */
   for(int q=0;q<f->count;q++){
    GfsFvPoint*pt=g->point+f->point+q;double value=0;
    for(int d=0;d<2;d++)value-=w->c.gravity[d]*(pt->x[d]-g->centroid[d]);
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
