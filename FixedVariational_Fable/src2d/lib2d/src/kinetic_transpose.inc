static void kinetic_trace_transpose_serial(GfsVarPressureWorkspace*w,FaceShapeCell*c,GfsVarPressureRate*r,const SharedGraph*g){
 for(int k=0;k<g->nf;k++){
  SharedEdge edge=g->edge[k];int i=edge.i,j=edge.j;const GfsFvNativeFace*f=edge.f;
  /* metric split: the reaction is T^T K D y with y = R^-1 l (stored in peff), K = this graph's metric */
  double z=vp_metric_split()?.5*(g->peff[i]-g->peff[j])/f->distance:.5*((g->rate[i]-g->rate[j])-(g->kin[i]-g->kin[j]))/f->distance;
  double force=vp_volume_graph()?f->area*(g->peff[i]-g->peff[j]):f->area*(edge.left_z+edge.right_z)*z;
  const double li=vp_face_velocity_impedance()?edge.left_z/(edge.left_z+edge.right_z):.5,lj=1-li;
  if(vp_trace_split()){      /* transpose of the split target (shared_graph.inc) */
   double aj,gi[2],gj[2];
   if(vp_trace_split()>=4)vp_blend_coef(f->normal,f->centroid,f->r,f->distance,vp_phi_e[k],&aj,gi,gj);
   else vp_split_coef(vp_trace_split(),f->normal,f->centroid,f->distance,&aj,gi,gj);
   for(int d=0;d<2;d++){
    r[i].force[d]+=force*((1-aj)*f->normal[d]-f->centroid[d]/f->distance);
    r[j].force[d]+=vp_sign(f->mirror,d)*force*(aj*f->normal[d]-(f->r[d]-f->centroid[d])/f->distance);
    for(int k=0;k<2;k++){
     c[i].motion_dual[d][k]+=force*f->normal[d]*gi[k];
     c[j].motion_dual[d][k]+=force*f->normal[d]*vp_sign(f->mirror,d)*vp_sign(f->mirror,k)*gj[k];
    }
   }
   continue;
  }
  for(int d=0;d<2;d++){
   r[i].force[d]+=force*(li*f->normal[d]-f->centroid[d]/f->distance);
   r[j].force[d]+=vp_sign(f->mirror,d)*force*(lj*f->normal[d]-(f->r[d]-f->centroid[d])/f->distance);
   for(int k=0;k<2;k++){
    c[i].motion_dual[d][k]+=vp_trace_grad()*li*force*f->normal[d]*f->centroid[k];
    c[j].motion_dual[d][k]+=vp_trace_grad()*lj*force*f->normal[d]*vp_sign(f->mirror,d)*vp_sign(f->mirror,k)*(f->centroid[k]-f->r[k]);
   }
  }
 }
 /* Faces to prescribed exterior samples: same reaction on generator i; the part that would act on the
  * prescribed generator does work on the exterior (vp_weight_external). */
 for(int k=0;k<g->nx;k++){
  SharedEdge edge=g->xedge[k];int i=edge.i;const GfsFvNativeFace*f=edge.f;const GfsVarPressureState*sj=w->sites+edge.j;
  const double z=.5*(vp_metric_split()?g->peff[i]:g->rate[i]-g->kin[i])/f->distance,force=f->area*(edge.left_z+edge.right_z)*z;
  const double li=vp_face_velocity_impedance()?edge.left_z/(edge.left_z+edge.right_z):.5,lj=1-li;
  if(vp_trace_split()){
   double aj,gi[2],gj[2];
   if(vp_trace_split()>=4)vp_blend_coef(f->normal,f->centroid,f->r,f->distance,vp_phi_x[k],&aj,gi,gj);
   else vp_split_coef(vp_trace_split(),f->normal,f->centroid,f->distance,&aj,gi,gj);
   for(int d=0;d<2;d++){
    r[i].force[d]+=force*((1-aj)*f->normal[d]-f->centroid[d]/f->distance);
    vp_weight_external+=force*(aj*f->normal[d]-(f->r[d]-f->centroid[d])/f->distance)*sj->v[d];
    for(int k=0;k<2;k++)c[i].motion_dual[d][k]+=force*f->normal[d]*gi[k];
   }
   continue;
  }
  for(int d=0;d<2;d++){
   r[i].force[d]+=force*(li*f->normal[d]-f->centroid[d]/f->distance);
   vp_weight_external+=force*(lj*f->normal[d]-(f->r[d]-f->centroid[d])/f->distance)*sj->v[d];
   for(int k=0;k<2;k++)c[i].motion_dual[d][k]+=vp_trace_grad()*li*force*f->normal[d]*f->centroid[k];
  }
 }
 for(int i=0;i<g->n;i++){
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;
   if(j<0){      /* GFS_VAR_WALL_FIT: the image velocity v - 2 (v.n) n depends on v_i: reaction -2 n (n.b) */
    if(vp_wall_fit()&&f->distance>0){double t[2],wt=vp_kin_fit_weight(f->area,f->distance),nb=0;vp_grad_sens(c+i,f->r,wt,t);
     for(int d=0;d<2;d++)nb+=f->normal[d]*(c[i].motion_dual[d][0]*t[0]+c[i].motion_dual[d][1]*t[1]);
     for(int d=0;d<2;d++)r[i].force[d]-=2*f->normal[d]*nb;}
    continue;}
   double t[2],wt=vp_kin_fit_weight(f->area,f->distance);
   vp_grad_sens(c+i,f->r,wt,t);
   for(int d=0;d<2;d++){
    double b=c[i].motion_dual[d][0]*t[0]+c[i].motion_dual[d][1]*t[1];
    r[i].force[d]-=b;
    if(j<w->c.n)r[j].force[d]+=vp_sign(f->mirror,d)*b;
    else vp_weight_external+=b*w->sites[j].v[d];   /* the velocity fit of cell i uses the sample too */
   }
  }
 }
}
/* 2026-12-02: the same transpose with per-cell gathers over the incidence lists (face_response.inc), in the serial order
 * of the edges and then of the faces: bitwise the serial routine. Meshes with exterior samples, the trace-split modes
 * and GFS_VAR_SERIAL_GATHER=1 use the serial routine. */
static void kinetic_trace_transpose(GfsVarPressureWorkspace*w,FaceShapeCell*c,GfsVarPressureRate*r,const SharedGraph*g){
 const int n=g->n;
 /* v218 (2026-12-06): meshes with exterior samples (the cylinder) take the parallel gathers too; the faces to the samples
  * are added in the serial order: the exterior edges after all edges, and the work on the samples after the gathers
  * (only the global sum vp_weight_external depends on that order). GFS_VAR_KT_EXT_SERIAL=1: the serial routine. */
 static int ksx=-1;if(ksx<0){const char*e=getenv("GFS_VAR_KT_EXT_SERIAL");ksx=e&&!strcmp(e,"1");}
 if(!vp_inc_ok||((vp_has_ext||g->nx)&&ksx)||vp_trace_split()||n!=w->c.n){kinetic_trace_transpose_serial(w,c,r,g);return;}
 const long T=vp_fo[n];
 int*ek=malloc((size_t)(T+1)*sizeof(int));double*bq=malloc(2*(size_t)T*sizeof(double)+16);
 if(!ek||!bq){free(ek);free(bq);kinetic_trace_transpose_serial(w,c,r,g);return;}
 (void)vp_metric_split();(void)vp_volume_graph();(void)vp_face_velocity_impedance();(void)vp_trace_grad();
 #pragma omp parallel for schedule(static)
 for(long q=0;q<T;q++)ek[q]=-1;
 int bad=0;
 #pragma omp parallel for schedule(static) reduction(|:bad)
 for(int k=0;k<g->nf;k++){const SharedEdge e=g->edge[k];const long d=e.f-w->mesh.geometry[e.i].face;
  if(d<0||d>=w->mesh.geometry[e.i].faces){bad=1;continue;}ek[vp_fo[e.i]+d]=k;}
 if(bad){free(ek);free(bq);kinetic_trace_transpose_serial(w,c,r,g);return;}
 #pragma omp parallel for schedule(static)
 for(int t=0;t<n;t++)for(long q=vp_io[t];q<vp_io[t+1];q++){
  const long sl=vp_inc[q]>>2;const int k=ek[sl];if(k<0)continue;
  SharedEdge edge=g->edge[k];int i=edge.i,j=edge.j;const GfsFvNativeFace*f=edge.f;
  double z=vp_metric_split()?.5*(g->peff[i]-g->peff[j])/f->distance:.5*((g->rate[i]-g->rate[j])-(g->kin[i]-g->kin[j]))/f->distance;
  double force=vp_volume_graph()?f->area*(g->peff[i]-g->peff[j]):f->area*(edge.left_z+edge.right_z)*z;
  const double li=vp_face_velocity_impedance()?edge.left_z/(edge.left_z+edge.right_z):.5,lj=1-li;
  if(t==i){
   for(int d=0;d<2;d++){
    r[i].force[d]+=force*(li*f->normal[d]-f->centroid[d]/f->distance);
    for(int kk=0;kk<2;kk++)c[i].motion_dual[d][kk]+=vp_trace_grad()*li*force*f->normal[d]*f->centroid[kk];
   }
  }else if(t==j){
   for(int d=0;d<2;d++){
    r[j].force[d]+=vp_sign(f->mirror,d)*force*(lj*f->normal[d]-(f->r[d]-f->centroid[d])/f->distance);
    for(int kk=0;kk<2;kk++)c[j].motion_dual[d][kk]+=vp_trace_grad()*lj*force*f->normal[d]*vp_sign(f->mirror,d)*vp_sign(f->mirror,kk)*(f->centroid[kk]-f->r[kk]);
   }
  }
 }
 /* faces to prescribed exterior samples, after all edges, in their order (as the serial routine) */
 for(int k=0;k<g->nx;k++){
  SharedEdge edge=g->xedge[k];int i=edge.i;const GfsFvNativeFace*f=edge.f;const GfsVarPressureState*sj=w->sites+edge.j;
  const double z=.5*(vp_metric_split()?g->peff[i]:g->rate[i]-g->kin[i])/f->distance,force=f->area*(edge.left_z+edge.right_z)*z;
  const double li=vp_face_velocity_impedance()?edge.left_z/(edge.left_z+edge.right_z):.5,lj=1-li;
  for(int d=0;d<2;d++){
   r[i].force[d]+=force*(li*f->normal[d]-f->centroid[d]/f->distance);
   vp_weight_external+=force*(lj*f->normal[d]-(f->r[d]-f->centroid[d])/f->distance)*sj->v[d];
   for(int k=0;k<2;k++)c[i].motion_dual[d][k]+=vp_trace_grad()*li*force*f->normal[d]*f->centroid[k];
  }
 }
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++){
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;const long sl=vp_fo[i]+k;
   if(f->j<0&&!(vp_wall_fit()&&f->distance>0)){bq[2*sl]=bq[2*sl+1]=0;continue;}
   double t[2],wt=vp_kin_fit_weight(f->area,f->distance);
   vp_grad_sens(c+i,f->r,wt,t);
   for(int d=0;d<2;d++)bq[2*sl+d]=c[i].motion_dual[d][0]*t[0]+c[i].motion_dual[d][1]*t[1];
  }
 }
 #pragma omp parallel for schedule(static)
 for(int t=0;t<n;t++)for(long q=vp_io[t];q<vp_io[t+1];q++){
  const long sl=vp_inc[q]>>2;const int role=(int)(vp_inc[q]&3),i=vp_own[sl];
  const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-vp_fo[i]);
  if(f->j<0){if(vp_wall_fit()&&(role&1)){const double nb=f->normal[0]*bq[2*sl]+f->normal[1]*bq[2*sl+1];for(int d=0;d<2;d++)r[t].force[d]-=2*f->normal[d]*nb;}continue;}
  for(int d=0;d<2;d++){
   const double b=bq[2*sl+d];
   if(role&1)r[t].force[d]-=b;
   if(role&2)r[t].force[d]+=vp_sign(f->mirror,d)*b;
  }
 }
 /* the velocity fit of a cell next to a sample: the work on the sample, in the serial order of (cell, face, d) */
 if(vp_has_ext){
  unsigned char*hx=malloc((size_t)n+1);      /* v223: the scan for such cells in parallel */
  if(hx){
   #pragma omp parallel for schedule(static)
   for(int i=0;i<n;i++){const GfsFvGeometry*geom=w->mesh.geometry+i;unsigned char h=0;for(int k=0;k<geom->faces;k++)if(geom->face[k].j>=w->c.n)h=1;hx[i]=h;}}
  for(int i=0;i<n;i++){
   if(hx&&!hx[i])continue;
   const GfsFvGeometry*geom=w->mesh.geometry+i;
   for(int k=0;k<geom->faces;k++){
    const GfsFvNativeFace*f=geom->face+k;const int j=f->j;if(j<w->c.n)continue;
    const long sl=vp_fo[i]+k;
    for(int d=0;d<2;d++){const double b=bq[2*sl+d];vp_weight_external+=b*w->sites[j].v[d];}
   }
  }
  free(hx);
 }
 free(ek);free(bq);
}
