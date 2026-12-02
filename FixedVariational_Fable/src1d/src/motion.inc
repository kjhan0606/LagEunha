#ifndef VP_KIN_FIT_WEIGHT_DEFINED
#define VP_KIN_FIT_WEIGHT_DEFINED
/* face weight of the least-squares velocity gradient of the kinematic trace: GFS_VAR_KIN_FIT_EXP=p -> A/d^p (default 1 = A/d, adopted 2026-11-28; 2 = the earlier A/d^2;
 * see src2d/lib2d/src/face_response.inc, 2026-11-28: A/d^2 gives a close pair a 1/d leverage) */
static double vp_kin_fit_weight(double area,double distance){static int p=-1;if(p<0){const char*e=getenv("GFS_VAR_KIN_FIT_EXP");p=e?atoi(e):1;}
 return p==2?area/(distance*distance):p==1?area/distance:area;}
#endif
static MotionNeighbor motion_neighbor(const GfsVarPressureWorkspace*w,int i,int k){
 const MotionNeighbors *row=w->motion_neighbors+i;
 if(row->count>1)return row->edges[k];
 return (MotionNeighbor){w->near[i],{w->cx[i][0],w->cx[i][1]},w->mirror[i]};
}
static double motion_cap_slope(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
                              int i,MotionNeighbor nb){
 const GfsVarPressureState*sj=vp_cyl_state(w,s,nb.owner);
 return nb.grad[0]*(vp_sign(nb.mirror,0)*sj->v[0]-s[i].v[0])+nb.grad[1]*(vp_sign(nb.mirror,1)*sj->v[1]-s[i].v[1]);
}
static void motion_cap(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,int i,FaceShapeCell*c){
 int count=w->motion_neighbors[i].count;
 double minrate=HUGE_VAL,scale=0;
 for(int k=0;k<count;k++){
  double v=motion_cap_slope(w,s,i,motion_neighbor(w,i,k));minrate=fmin(minrate,v);scale=fmax(scale,fabs(v));
 }
 c->tie_limit=minrate+16*DBL_EPSILON*scale;
 int used=0;double sum=0;
 for(int k=0;k<count;k++){
  double v=motion_cap_slope(w,s,i,motion_neighbor(w,i,k));
  if(v<=c->tie_limit){sum+=v;used++;}
 }
 c->selected=used;c->cap_motion=s[i].fraction*sum/used;
}
static double motion_weight(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,
                           int i,const GfsFvNativeFace*f,double diag){
 const GfsVarPressureState*sj=vp_cyl_state(w,s,f->j);
 const double zi=sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V);
 const double zj=sqrt(w->c.gamma*sj->P*sj->m/sj->V);
 return (.5*f->area/f->distance)*(zi+zj)/diag;
}
static int motion_apply(GfsVarPressureWorkspace*w,GfsVarPressureState*s,FaceShapeCell*c,
                        GfsVarPressureRate*r,GfsVarPressureAudit*a,long double*external){
 int n=w->c.n;
 for(int i=0;i<n;i++){
  if(!(c[i].impedance_diag>0)||w->motion_neighbors[i].count<1)return 0;
  motion_cap(w,s,i,c+i);c[i].cap_dual=c[i].drive;
 }
 /* One diagonally lumped projection of the discrepancy between material
  * normal velocity and Laguerre sweep. No per-face independent mesh. */
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;int j=f->j;if(j<0)continue;
   const GfsVarPressureState*sj=vp_cyl_state(w,s,j);
   double ref=0,geom=0;
   for(int d=0;d<2;d++){
    double left=s[i].v[d],right=vp_sign(f->mirror,d)*sj->v[d];
    for(int e=0;e<2;e++){
     left+=c[i].gradv[d][e]*f->centroid[e];
     if(j<n)right+=vp_sign(f->mirror,d)*vp_sign(f->mirror,e)*c[j].gradv[d][e]*(f->centroid[e]-f->r[e]);
    }
    ref+=.5*f->normal[d]*(left+right);
    geom+=(f->centroid[d]*s[i].v[d]+(f->r[d]-f->centroid[d])*vp_sign(f->mirror,d)*sj->v[d])/f->distance;
   }
   geom+=(c[i].cap_motion-(j<n?c[j].cap_motion:0))/(2*f->distance);
   c[i].raw_motion+=motion_weight(w,s,i,f,c[i].impedance_diag)*(ref-geom);
  }
  c[i].mobility=c[i].raw_motion>=0?1-s[i].fraction:s[i].fraction;
 }
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;int j=f->j;if(j<0)continue;
   double b=c[i].drive*c[i].mobility*motion_weight(w,s,i,f,c[i].impedance_diag);
   c[i].cap_dual-=.5*b/f->distance;
   if(j<n)c[j].cap_dual+=.5*b/f->distance;
   for(int d=0;d<2;d++){
    double nface=f->normal[d];
    r[i].force[d]+=b*(.5*nface-f->centroid[d]/f->distance);
    double fj=b*(.5*nface-(f->r[d]-f->centroid[d])/f->distance);
    if(j<n)r[j].force[d]+=vp_sign(f->mirror,d)*fj;else *external-=fj*vp_cyl_state(w,s,j)->v[d];
    for(int e=0;e<2;e++){
     c[i].motion_dual[d][e]+=.5*b*nface*f->centroid[e];
     if(j<n)c[j].motion_dual[d][e]+=.5*b*nface*vp_sign(f->mirror,d)*vp_sign(f->mirror,e)*(f->centroid[e]-f->r[e]);
    }
   }
  }
 }
 for(int i=0;i<n;i++){
  const GfsFvGeometry*g=w->mesh.geometry+i;
  for(int k=0;k<g->faces;k++){
   const GfsFvNativeFace*f=g->face+k;int j=f->j;if(j<0)continue;
   double t[2],wt=vp_kin_fit_weight(f->area,f->distance);
   face_apply(c[i].inv,wt*f->r[0],wt*f->r[1],t);
   for(int d=0;d<2;d++){
    double df=c[i].motion_dual[d][0]*t[0]+c[i].motion_dual[d][1]*t[1];
    r[i].force[d]-=df;
    if(j<n)r[j].force[d]+=vp_sign(f->mirror,d)*df;else *external-=df*vp_cyl_state(w,s,j)->v[d];
   }
  }
  for(int k=0;k<w->motion_neighbors[i].count;k++){
   MotionNeighbor nb=motion_neighbor(w,i,k);int j=nb.owner;
   if(motion_cap_slope(w,s,i,nb)>c[i].tie_limit)continue;
   for(int d=0;d<2;d++){
    double f=s[i].fraction*c[i].cap_dual*nb.grad[d]/c[i].selected;
    r[i].force[d]-=f;
    if(j<n)r[j].force[d]+=vp_sign(nb.mirror,d)*f;else *external-=f*vp_cyl_state(w,s,j)->v[d];
   }
  }
 }
 return 1;
}
