/* Translate the shared normal motion into pressure forces and local heat.
 * For each face, z = D(w - w_kin), where w_kin is the unconstrained
 * projection of the reconstructed velocity. A pure unresolved smooth shear
 * therefore contributes no dissipation in the absence of a pressure drive
 * and active constraints.
 *
 * b.w = (T v).M z + sum(M z^2) + lambda.w
 * lambda.w = sum(eta * lambda * Gdot) + sum(lambda * (w - eta*Gdot)).
 * The first terms are reversible work, the second terms local positive heat.
 */
#include "shared_graph.inc"
static _Thread_local double (*export_faces)[6];
static _Thread_local int export_capacity, export_count;
void gfs_var_observe_faces(double *rows,int capacity){
 export_faces=(double(*)[6])rows;export_capacity=capacity;export_count=0;
}
int gfs_var_observed_faces(void){return export_count;}

static int shared_response(GfsVarPressureWorkspace*w,GfsVarPressureState*s,FaceShapeCell*c,
 GfsVarPressureRate*r,GfsVarPressureAudit*a,double*heat_total){
 SharedGraph g={0};int nfactors=0,ok=0,low=0,high=0;
 double start=omp_get_wtime(),face_heat=0,cap_heat=0,max_gap=0,residual=0;
 if(!shared_make(w,s,c,&g)||!shared_constrained(w,&g,a,&nfactors))goto done;
 w->performance.linear_solves+=nfactors;
 w->performance.linear_seconds+=omp_get_wtime()-start;
 for(int e=0;e<g.nf;e++){
  SharedEdge edge=g.edge[e];int i=edge.i,j=edge.j;const GfsFvNativeFace*f=edge.f;
  double z=.5*((g.rate[i]-g.rate[j])-(g.kin[i]-g.kin[j]))/f->distance;
  double force=f->area*(edge.left_z+edge.right_z)*z;
  double ql=f->area*edge.left_z*z*z,qr=f->area*edge.right_z*z*z;
  if(export_faces){
   if(export_count>=export_capacity)goto done;
   double *row=export_faces[export_count++];
   row[0]=i;row[1]=j;row[2]=edge.left_z/(edge.left_z+edge.right_z);row[3]=z;row[4]=ql+qr;row[5]=f->mirror;
  }
  r[i].heat+=ql;r[j].heat+=qr;face_heat+=ql+qr;
  for(int d=0;d<2;d++){
   r[i].force[d]+=force*(.5*f->normal[d]-f->centroid[d]/f->distance);
   r[j].force[d]+=vp_sign(f->mirror,d)*force*(.5*f->normal[d]-(f->r[d]-f->centroid[d])/f->distance);
   for(int k=0;k<2;k++){
    double b=.5*force*f->normal[d];
    c[i].motion_dual[d][k]+=b*f->centroid[k];
    c[j].motion_dual[d][k]+=b*vp_sign(f->mirror,d)*vp_sign(f->mirror,k)*(f->centroid[k]-f->r[k]);
   }
  }
 }
 for(int i=0;i<g.n;i++){
  const GfsFvGeometry*geom=w->mesh.geometry+i;
  for(int k=0;k<geom->faces;k++){
   const GfsFvNativeFace*f=geom->face+k;int j=f->j;if(j<0)continue;
   double t[2],wt=f->area/(f->distance*f->distance);
   face_apply(c[i].inv,wt*f->r[0],wt*f->r[1],t);
   for(int d=0;d<2;d++){
    double b=c[i].motion_dual[d][0]*t[0]+c[i].motion_dual[d][1]*t[1];
    r[i].force[d]-=b;r[j].force[d]+=vp_sign(f->mirror,d)*b;
   }
  }
  double lambda=g.lambda[i],travel=g.rate[i]-c[i].cap_motion;
  r[i].fraction_rate=travel/w->cap[i];w->kd[i]=r[i].Wdot=g.rate[i];
  if(g.fixed[i]){
   if(g.fixed[i]>0)high++;else low++;
   double q=lambda*travel;
   if(q< -1e-13*fmax(1e-24,fabs(lambda*g.rate[i])+fabs(lambda*c[i].cap_motion)))goto done;
   r[i].heat+=fmax(0.,q);cap_heat+=fmax(0.,q);
   for(int k=0;k<w->motion_neighbors[i].count;k++){
    MotionNeighbor nb=motion_neighbor(w,i,k);
    if(motion_cap_slope(w,s,i,nb)>c[i].tie_limit)continue;
    for(int d=0;d<2;d++){
     double b=s[i].fraction*lambda*nb.grad[d]/c[i].selected;
     r[i].force[d]-=b;r[nb.owner].force[d]+=vp_sign(nb.mirror,d)*b;
     if(pair_ledger){pair_ledger[i][8+d]-=b;pair_ledger[nb.owner][8+d]+=vp_sign(nb.mirror,d)*b;}
    }
   }
  }
  max_gap=fmax(max_gap,fmax(g.lower[i]-g.rate[i],g.rate[i]-g.upper[i]));
 }
 shared_L(&g,g.rate,g.sol);double scale=0;
 for(int i=0;i<g.n;i++){
  residual=fmax(residual,fabs(g.drive[i]-g.lambda[i]-g.sol[i]));
  scale=fmax(scale,fabs(g.drive[i])+fabs(g.lambda[i])+g.diag[i]*fabs(g.rate[i]));
 }
 if(residual>2e-10*fmax(scale,1e-24)||max_gap>1e-12*fmax(1.,scale)){
  fprintf(stderr,"[SHARED_CERT_FAIL] residual=%.17g scale=%.17g gap=%.17g\n",residual,scale,max_gap);goto done;
 }
 if(getenv("GFS_VAR_FACE_AUDIT"))
  fprintf(stderr,"[SHARED_MOTION] h=%.17g lower=%d upper=%d factors=%d residual=%.5g scale=%.5g gap=%.5g Qface=%.12g Qcap=%.12g\n",w->face_horizon,low,high,nfactors,residual,scale,max_gap,face_heat,cap_heat);
 *heat_total=face_heat+cap_heat;ok=1;
 done:shared_free(&g);return ok;
}
