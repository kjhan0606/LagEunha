#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/VariationalSharedFaceEvolution_20261120_v1/conservative_surface/standard_pairs/impedance_trace/local_fraction/common_rate/integrated_fluid_work/shock_weight_impedance/face_motion/pressure_history/planar/face_difference/material_work/thermal.h"
#include "gfs_variational_energy_stage.h"
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/gfs_fv_native.h"
void gfs_var_face_horizon(GfsVarPressureWorkspace*,double);
static int gfs_vp_stage(int n,const GfsVarPressureConfig*c,
 const GfsVarPressureState*b,const GfsVarPressureState*a,
 const GfsVarPressureRate*r,double h,int stage,const GfsVarPressureRate *first_rates,GfsVarPressureState*out){
 for(int i=0;i<n;i++){
  out[i]=a[i];
  for(int d=0;d<2;d++){
   double dx=a[i].x[d]-b[i].x[d];
   if(c->bc[d]==0)dx-=c->L[d]*nearbyint(dx/c->L[d]);
   double step=dx+h*a[i].v[d];
   if(c->bc[d]==0&&fabs(step)>=.5*c->L[d])return 0;
   out[i].x[d]=b[i].x[d]+(stage==1?1:.5)*step;
   out[i].v[d]=(stage==1?0:.5*b[i].v[d])+
                (stage==1?1:.5)*(a[i].v[d]+h*r[i].force[d]/a[i].m);
   if(c->bc[d]==0)out[i].x[d]-=c->L[d]*floor(out[i].x[d]/c->L[d]);
   else {
    int lower=gfs_fv_boundary_type(c->bc[d],0),upper=gfs_fv_boundary_type(c->bc[d],1);
    if(!isfinite(out[i].x[d])||(lower==1 && out[i].x[d]<=0)||(upper==1 && out[i].x[d]>=c->L[d]))return 0;
   }
  }
  double thermal_power=a[i].U*r[i].Kdot/a[i].K - a[i].P*r[i].Vdot;
  MaterialThermalStart first;
   if(stage==1){
    out[i].U=material_thermal_predict(2,b[i].U,h,r[i].force,thermal_power,&first);
   }else{
    first.force[0]=first_rates[i].force[0];first.force[1]=first_rates[i].force[1];
    first.thermal_power=b[i].U/b[i].K*first_rates[i].Kdot-b[i].P*first_rates[i].Vdot;
    out[i].U=material_thermal_correct(2,b[i].U,b[i].m,h,&first,r[i].force,thermal_power);
   }
  if(!(out[i].U>0) || !isfinite(out[i].U))return 0;
  if(c->dynamic){
   out[i].W=(stage==1?0:.5*b[i].W)+(stage==1?1:.5)*(a[i].W+h*r[i].Wdot);
   out[i].fraction=out[i].W;out[i].fraction_valid=1;
   if(!isfinite(out[i].W))return 0;
  }
  if(!(out[i].K>0)||!isfinite(out[i].K)||!isfinite(out[i].v[0])||!isfinite(out[i].v[1]))return 0;
 }
 return 1;
}

/* Integrate d(E)=v_eval.F+dU using the same active duration as each force.
 * Use internal energy directly to avoid subtracting the background kinetic energy. */
static int finish_intervals(int n, const GfsVarPressureConfig *c,
 const GfsVarPressureState *b, const GfsVarPressureState *predict,
 const GfsVarPressureState *half, const GfsVarPressureRate *left,
 const GfsVarPressureRate *right, double dt, GfsVarPressureState *out){
 const double h=.5*dt;
 for(int i=0;i<n;i++){
  const GfsVarPressureState *a=predict+i;
  out[i]=*a;
  long double du=h*((long double)b[i].U/b[i].K*left[i].Kdot-b[i].P*left[i].Vdot+
                        (long double)a->U/a->K*right[i].Kdot-a->P*right[i].Vdot);
  for(int d=0;d<2;d++){
   const double dx=h*a->v[d];
   const long double impulse=h*((long double)left[i].force[d]+right[i].force[d]);
   out[i].x[d]=half[i].x[d]+dx;
   if(c->bc[d]==0){
    if(fabs(dx)>=.5*c->L[d])return 0;
    out[i].x[d]-=c->L[d]*floor(out[i].x[d]/c->L[d]);
   }else{
    int lo=gfs_fv_boundary_type(c->bc[d],0),hi=gfs_fv_boundary_type(c->bc[d],1);
    if((lo==1 && out[i].x[d]<=0)||(hi==1 && out[i].x[d]>=c->L[d]))return 0;
   }
   out[i].v[d]=b[i].v[d]+impulse/b[i].m;
   du+=h*right[i].force[d]*((long double)a->v[d]-b[i].v[d])-impulse*impulse/(2.*b[i].m);
   if(!isfinite(out[i].v[d])||!isfinite(out[i].x[d]))return 0;
  }
  out[i].U=b[i].U+du;
  if(!(out[i].U>0) || !isfinite(out[i].U))return 0;
  out[i].fraction=out[i].W=half[i].W+h*right[i].Wdot;
  out[i].fraction_valid=1;
  if(!isfinite(out[i].W))return 0;
 }
 return 1;
}
