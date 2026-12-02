#ifndef GFS_VARIATIONAL_PRESSURE2D_H
#define GFS_VARIATIONAL_PRESSURE2D_H
/* Opt-in pressure-holonomic variational operator. This is NOT the material
 * P1 model, and does not call or modify a Riemann solver. State entropy is
 * primary; U and V are jointly reconstructed at every stage. */
typedef struct {
 int n,bc[2],dynamic;
 double L[2],gamma,kappa,power,pref,pair_limit,gravity[2],cfl;
} GfsVarPressureConfig;
typedef struct {
 double x[2],v[2],m,K,W,V,U,P;
 double fraction; int fraction_valid;
} GfsVarPressureState;
typedef struct {
 double force[2],Kdot,Wdot,Vdot,heat,entropy_factor;
 double fraction_rate;
} GfsVarPressureRate;
typedef struct {
 int failure,newton,cg,active;
 double closure,pair_ratio,energy,potential,dt,power_defect,power_scale;
 double min_entropy_factor,heat_sum,seconds;
} GfsVarPressureAudit;
typedef struct GfsVarPressureWorkspace GfsVarPressureWorkspace;
typedef struct {
 long long geometry_builds,geometry_reuses,nearest_reuses,linear_solves;
 long long gpu_solves,gpu_fallbacks,cfl_early;
 double geometry_seconds,linear_seconds;
} GfsVarPressurePerformance;
GfsVarPressureWorkspace *gfs_var_pressure_create(const GfsVarPressureConfig*);
void gfs_var_pressure_destroy(GfsVarPressureWorkspace*);
int gfs_var_pressure_evaluate(GfsVarPressureWorkspace*,GfsVarPressureState*,
                            GfsVarPressureRate*,GfsVarPressureAudit*);
/* Negative return means the original face/AV CFL already rejects this
 * trial. No force or rate from that incomplete evaluation may be consumed. */
int gfs_var_pressure_evaluate_trial(GfsVarPressureWorkspace*,GfsVarPressureState*,
 GfsVarPressureRate*,GfsVarPressureAudit*,double trial_dt);
void gfs_var_pressure_performance(const GfsVarPressureWorkspace*,GfsVarPressurePerformance*);
/* Existing fixed-polygon cylinder boundary. Slots [0,n) are material cells;
 * later slots are periodic aliases (alias>=0) or prescribed open samples.
 * Prescribed W is constant along the native ballistic exterior stream.
 * h is the ORIGINAL inlet spacing, independent of the changing owned count. */
int gfs_var_pressure_cylinder(GfsVarPressureWorkspace*,int nt,
 const GfsVarPressureState *sites,const int *alias,double h);
int gfs_var_pressure_region(GfsVarPressureWorkspace*,int nt,const GfsVarPressureState *sites,const int *alias,double h);
int gfs_var_neighbors(const GfsVarPressureWorkspace*,int i,int cap,int*j,double(*r)[2]);
typedef struct {
 double external_power,wall_heat,wall_av_force[2],external_av_power;
 int wall_faces,external_faces;
} GfsVarPressureBoundaryAudit;
void gfs_var_pressure_boundary_audit(const GfsVarPressureWorkspace*,GfsVarPressureBoundaryAudit*);
int gfs_var_pressure_set_dye(GfsVarPressureWorkspace*,const double*);
int gfs_var_pressure_get_dye_rate(GfsVarPressureWorkspace*,double*);
int gfs_var_pressure_re_metrics(GfsVarPressureWorkspace*,double*);
#endif
