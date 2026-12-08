#include "../gfs_fixed_cylinder_contact.h"
/* Supply the already-tested cylinder padding to the variational operator.
 * This callback constructs boundary samples only. It calls no hydro RHS. */
static int gfs_vp_cylinder_boundary(SimParameters*s,GfsVarPressureWorkspace*w,
 const GfsVarPressureState*state,double time){
 int n=VORO_NP(s);treevorostressrk4particletype*saved=(void*)VORORK4_TBP(s);
 /* v216 (2026-12-06): the work arrays persist between calls (a fresh array of all particles at every call cost its
  * page faults) and the per-particle loops run in parallel; every element is computed as before (bit-identical) */
 static treevorostressrk4particletype*copy=NULL;static long ncopy=0;
 static long long*ids=NULL;static long nids=0;static GfsVarPressureState*all=NULL;static long nall=0;
 if(n>ncopy){free(copy);copy=malloc((size_t)n*sizeof(*copy));ncopy=copy?n:0;}
 if(!copy)return 0;
 #pragma omp parallel for schedule(static) if(n>8192)
 for(long c0=0;c0<n;c0+=4096){const long c1=c0+4096<n?c0+4096:n;memcpy(copy+c0,saved+c0,(size_t)(c1-c0)*sizeof(*copy));}
 #pragma omp parallel for schedule(static) if(n>8192)
 for(int i=0;i<n;i++){
  copy[i].x=state[i].x[0];copy[i].y=state[i].x[1];copy[i].vx=state[i].v[0];copy[i].vy=state[i].v[1];
  copy[i].weight.W=state[i].W;copy[i].weight_thermal.V=state[i].V;copy[i].weight_thermal.U=state[i].U;
 }
 if(VORORK4_TBPP(s))return 0;
 VORORK4_TBP(s)=(void*)copy;
 if(!gfs_material_evaluation_set(time,1e-4,1)){VORORK4_TBP(s)=(void*)saved;fprintf(stderr,"[CYL_BOUNDARY_FAIL] t=%.9g evaluation_set\n",time);return 0;}
 gfs_material_cylinder_padding(s,0);gfs_material_evaluation_clear();
 int nt=n+VORO_NPAD(s);
 if(n>nids){free(ids);ids=malloc((size_t)n*sizeof(*ids));nids=ids?n:0;}
 if(nt>nall){free(all);all=malloc((size_t)nt*sizeof(*all));nall=all?nt:0;}
 if(ids){
  #pragma omp parallel for schedule(static) if(n>8192)
  for(int i=0;i<n;i++)ids[i]=PINDX(copy+i);}
 const GfsCylinderMaterialSites*b=gfs_material_cylinder_sites(n,nt,ids);int ok=b&&all;
 if(!ok)fprintf(stderr,"[CYL_BOUNDARY_FAIL] t=%.9g sites %d\n",time,b!=NULL);
 if(ok){
  treevorostressrk4particletype*pad=(void*)VORORK4_TBPP(s);double gamma=GAS_GAMMA(s);
  #pragma omp parallel for schedule(static) if(nt>8192)
  for(int j=0;j<nt;j++){
   treevorostressrk4particletype*p=j<n?copy+j:pad+j-n;
   double V=p->weight_thermal.V,U=p->weight_thermal.U,m=p->mass,P=(gamma-1)*U/V;
   all[j]=(GfsVarPressureState){{p->x,p->y},{p->vx,p->vy},m,P*pow(V/m,gamma),p->weight.W,V,U,P};
  }
  ok=gfs_var_pressure_cylinder(w,nt,all,b->alias,SIMBOX(s).x.max/NX(s));
  if(!ok)fprintf(stderr,"[CYL_BOUNDARY_FAIL] t=%.9g geometry with the exterior samples (n %d, exterior %d)\n",time,n,nt-n);
  const char*dump=getenv("GFS_VAR_CYLINDER_INPUT_DUMP");
  if(ok&&dump){
   FILE*f=fopen(dump,"wb");int dims[2]={n,nt};
   if(!f||fwrite(dims,sizeof(dims),1,f)!=1||fwrite(all,sizeof(*all),nt,f)!=(size_t)nt||
      fwrite(b->alias,sizeof(int),nt,f)!=(size_t)nt||fclose(f))ok=0;
  }
 }
 my_free(VORORK4_TBPP(s));VORORK4_TBPP(s)=NULL;VORO_NPAD(s)=0;
 VORORK4_TBP(s)=(void*)saved;return ok;
}
int gfs_var_set_extensive(GfsVarPressureWorkspace*,int);
/* A generator that reaches the solid is stopped there: its position is returned to the fluid side and the
 * inward normal velocity removed (gfs_fixed_cylinder_contact, unchanged). With heat != 0 the kinetic energy of
 * that normal motion becomes heat of the same cell (stagnation at the wall), so the step conserves energy;
 * *change then reports what is still unaccounted (zero). heat = 0 is the 2026-11-20 behaviour (loss booked
 * as "contact_ke"), used for the provisional half-step state only. */
static int gfs_vp_cylinder_contact(int n,GfsVarPressureState*s,double*change,int heat){
 long double e=0;
 for(int i=0;i<n;i++){
  double before=.5*s[i].m*(s[i].v[0]*s[i].v[0]+s[i].v[1]*s[i].v[1]);
  if(!gfs_fixed_cylinder_contact(&s[i].x[0],&s[i].x[1],&s[i].v[0],&s[i].v[1]))return 0;
  const double de=.5*s[i].m*(s[i].v[0]*s[i].v[0]+s[i].v[1]*s[i].v[1])-before;
  if(heat&&de!=0){const double U=s[i].U-de;s[i].K*=U/s[i].U;s[i].P*=U/s[i].U;s[i].U=U;}
  else e+=de;
 }
 *change=e;return 1;
}
/* Recompute the same closure after restart/entry/exit without advancing time.
 * Initial t=0 data retain their standard uniform rho/P and fixed polygon. */
/* FIX 2026-12-04 (found by Fable's review): this refresh evaluates the operator before the stepper is entered; the
 * library caches each switch at its first use, so the adopted defaults must be installed here as well. Without this
 * every cylinder run had the switches missing from its environment file at their library defaults (no head-on
 * repulsion GFS_VAR_AV_SQUEEZE=2, no GFS_VAR_HEAT_EXACT). */
static void gfs_var_adopted_defaults(void);
static int gfs_vp_cylinder_refresh(SimParameters*s,double t){
 gfs_var_adopted_defaults();
 /* Cylinder/material_boundary.inc (prebuilt libcyl.a) calls this once at start-up for the restart state and
  * afterwards only after entry/exit events. */
 static int gfs_material_cylinder_handoff=-1;gfs_material_cylinder_handoff++;
 if(NID(s)!=1)return 0;
 int n=VORO_NP(s);double gamma=GAS_GAMMA(s),h=SIMBOX(s).x.max/NX(s);
 const char*frozen=getenv("GFS_VAR_PRESSURE_FROZEN");int dynamic=!(frozen&&!strcmp(frozen,"1"));
 GfsVarPressureConfig c={.n=n,.bc={2,0},.dynamic=dynamic,.L={SIMBOX(s).x.max,SIMBOX(s).y.max},
  .gamma=gamma,.kappa=.4,.power=.2,.pref=2.5,.pair_limit=.9,.cfl=.2};
 GfsVarPressureWorkspace*w=gfs_var_pressure_create(&c);GfsVarPressureState*a=calloc(n,sizeof(*a));
 GfsVarPressureRate*r=calloc(n,sizeof(*r));GfsVarPressureAudit audit={0};
 treevorostressrk4particletype*p=(void*)VORORK4_TBP(s);int ok=w&&a&&r;
 if(ok)for(int i=0;i<n;i++){
  double m=p[i].mass,V=p[i].weight_thermal.V,U=p[i].weight_thermal.U,P=(gamma-1)*U/V;
  a[i]=(GfsVarPressureState){{p[i].x,p[i].y},{p[i].vx,p[i].vy},m,P*pow(V/m,gamma),
    p[i].weight.W,V,U,P};
 }
 /* same energy coordinate as the evolution (gfs_variational_pressure_native): with the extensive energy the
  * refresh keeps U of every cell, so an entry/exit handoff does not change the energy ledger */
 {const char*coord=getenv("LAG_VAR_EXTENSIVE_ENERGY");if(ok&&coord&&!strcmp(coord,"1"))ok=gfs_var_set_extensive(w,1);}
 if(ok)ok=gfs_vp_cylinder_boundary(s,w,a,t)&&gfs_var_pressure_evaluate(w,a,r,&audit);
 double projection=0;
 if(ok)for(int i=0;i<n;i++){
  {const double q=fabs(a[i].V/p[i].weight_thermal.V-1);
   if(q>projection&&q>1e-8&&!gfs_material_cylinder_handoff)fprintf(stderr,"[VAR_CYLINDER_REFRESH] cell %d x=(%.6g,%.6g) V_file=%.9g V_now=%.9g W_file=%.9g W_now=%.9g\n",i,p[i].x,p[i].y,p[i].weight_thermal.V,a[i].V,p[i].weight.W,a[i].W);}
  projection=fmax(projection,fabs(a[i].V/p[i].weight_thermal.V-1));
  p[i].weight.W=a[i].W;p[i].weight.pi=0;p[i].weight_thermal.V=a[i].V;p[i].weight_thermal.U=a[i].U;
  p[i].volume=a[i].V;p[i].ie=a[i].U;p[i].den=a[i].m/a[i].V;p[i].pressure=a[i].P;
  p[i].csound=sqrt(gamma*a[i].P*a[i].V/a[i].m);p[i].stress.K=a[i].K;
 }
 fprintf(stderr,"[VAR_CYLINDER_REFRESH] t=%.17g n=%d ok=%d failure=%d V_projection=%.17g power=%.17g closure=%.17g\n",t,n,ok,audit.failure,projection,audit.power_defect,audit.closure);
 /* A restart must reproduce the stored volumes. After an entry/exit event the cells next to the exchanged
  * column meet a neighbour with the stream weight instead of an evolved one; with dynamic weights the
  * volume is the geometric one by definition (mass and energy of every cell are unchanged). */
 if(projection>1e-8&&!gfs_material_cylinder_handoff)ok=0;
 gfs_var_pressure_destroy(w);free(a);free(r);return ok;
}

/* GFS_VAR_MERGE (Cylinder/material_boundary.inc): geometry of the present (unmerged) state, kept until
 * gfs_material_cylinder_merge_end; gfs_material_cylinder_merge_weight returns the weight of one generator at c
 * that keeps the outer faces of the cells cell[0..m-1] (library gfs_var_merge_weight). */
extern int gfs_var_merge_weight(const GfsVarPressureWorkspace*,const GfsVarPressureState*,int,const int*,const double[2],double[6]);
static GfsVarPressureWorkspace*gfs_vp_merge_w;static GfsVarPressureState*gfs_vp_merge_a;
void gfs_material_cylinder_merge_end(void){
 if(gfs_vp_merge_w)gfs_var_pressure_destroy(gfs_vp_merge_w);free(gfs_vp_merge_a);gfs_vp_merge_w=NULL;gfs_vp_merge_a=NULL;
}
int gfs_material_cylinder_merge_begin(SimParameters*s,double t){
 gfs_material_cylinder_merge_end();
 if(NID(s)!=1)return 0;
 int n=VORO_NP(s);double gamma=GAS_GAMMA(s);
 const char*frozen=getenv("GFS_VAR_PRESSURE_FROZEN");int dynamic=!(frozen&&!strcmp(frozen,"1"));
 GfsVarPressureConfig c={.n=n,.bc={2,0},.dynamic=dynamic,.L={SIMBOX(s).x.max,SIMBOX(s).y.max},
  .gamma=gamma,.kappa=.4,.power=.2,.pref=2.5,.pair_limit=.9,.cfl=.2};
 GfsVarPressureWorkspace*w=gfs_var_pressure_create(&c);GfsVarPressureState*a=calloc(n,sizeof(*a));
 GfsVarPressureRate*r=calloc(n,sizeof(*r));GfsVarPressureAudit audit={0};
 treevorostressrk4particletype*p=(void*)VORORK4_TBP(s);int ok=w&&a&&r;
 if(ok)for(int i=0;i<n;i++){
  double m=p[i].mass,V=p[i].weight_thermal.V,U=p[i].weight_thermal.U,P=(gamma-1)*U/V;
  a[i]=(GfsVarPressureState){{p[i].x,p[i].y},{p[i].vx,p[i].vy},m,P*pow(V/m,gamma),p[i].weight.W,V,U,P};
 }
 {const char*coord=getenv("LAG_VAR_EXTENSIVE_ENERGY");if(ok&&coord&&!strcmp(coord,"1"))ok=gfs_var_set_extensive(w,1);}
 if(ok)ok=gfs_vp_cylinder_boundary(s,w,a,t)&&gfs_var_pressure_evaluate(w,a,r,&audit);
 free(r);
 if(!ok){if(w)gfs_var_pressure_destroy(w);free(a);return 0;}
 gfs_vp_merge_w=w;gfs_vp_merge_a=a;return 1;
}
int gfs_material_cylinder_merge_weight(int m,const int*cell,const double c[2],double out[6]){
 return gfs_vp_merge_w?gfs_var_merge_weight(gfs_vp_merge_w,gfs_vp_merge_a,m,cell,c,out):0;
}
