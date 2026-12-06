/* Periodic 3D specialization of the shared-face variational operator.
 * The strict native mesh owns the actual polyhedra. The moving weight bound,
 * impedance graph and active-set solve use the same convention as 1D/2D. */
#include "../gfs_fv_native.h"
#include "../gfs_variational_energy_stage.h"
typedef struct {double x[3],v[3],m,V,P,U,K;union {double W;double fraction;};} GfsVarPressureState;
typedef struct {double inv[3][3],gradv[3][3],gradp[3],visc[3][3],vinv[3][3];
    double contact_force[3],cov_work,cap_motion,tie_limit; long double drive; int selected;} FaceShapeCell;
typedef struct {int n;double gamma,L[3];int bc[3];} Var3Config;
typedef Var3Config GfsVarPressureConfig;
typedef struct {int j;double grad[3];} Var3Neighbor;
typedef struct {int (*support_cuts)[3];int cut_count,cut_capacity,*ordering,ordering_ready;struct ContactCache *contact_cache;const GfsVarPressureState *blend_base;Var3Config c;GfsFvMesh mesh;double *cap,face_horizon,linear_seconds;
    int *row,*near_row; Var3Neighbor *near; struct FaceSolveHistory *face_history;} GfsVarPressureWorkspace;
typedef struct {int active;} GfsVarPressureAudit;
typedef struct {double force[3],Kdot,etadot,Vdot,heat;} Var3Rate;
static inline double vp_sign(int mirror,int d){return (mirror&(1<<d))?-1.:1.;}
static double v3_dot(const double a[3],const double b[3]){
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
static double v3_slope(const GfsVarPressureState*s,int i,Var3Neighbor e){
    double rate=0;for(int d=0;d<3;d++)rate+=e.grad[d]*(s[e.j].v[d]-s[i].v[d]);return rate;
}
static void motion_cap(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,int i,FaceShapeCell*c){
    double minrate=INFINITY,scale=0,sum=0;
    for(int k=w->near_row[i];k<w->near_row[i+1];k++){
        double v=v3_slope(s,i,w->near[k]);minrate=fmin(minrate,v);scale=fmax(scale,fabs(v));
    }
    c->tie_limit=minrate+16*DBL_EPSILON*scale;c->selected=0;
    for(int k=w->near_row[i];k<w->near_row[i+1];k++){
        double v=v3_slope(s,i,w->near[k]);if(v<=c->tie_limit){c->selected++;sum+=v;}
    }
    c->cap_motion=s[i].fraction*(sum/c->selected);
}
static int v3_pair_signal_on(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_PAIR_SIGNAL");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 (same law as 1D/2D): the weight equation uses the pair impedance of
 * the pair viscosity of the same face; v3_last_delta = delta of the last v3_viscosity call (thread). */
static int v3_weight_pair_impedance(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WEIGHT_PAIR_IMPEDANCE");v=e&&!strcmp(e,"1");}return v;}
static int v3_ownership_local(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_OWNERSHIP_LOCAL");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_OWNERSHIP_BOUND=k (cd75a, 2026-12-07; default 0 = off; same law as 2D shared_graph.inc v233 and 1D p39,
 * Docs/OWNERSHIP_METRIC_SPLIT_2026-12-06.md): |W_i - W_j| <= k d^2 for neighbours, in the closure with the metric split;
 * the multipliers are found at the slip stage (gfs_variational3d_evolve.inc). GFS_VAR_OWNERSHIP_LOCAL=1 excludes it. */
static double v3_own_bound(void){static double v=-1;if(v<0){const char*e=getenv("GFS_VAR_OWNERSHIP_BOUND");v=e?atof(e):0;if(!(v>0)||v3_ownership_local())v=0;}return v;}
static int v3_ownership_barrier(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_OWNERSHIP_BARRIER");v=e&&!strcmp(e,"1");}return v;}
static _Thread_local double v3_last_delta=0;
static double *v3_facedelta=NULL;
static void v3_pair_Z(double delta,double gamma,double ri,double rj,double ci,double cj,double*Zi,double*Zj){
    double zi=ri*ci,zj=rj*cj,cp=v3_pair_signal_on()?fmax(ci,cj):0;
    double bi=.25*(gamma+1)*delta*zj/(zi+zj),bj=.25*(gamma+1)*delta*zi/(zi+zj);
    *Zi=ri*(hypot(cp>0?cp:ci,bi)+bi);*Zj=rj*(hypot(cp>0?cp:cj,bj)+bj);
}
/* Pair viscosity pressure of every face of the current evaluation (cell offset + face index), kept
 * for the weight equation (GFS_VAR_WEIGHT_SHOCK_IMPEDANCE, same law as 1D/2D): the total face
 * pressure p* = pbar + q sets the wave impedances. Each cell writes its own slots (parallel safe). */
static double *v3_faceq=NULL;static long *v3_faceq_off=NULL;static long v3_faceq_cap=0;static int v3_faceq_n=0;
static int v3_shock_impedance(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_WEIGHT_SHOCK_IMPEDANCE");v=e?atoi(e):0;}return v;}
static double v3_wave_impedance(double gamma,double pstar,double p){
    if(!(p>0)||!(pstar>0))return 1;
    const double x=pstar/p,e=(gamma-1)/(2*gamma);
    if(x>=1)return sqrt(1+(gamma+1)/(2*gamma)*(x-1));
    const double d=1-pow(x,e);
    return d>1e-12?e*(1-x)/d:1;
}
#define GFS_SHARED_RELATIVE_FRAME
#define GFS_VAR_ACCUMULATE_LINEAR_TIME(w,seconds) ((w)->linear_seconds+=(seconds))
#include "native_graph.inc"
#include "contact.inc"
#undef GFS_VAR_ACCUMULATE_LINEAR_TIME
#undef GFS_SHARED_RELATIVE_FRAME
/* An accepted endpoint and the next first stage have the same cells and state.
 * Only the finite-horizon admissible weight rates differ. */
typedef struct {
    const GfsVarPressureState *state;
    long geometry_version,hits;
    SharedGraph graph;
    Var3Rate *rates;
    double (*dual)[3][3],*volume_work,bound;
} Var3Endpoint;
typedef struct {GfsVarPressureWorkspace w;Var3Endpoint endpoint;GfsFvNativeFace *faces;size_t space_faces,space_near;
    FaceShapeCell *shape; double (*dual)[3][3];int converting;long geometries;double geometry_seconds;int extensive_energy,profile;
    double *cell_bound;   /* step bound of every cell of the last evaluation (levels of the local ticks) */
    double *cell_sig;     /* its signal part, Courant x (cell size)/(signal speed): reach of a cell in a macro step */
    /* weight rates of the last evaluation: kinematic part, slip with the fit metric, slip with the slip metric */
    double *kin_last,*y_last,*ys_last;
    /* patch instance (local ticks): cells [0,ncell) are evaluated, [ncell,n) are sites with the state of the
     * surrounding cells (no faces, weight rates prescribed by tkin/ty/tys); ncell = 0: whole mesh */
    int ncell;double *tkin,*ty,*tys;
} Var3;
#include "gfs_variational3d_nearest.inc"
#include "support3d.h"
static int v3_build_geometry(g3sim *s,Var3*b,GfsVarPressureState*u,int initial){
    GfsVarPressureWorkspace*w=&b->w;int n=w->c.n;
    for(int i=0;i<n;i++){
        s->x[i]=u[i].x[0];s->y[i]=u[i].x[1];s->z[i]=u[i].x[2];
        s->vx[i]=u[i].v[0];s->vy[i]=u[i].v[1];s->vz[i]=u[i].v[2];s->w2[i]=0;
    }
    g3_wrap(s);
    g3_build_cells(s);
    if(!v3_set_weights(s,b,u)){if(getenv("LAG3D_VAR_DEBUG_REJECT"))fprintf(stderr,"[geom reject] set_weights\n");return 0;}
    if(!v3_support(s,b)){if(getenv("LAG3D_VAR_DEBUG_REJECT"))fprintf(stderr,"[geom reject] support\n");return 0;}
    b->geometries++;
    if(g3_tessellate_linked(s)){if(getenv("LAG3D_VAR_DEBUG_REJECT"))fprintf(stderr,"[geom reject] tessellate\n");return 0;}
    w->row[0]=0;
    for(int i=0;i<n;i++)w->row[i+1]=w->row[i]+s->fcnt[i];
    if((size_t)w->row[n]>b->space_faces){b->space_faces=w->row[n]+w->row[n]/8;
        b->faces=realloc(b->faces,b->space_faces*sizeof(*b->faces));if(!b->faces)abort();}
    int bad=0;
#pragma omp parallel for schedule(static) reduction(|:bad)
    for(int i=0;i<n;i++){
        const int site=b->ncell>0&&i>=b->ncell;      /* prescribed site of a patch: volume and centroid as given */
        const g3face*f=site?NULL:g3_faces(s,i);
        GfsFvGeometry*g=w->mesh.geometry+i;g->faces=s->fcnt[i];
        if(site)g->V=u[i].V;else{g->V=u[i].V=s->vol[i];memset(g->centroid,0,sizeof(g->centroid));}
        g->face=b->faces+w->row[i];
        for(int k=0;k<g->faces;k++){
            GfsFvNativeFace*h=g->face+k;h->j=f[k].j;h->mirror=f[k].mf;
            h->area=m3_norm(f[k].S);h->distance=m3_norm(f[k].rel);
            if(h->mirror||h->j==i||!(h->distance>0&&h->area>0)){bad=1;if(getenv("LAG3D_VAR_DEBUG_REJECT"))fprintf(stderr,"[geom reject] face cell=%d j=%d d=%g A=%g\n",i,h->j,h->distance,h->area);continue;}
            double moment=v3_dot(f[k].S,f[k].c)/(4*g->V);
            for(int d=0;d<3;d++){h->r[d]=f[k].rel[d];h->centroid[d]=f[k].c[d];h->normal[d]=h->r[d]/h->distance;
                g->centroid[d]+=moment*h->centroid[d];}
        }
        double rho=u[i].m/g->V;
        double density_power=pow(rho,s->gamma);
        if(b->extensive_energy){
            if(initial)u[i].U=s->ie[i];
            u[i].P=(s->gamma-1)*u[i].U/g->V;
            u[i].K=u[i].P/density_power;
        }else{
            if(initial)u[i].K=(s->gamma-1)*s->ie[i]/g->V/density_power;
            u[i].P=u[i].K*density_power;u[i].U=u[i].P*g->V/(s->gamma-1);
        }
        s->den[i]=rho;s->P[i]=u[i].P;s->ie[i]=u[i].U;s->cs[i]=sqrt(s->gamma*u[i].P/rho);
        if(!(u[i].P>0&&isfinite(s->cs[i]))){bad=1;if(getenv("LAG3D_VAR_DEBUG_REJECT"))fprintf(stderr,"[geom reject] cell=%d V=%g P=%g faces=%d\n",i,g->V,u[i].P,g->faces);}
    }
    return !bad;
}
static int v3_geometry(g3sim *s,Var3 *b,GfsVarPressureState *u,int initial){
    if(!b->profile)return v3_build_geometry(s,b,u,initial);
    double start=m3_wall();
    int ok=v3_build_geometry(s,b,u,initial);
    b->geometry_seconds+=m3_wall()-start;
    return ok;
}
static double v3_dp(const GfsFvGeometry*g,const GfsFvNativeFace*f,const FaceShapeCell*c){
    double dp=0;for(int d=0;d<3;d++)dp+=c->gradp[d]*(f->centroid[d]-g->centroid[d]);return dp;
}
/* GFS_VAR_FACE_PRESSURE_MNM=3 (user's proposal 2026-11-26, 3D form of the M(n,m) face average of
 * the original 2D code): the MEAN face pressure is
 *   p_f = (1/2 - OoA/3)(P_i + P_j) + (2 OoA/3) <P_k>,
 * <P_k> the mean over the cells that share an edge of the face (taken as the common neighbours of i
 * and j; equal weights, the edge lengths are not kept by the 3D mesh). In 2D these are the two cells
 * at the ends of the face, each with OoA/3. The jump J of the two limited reconstructions stays:
 * side_i = p_f + J/2, i.e. the one-sided excess of both owners is shifted by
 * delta = p_f - (mean of the two reconstructed traces). Lever, weight drive and slip heat unchanged. */
static int v3_mnm_mode(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_FACE_PRESSURE_MNM");v=e?atoi(e):0;}return v;}
static double v3_mnm_delta(const GfsVarPressureWorkspace*w,const FaceShapeCell*shape,const GfsVarPressureState*u,
                           int i,const GfsFvGeometry*g,const GfsFvNativeFace*f,double e[3]){
    static double ooa=-1;if(ooa<0){const char*q=getenv("GFS_VAR_MNM_OOA");ooa=q?atof(q):1./3;}
    const int j=f->j;const GfsFvGeometry*gj=w->mesh.geometry+j;double sum=0,cs[3]={0,0,0};int nc=0;
    for(int a=0;a<g->faces;a++){
        const GfsFvNativeFace*fa=g->face+a;const int k=fa->j;if(k==j||k==i)continue;
        for(int q=0;q<gj->faces;q++)if(gj->face[q].j==k){
            sum+=u[k].P;nc++;
            if(e)for(int t=0;t<3;t++)cs[t]+=fa->r[t]+w->mesh.geometry[k].centroid[t];
            break;}
    }
    if(!nc){if(e)e[0]=e[1]=e[2]=0;return 0;}
    double dpi=0,dpj=0;
    for(int t=0;t<3;t++){dpi+=shape[i].gradp[t]*(f->centroid[t]-g->centroid[t]);
        dpj+=shape[j].gradp[t]*(f->centroid[t]-f->r[t]-gj->centroid[t]);}
    const double a3=ooa/3,pm=(.5-a3)*(u[i].P+u[j].P)+2*a3*sum/nc;
    if(e)for(int t=0;t<3;t++)e[t]=(.5-a3)*(g->centroid[t]+f->r[t]+gj->centroid[t])+2*a3*cs[t]/nc-f->centroid[t];
    return pm-.5*((u[i].P+dpi)+(u[j].P+dpj));
}
/* GFS_VAR_AV_FIT=1 (same law as 2D): AV gradient fit weight A*d on the directional derivative. */
/* face weight of the kinematic velocity-gradient fit: GFS_VAR_KIN_FIT_EXP=p -> A/d^p (default 1 = A/d, adopted 2026-11-28; 2 = the earlier A/d^2), as in 2D */
static double v3_kin_fit_weight(double area,double distance){static int p=-1;if(p<0){const char*e=getenv("GFS_VAR_KIN_FIT_EXP");p=e?atoi(e):1;}
 return p==2?area/(distance*distance):p==1?area/distance:area;}
static int v3_av_fit(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_FIT");v=e&&!strcmp(e,"1");}return v;}
static int v3_av_limited(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_LIMITED");v=e&&!strcmp(e,"1");}return v;}
static int v3_av_no_floor(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_NO_FLOOR");v=e&&!strcmp(e,"1");}return v;}
static int v3_shapes(Var3*b,const GfsVarPressureState*u){
    int bad=0;
#pragma omp parallel for schedule(static) reduction(|:bad)
    for(int i=0;i<(b->ncell>0?b->ncell:b->w.c.n);i++){
        const GfsFvGeometry*g=b->w.mesh.geometry+i;FaceShapeCell*c=b->shape+i;
        GfsVelocityFit sites,centers,visc;
        gfs_velocity_fit_init(&sites,3);gfs_velocity_fit_init(&centers,3);gfs_velocity_fit_init(&visc,3);
        double low=u[i].P,high=u[i].P,vlo[3]={0,0,0},vhi[3]={0,0,0};
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;int j=f->j;double dx[3],dv[3],pd[3]={u[j].P-u[i].P,0,0};
            for(int d=0;d<3;d++){dx[d]=f->r[d]+b->w.mesh.geometry[j].centroid[d]-g->centroid[d];dv[d]=u[j].v[d]-u[i].v[d];}
            if(!gfs_velocity_fit_add_weight(&sites,f->r,dv,v3_kin_fit_weight(f->area,f->distance)*f->distance*f->distance)||
               !gfs_velocity_fit_add_weight(&centers,dx,pd,f->area)||
               !(v3_av_fit()?gfs_velocity_fit_add_weight(&visc,f->r,dv,f->area*f->distance)
                            :gfs_velocity_fit_add_face(&visc,f->r,dv,f->area)))bad=1;
            low=fmin(low,u[j].P);high=fmax(high,u[j].P);
            for(int d=0;d<3;d++){vlo[d]=fmin(vlo[d],dv[d]);vhi[d]=fmax(vhi[d],dv[d]);}
        }
        double gp[3][3];
        if(!gfs_velocity_fit_solve(&sites,c->gradv,NULL)||!gfs_velocity_fit_solve(&centers,gp,NULL)||
           !gfs_velocity_fit_solve(&visc,c->visc,NULL)){bad=1;continue;}
        for(int a=0;a<3;a++)for(int d=0;d<3;d++)sites.R[a][d]=(a==d);
        if(!gfs_velocity_fit_solve(&sites,c->inv,NULL)){bad=1;continue;}
        /* inverse normal matrix of the viscosity fit (leave-one-out prediction of the held-out floor) */
        for(int a=0;a<3;a++)for(int d=0;d<3;d++)visc.R[a][d]=(a==d);
        if(!gfs_velocity_fit_solve(&visc,c->vinv,NULL)){bad=1;continue;}
        /* GFS_VAR_AV_LIMITED=1 (same law as 2D): Barth-Jespersen limit of the AV velocity gradient,
         * per component over all faces, as the MUSCL reconstruction of the Riemann reference. */
        if(v3_av_limited())for(int d=0;d<3;d++){
            double al=1;
            for(int k=0;k<g->faces;k++){const double*z=g->face[k].centroid;
                double p=c->visc[d][0]*z[0]+c->visc[d][1]*z[1]+c->visc[d][2]*z[2];
                if(p>0)al=fmin(al,vhi[d]/p);else if(p<0)al=fmin(al,vlo[d]/p);}
            for(int e=0;e<3;e++)c->visc[d][e]*=al;
        }
        memcpy(c->gradp,gp[0],sizeof(c->gradp));double alpha=1;
        for(int k=0;k<g->faces;k++){double dp=v3_dp(g,g->face+k,c);
            if(dp>0)alpha=fmin(alpha,(high-u[i].P)/dp);
            if(dp<0)alpha=fmin(alpha,(low-u[i].P)/dp);}
        for(int d=0;d<3;d++)c->gradp[d]*=alpha;
    }
    return !bad;
}
static double v3_curl(const double a[3][3]){
    double curl[3]={a[2][1]-a[1][2],a[0][2]-a[2][0],a[1][0]-a[0][1]};return m3_norm(curl);
}
/* GFS_VAR_AV_STRAIN_SWITCH=1 (same law in 1D/2D/3D): the compression switch measures every
 * non-compressive mode, sqrt(max(0,2(|G|_F^2-(tr G)^2))): |curl| for rotation, 2|s| for pure
 * strain, 0 for uniaxial or isotropic compression. */
static int v3_av_strain_switch(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_STRAIN_SWITCH");v=e?atoi(e):0;}return v;}
/* Eigenvalues of a symmetric 3x3 matrix (trigonometric closed form). */
static void v3_sym_eig(const double s[3][3],double l[3]){
    double p1=s[0][1]*s[0][1]+s[0][2]*s[0][2]+s[1][2]*s[1][2],q=(s[0][0]+s[1][1]+s[2][2])/3;
    if(p1<=1e-300*(fabs(q)+1e-300)){l[0]=s[0][0];l[1]=s[1][1];l[2]=s[2][2];return;}
    double p2=(s[0][0]-q)*(s[0][0]-q)+(s[1][1]-q)*(s[1][1]-q)+(s[2][2]-q)*(s[2][2]-q)+2*p1,p=sqrt(p2/6);
    double B[3][3];for(int i=0;i<3;i++)for(int j=0;j<3;j++)B[i][j]=(s[i][j]-(i==j)*q)/p;
    double r=.5*(B[0][0]*(B[1][1]*B[2][2]-B[1][2]*B[2][1])-B[0][1]*(B[1][0]*B[2][2]-B[1][2]*B[2][0])+B[0][2]*(B[1][0]*B[2][1]-B[1][1]*B[2][0]));
    double phi=r<=-1?M_PI/3:r>=1?0:acos(r)/3;
    l[0]=q+2*p*cos(phi);l[2]=q+2*p*cos(phi+2*M_PI/3);l[1]=3*q-l[0]-l[2];
}
static double v3_shape_rate(const double a[3][3]){
    if(v3_av_strain_switch()==2){
        double s[3][3],l[3],pos=0,neg=0;for(int i=0;i<3;i++)for(int j=0;j<3;j++)s[i][j]=.5*(a[i][j]+a[j][i]);
        v3_sym_eig(s,l);for(int k=0;k<3;k++){pos+=fmax(l[k],0);neg-=fmin(l[k],0);}
        double m=fmin(pos,neg),w=v3_curl(a);return sqrt(w*w+4*m*m);
    }
    double f2=0,tr=a[0][0]+a[1][1]+a[2][2];for(int d=0;d<3;d++)for(int e=0;e<3;e++)f2+=a[d][e]*a[d][e];
    return sqrt(fmax(0.,2*(f2-tr*tr)));
}
static double v3_mode_rate(const double a[3][3]){return v3_av_strain_switch()?v3_shape_rate(a):v3_curl(a);}
/* LAG3D_VAR_AV_SYMMETRIC=1: the same acoustic pair dissipation on an opening face, as in the
 * acoustic (Riemann) face pressure p* = pbar - Z dun/2, which acts for both signs of the normal
 * jump. Opening speed mu>0; the reconstructed jump limits it exactly as on a closing face;
 * rarefaction impedance Z=rho*c (no shock term). The force resists the opening and its work is
 * returned as non-negative heat. */
/* GFS_VAR_AV_PAIR_SIGNAL / GFS_VAR_AV_IMPEDANCE_SPLIT: same law as 2D/1D (vp_pair_q): acoustic part of
 * each side's impedance with c*=max(ci,cj); side i receives Zj/(Zi+Zj) of the pair heat. */
static int v3_av_pair_signal(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_PAIR_SIGNAL");v=e&&!strcmp(e,"1");}return v;}
static int v3_av_impedance_split(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_IMPEDANCE_SPLIT");v=e&&!strcmp(e,"1");}return v;}
static _Thread_local double v3_share=.5;
static int v3_av_symmetric(void){static int v=-1;if(v<0){const char*e=getenv("LAG3D_VAR_AV_SYMMETRIC");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_AV_HUGONIOT=1 (same law as 2D vp_pair_q): two-shock pressure minus the acoustic one, no opening term. */
static int v3_av_hugoniot(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_HUGONIOT");v=e&&!strcmp(e,"1");}return v;}
static int v3_av_compressive(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_COMPRESSIVE");v=e?atoi(e):0;}return v;}
static double v3_viscosity_open(const g3sim*s,const Var3*b,const GfsVarPressureState*u,int i,const GfsFvNativeFace*f,double opening){
    if(opening<=0||v3_av_compressive()==1||v3_av_hugoniot())return 0;
    int j=f->j;const double(*a)[3]=b->shape[i].visc,(*l)[3]=b->shape[j].visc;
    double reconstructed=opening;
    for(int t=0;t<3;t++)for(int d=0;d<3;d++)
        reconstructed-=f->normal[t]*(a[t][d]*f->centroid[d]-l[t][d]*(f->centroid[d]-f->r[d]));
    double delta=fmin(opening,fmax(0.,reconstructed));
    double cp=v3_av_pair_signal()?fmax(s->cs[i],s->cs[j]):0;
    double zi=u[i].m/u[i].V*(cp>0?cp:s->cs[i]),zj=u[j].m/u[j].V*(cp>0?cp:s->cs[j]);
    v3_share=v3_av_impedance_split()?zj/(zi+zj):.5;
    return delta*zi*zj/(zi+zj);
}
/* GFS_VAR_AV_NATIVE_FLOOR=0 (the 2D production law heldout_delta, same in 1D/2D/3D): the compression
 * floor acts on the HELD-OUT deficit instead of the whole closing speed: closing speed of the pair minus the
 * closing speed predicted for it by the linear velocity fit of either cell with this neighbour left out
 * (leave-one-out residual of the viscosity fit, e/(1-h), h = w n^T M^-1 n its leverage). A linear velocity
 * field (uniform or convergent compression) has no deficit and gets no floor; across a shock the one-sided
 * fits do not see the jump and the deficit is the closing speed. Needs GFS_VAR_AV_FIT=1 (weights A*d). */
/* GFS_VAR_AV_ONESIDED=1 (with GFS_VAR_AV_NATIVE_FLOOR=0): the held-out prediction uses a ONE-SIDED fit, the
 * neighbours of the cell in the half space away from the tested neighbour (r_q.n <= 0), with the same A*d
 * weights. This is the 1D law in any dimension (in 1D the leave-one-out fit is already the extrapolation from
 * the neighbour on the other side). Leaving one of ~15 neighbours out, as the leave-one-out form does in 3D,
 * barely changes the fit, so a shock is under-detected there (3D Sedov: 24 cells above the shock limit against
 * 3 with the full closing speed). Still exact for a linear velocity field. v3_os_pred[face] = n.(G^- r), the
 * predicted normal velocity difference toward the neighbour; NAN when the half space has no full-rank fit. */
static int v3_av_onesided(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_ONESIDED");v=e&&!strcmp(e,"1");}return v;}
/* GFS_VAR_AV_ROBUST_FRACTION=1: the rotation in the compression/rotation factor of the floor is the curl of the
 * same one-sided fits (the flow behind each cell, away from the pair), not of the centred fits. A centred
 * least-squares fit across a shock on an irregular stencil gives G ~ du (x) g with g not parallel to du, i.e.
 * a spurious curl of the order of the compression itself, which halves the floor exactly at the shock. */
static int v3_av_robust_fraction(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_ROBUST_FRACTION");v=e&&!strcmp(e,"1");}return v;}
static double *v3_os_pred=NULL,*v3_os_curl=NULL;static int *v3_os_rev=NULL;static size_t v3_os_cap=0;
static int v3_onesided_prepare(Var3*b,const GfsVarPressureState*u){
    const int n=b->w.c.n;const size_t nf=(size_t)b->w.row[n];
    if(nf>v3_os_cap){free(v3_os_pred);free(v3_os_rev);free(v3_os_curl);v3_os_cap=nf+nf/8+16;v3_os_pred=malloc(v3_os_cap*sizeof(double));v3_os_curl=malloc(v3_os_cap*sizeof(double));v3_os_rev=malloc(v3_os_cap*sizeof(int));if(!v3_os_pred||!v3_os_rev||!v3_os_curl){v3_os_cap=0;return 0;}}
#pragma omp parallel for schedule(dynamic,256)
    for(int i=0;i<n;i++){
        const GfsFvGeometry*g=b->w.mesh.geometry+i;const int off=b->w.row[i];
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;const int j=f->j;
            GfsVelocityFit fit;gfs_velocity_fit_init(&fit,3);int ok=1;
            for(int q=0;q<g->faces&&ok;q++){
                const GfsFvNativeFace*h=g->face+q;
                if(q==k||h->r[0]*f->normal[0]+h->r[1]*f->normal[1]+h->r[2]*f->normal[2]>0)continue;
                const double dv[3]={u[h->j].v[0]-u[i].v[0],u[h->j].v[1]-u[i].v[1],u[h->j].v[2]-u[i].v[2]};
                if(!gfs_velocity_fit_add_weight(&fit,h->r,dv,h->area*h->distance))ok=0;
            }
            double G[3][3],pred=NAN,curl=NAN;
            if(ok&&gfs_velocity_fit_solve(&fit,G,NULL)){
                pred=0;for(int t=0;t<3;t++)pred+=f->normal[t]*(G[t][0]*f->r[0]+G[t][1]*f->r[1]+G[t][2]*f->r[2]);
                const double cx=G[2][1]-G[1][2],cy=G[0][2]-G[2][0],cz=G[1][0]-G[0][1];curl=sqrt(cx*cx+cy*cy+cz*cz);
            }
            v3_os_pred[off+k]=pred;v3_os_curl[off+k]=curl;
            int rev=-1;
            if(j>=0&&j<n){const GfsFvGeometry*gj=b->w.mesh.geometry+j;
                for(int q=0;q<gj->faces;q++){const GfsFvNativeFace*h=gj->face+q;
                    if(h->j==i&&fabs(h->r[0]+f->r[0])+fabs(h->r[1]+f->r[1])+fabs(h->r[2]+f->r[2])<=1e-9*f->distance){rev=b->w.row[j]+q;break;}}}
            v3_os_rev[off+k]=rev;
        }
    }
    return 1;
}
static double v3_onesided_deficit(const Var3*b,const GfsFvNativeFace*f,double closing,int *valid){
    const size_t idx=(size_t)(f-b->faces);double extra=0;*valid=0;
    const double pi=v3_os_pred[idx];
    if(isfinite(pi)){extra=fmax(extra,closing+pi);++*valid;}
    const int rev=v3_os_rev[idx];
    if(rev>=0){const double pj=v3_os_pred[rev];if(isfinite(pj)){extra=fmax(extra,closing+pj);++*valid;}}
    return extra;
}
static int v3_av_heldout(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_NATIVE_FLOOR");v=e&&!strcmp(e,"0")&&v3_av_fit();}return v;}
static double v3_heldout_deficit(const Var3*b,const GfsVarPressureState*u,int i,const GfsFvNativeFace*f,int *valid){
    const int j=f->j;const double w=f->area*f->distance;double extra=0;*valid=0;
    for(int side=0;side<2;side++){
        const FaceShapeCell*c=b->shape+(side?j:i);double q[3],h=0,en=0;
        for(int t=0;t<3;t++){q[t]=c->vinv[t][0]*f->normal[0]+c->vinv[t][1]*f->normal[1]+c->vinv[t][2]*f->normal[2];h+=f->normal[t]*q[t];}
        h*=w;const double margin=1-h;
        if(!(h>=0&&margin>64*DBL_EPSILON*(1+h)))continue;
        for(int t=0;t<3;t++){
            double e=u[j].v[t]-u[i].v[t];
            for(int d=0;d<3;d++)e-=c->visc[t][d]*f->r[d];
            en+=f->normal[t]*e;
        }
        extra=fmax(extra,-en/margin);++*valid;
    }
    return extra;
}
/* GFS_VAR_AV_MC=1 (with GFS_VAR_AV_NATIVE_FLOOR=0; same switch in 2D, no change in 1D): monotonized-central
 * limit of the held-out prediction. For each cell of the pair the predicted closing speed is
 *   P = minmod(P_central, 2 P_onesided),
 * P_central from the leave-one-out fit (second-order in smooth flow), P_onesided from the fit over the half
 * space behind the cell (zero when the far side is undisturbed). In smooth flow the two agree within a factor
 * two and the accurate central value is kept; across a shock the one-sided value vanishes and the deficit is
 * the whole closing speed. In 1D the two fits are the same one and P is unchanged. */
static int v3_av_mc(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_MC");v=e&&!strcmp(e,"1");}return v;}
static double v3_mc_deficit(const Var3*b,const GfsVarPressureState*u,int i,const GfsFvNativeFace*f,double closing,int *valid){
    const int j=f->j;const double w=f->area*f->distance;const size_t idx=(size_t)(f-b->faces);double extra=0;*valid=0;
    for(int side=0;side<2;side++){
        const FaceShapeCell*c=b->shape+(side?j:i);double q[3],h=0,en=0;
        for(int t=0;t<3;t++){q[t]=c->vinv[t][0]*f->normal[0]+c->vinv[t][1]*f->normal[1]+c->vinv[t][2]*f->normal[2];h+=f->normal[t]*q[t];}
        h*=w;const double margin=1-h;
        if(!(h>=0&&margin>64*DBL_EPSILON*(1+h)))continue;
        for(int t=0;t<3;t++){
            double e=u[j].v[t]-u[i].v[t];
            for(int d=0;d<3;d++)e-=c->visc[t][d]*f->r[d];
            en+=f->normal[t]*e;
        }
        double P=closing+en/margin;                                   /* central (leave-one-out) predicted closing speed */
        const int k=side?v3_os_rev[idx]:(int)idx;
        if(k>=0&&isfinite(v3_os_pred[k])){
            const double Po=-v3_os_pred[k];                           /* one-sided predicted closing speed */
            P=(P>0&&Po>0)?fmin(P,2*Po):(P<0&&Po<0)?fmax(P,2*Po):0;
        }
        extra=fmax(extra,closing-P);++*valid;
    }
    return extra;
}
/* GFS_VAR_AV_SQUEEZE=1 (same law as 2D/1D original_wall.inc, 2026-11-29): the closing speed of the pair viscosity
 * is multiplied by F = max(1, l/d), l = mean chord of the two cells along the face normal (the chord of
 * GFS_VAR_VOLUME_MATCH=2), d = generator distance. v3_squeeze_last = F of the last call of this thread. */
static int v3_av_squeeze(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_SQUEEZE");v=e?atoi(e):0;}return v;}
static _Thread_local double v3_squeeze_last=1;
/* GFS_VAR_AV_SQUEEZE=2 (same law as 2D/1D): only the excess q(F delta) - q(delta) is the repulsion; it is applied
 * locally implicitly in gfs_variational3d_evolve.inc. v3_squeeze_excess / v3_squeeze_xshare: excess pressure and
 * its heat share (last call of this thread). */
static _Thread_local double v3_squeeze_excess=0,v3_squeeze_xshare=.5;
static double v3_squeeze_q(double delta,double gamma,double ri,double rj,double ci,double cj,double *share){
    const double zi=ri*ci,zj=rj*cj,bi=.25*(gamma+1)*delta*zj/(zi+zj),bj=.25*(gamma+1)*delta*zi/(zi+zj);
    const double cp=v3_av_pair_signal()?fmax(ci,cj):0;
    const double Zi=ri*(hypot(cp>0?cp:ci,bi)+bi),Zj=rj*(hypot(cp>0?cp:cj,bj)+bj);
    *share=v3_av_impedance_split()?Zj/(Zi+Zj):.5;
    return delta*(Zi/(Zi+Zj))*Zj;
}
static double v3_squeeze_factor(const Var3*b,const GfsVarPressureState*u,int i,const GfsFvNativeFace*f){
    const GfsFvGeometry*g=b->w.mesh.geometry+i;const int j=f->j;double si=0,sj=0;
    for(int q=0;q<g->faces;q++){const double*n=g->face[q].normal;si+=g->face[q].area*fabs(n[0]*f->normal[0]+n[1]*f->normal[1]+n[2]*f->normal[2]);}
    if(!(si>0))return 1;
    double l=2*u[i].V/si;
    if(j>=0&&j<b->w.c.n&&!f->mirror){
        const GfsFvGeometry*gj=b->w.mesh.geometry+j;
        for(int q=0;q<gj->faces;q++){const double*n=gj->face[q].normal;sj+=gj->face[q].area*fabs(n[0]*f->normal[0]+n[1]*f->normal[1]+n[2]*f->normal[2]);}
        if(sj>0)l=u[i].V/si+u[j].V/sj;
    }
    return fmax(1.,l/f->distance);
}
static double v3_viscosity(const g3sim*s,const Var3*b,const GfsVarPressureState*u,int i,const GfsFvNativeFace*f,double closing){
    v3_squeeze_last=1;v3_squeeze_excess=0;
    if(closing<=0)return 0;
    int j=f->j;const double(*a)[3]=b->shape[i].visc,(*l)[3]=b->shape[j].visc;
    double reconstructed=closing;
    for(int t=0;t<3;t++)for(int d=0;d<3;d++)
        reconstructed+=f->normal[t]*(a[t][d]*f->centroid[d]-l[t][d]*(f->centroid[d]-f->r[d]));
    double fraction=gfs_variational_compression_fraction(a[0][0]+a[1][1]+a[2][2],v3_mode_rate(a),
                         l[0][0]+l[1][1]+l[2][2],v3_mode_rate(l));
    /* GFS_VAR_AV_COMPRESSIVE=1 (same law as 2D): delta=fraction*closing, no reconstruction bypass of the
     * compression switch, no opening-face term; =2 keeps the opening-face term. */
    double floor_base=closing;
    if(v3_av_heldout()){int valid;const double extra=v3_av_mc()?v3_mc_deficit(b,u,i,f,closing,&valid):v3_av_onesided()?v3_onesided_deficit(b,f,closing,&valid):v3_heldout_deficit(b,u,i,f,&valid);if(valid)floor_base=fmin(closing,extra);}
    /* GFS_VAR_AV_NO_FRACTION=1 (with the held-out floor; same switch in 1D/2D): no compression/rotation factor on
     * the floor. The one-sided deficit is already zero for any linear field, shear and rotation included, so
     * the factor only weakens the viscosity at a curved or noisy shock front (3D Sedov). */
    {static int nofrac=-1;if(nofrac<0){const char*e=getenv("GFS_VAR_AV_NO_FRACTION");nofrac=e&&!strcmp(e,"1");}
     if(nofrac&&v3_av_heldout())fraction=1;}
    if(v3_av_robust_fraction()&&v3_av_heldout()){
        const size_t idx=(size_t)(f-b->faces);const int rev=v3_os_rev[idx];
        const double ci=v3_os_curl[idx],cj=rev>=0?v3_os_curl[rev]:NAN;
        if(isfinite(ci)&&isfinite(cj)){
            const double comp=fmax(0.,-(a[0][0]+a[1][1]+a[2][2]))+fmax(0.,-(l[0][0]+l[1][1]+l[2][2])),rot=ci+cj;
            fraction=comp+rot>0?comp/(comp+rot):0;
        }
    }
    /* GFS_VAR_AV_MACH_FACTOR=1 (EXPERIMENT, same switch in 2D): the rotation factor is meant for subsonic shear
     * noise; it is not applied below the pair Mach ratio d/(d + c_min) of the held-out deficit d. */
    {static int mach=-1;if(mach<0){const char*e=getenv("GFS_VAR_AV_MACH_FACTOR");mach=e&&!strcmp(e,"1");}
     if(mach&&v3_av_heldout()&&floor_base>0){const double cm=fmin(s->cs[i],s->cs[j]);fraction=fmax(fraction,floor_base/(floor_base+cm));}}
    double delta=v3_av_compressive()?fmin(1.,fmax(0.,fraction))*closing
                :v3_av_no_floor()?fmin(closing,fmax(0.,reconstructed))
                                 :fmin(closing,fmax(fmax(0.,reconstructed),fmin(1.,fmax(0.,fraction))*floor_base));
    /* Control experiment (LAG3D_VAR_AV_FULL=1): the pair viscosity acts on the whole closing
     * speed of the two generators, without the reconstruction and compression-fraction limits. */
    {static int full=-1;if(full<0){const char*e=getenv("LAG3D_VAR_AV_FULL");full=e&&!strcmp(e,"1");}
     if(full)delta=closing;}
    if(v3_av_squeeze()==2){
        v3_squeeze_last=v3_squeeze_factor(b,u,i,f);
        if(v3_squeeze_last>1&&delta>0){
            const double ri=u[i].m/u[i].V,rj=u[j].m/u[j].V;double sh;
            v3_squeeze_excess=fmax(0.,v3_squeeze_q(delta*v3_squeeze_last,s->gamma,ri,rj,s->cs[i],s->cs[j],&v3_squeeze_xshare)
                                      -v3_squeeze_q(delta,s->gamma,ri,rj,s->cs[i],s->cs[j],&sh));
        }
    }else if(v3_av_squeeze()){v3_squeeze_last=v3_squeeze_factor(b,u,i,f);delta*=v3_squeeze_last;}
    v3_last_delta=delta;
    double ci=s->cs[i],cj=s->cs[j],ri=u[i].m/u[i].V,rj=u[j].m/u[j].V,zi=ri*ci,zj=rj*cj;
    double bi=.25*(s->gamma+1)*delta*zj/(zi+zj),bj=.25*(s->gamma+1)*delta*zi/(zi+zj);
    double cp=v3_av_pair_signal()?fmax(ci,cj):0;
    double Zi=ri*(hypot(cp>0?cp:ci,bi)+bi),Zj=rj*(hypot(cp>0?cp:cj,bj)+bj);
    v3_share=v3_av_impedance_split()?Zj/(Zi+Zj):.5;
    if(v3_av_hugoniot()){const double ai=ri*(cp>0?cp:ci),aj=rj*(cp>0?cp:cj);return delta*fmax(0.,(Zi/(Zi+Zj))*Zj-(ai/(ai+aj))*aj);}
    return delta*(Zi/(Zi+Zj))*Zj;
}
