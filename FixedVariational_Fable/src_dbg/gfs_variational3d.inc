/* Periodic 3D specialization of the shared-face variational operator.
 * The strict native mesh owns the actual polyhedra. The moving weight bound,
 * impedance graph and active-set solve use the same convention as 1D/2D. */
#include "../gfs_fv_native.h"
#include "../gfs_variational_energy_stage.h"
typedef struct {double x[3],v[3],m,V,P,U,K;union {double W;double fraction;};} GfsVarPressureState;
typedef struct {double inv[3][3],gradv[3][3],gradp[3],visc[3][3];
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
    FaceShapeCell *shape; double (*dual)[3][3];int converting;long geometries;double geometry_seconds;int extensive_energy,profile;} Var3;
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
    if(!v3_set_weights(s,b,u) || !v3_support(s,b))return 0;
    b->geometries++;
    if(g3_tessellate_linked(s))return 0;
    w->row[0]=0;
    for(int i=0;i<n;i++)w->row[i+1]=w->row[i]+s->fcnt[i];
    if((size_t)w->row[n]>b->space_faces){b->space_faces=w->row[n]+w->row[n]/8;
        b->faces=realloc(b->faces,b->space_faces*sizeof(*b->faces));if(!b->faces)abort();}
    int bad=0;
#pragma omp parallel for schedule(static) reduction(|:bad)
    for(int i=0;i<n;i++){
        const g3face*f=g3_faces(s,i);
        GfsFvGeometry*g=w->mesh.geometry+i;g->V=u[i].V=s->vol[i];g->faces=s->fcnt[i];
        g->face=b->faces+w->row[i];memset(g->centroid,0,sizeof(g->centroid));
        for(int k=0;k<g->faces;k++){
            GfsFvNativeFace*h=g->face+k;h->j=f[k].j;h->mirror=f[k].mf;
            h->area=m3_norm(f[k].S);h->distance=m3_norm(f[k].rel);
            if(h->mirror||h->j==i||!(h->distance>0&&h->area>0)){bad=1;continue;}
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
        if(!(u[i].P>0&&isfinite(s->cs[i]))){bad=1;
#pragma omp critical
            fprintf(stderr,"[DBG_GEOM] cell=%d P=%.6g U=%.6g V=%.6g\n",i,u[i].P,u[i].U,g->V);}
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
static int v3_shapes(Var3*b,const GfsVarPressureState*u){
    int bad=0;
#pragma omp parallel for schedule(static) reduction(|:bad)
    for(int i=0;i<b->w.c.n;i++){
        const GfsFvGeometry*g=b->w.mesh.geometry+i;FaceShapeCell*c=b->shape+i;
        GfsVelocityFit sites,centers,visc;
        gfs_velocity_fit_init(&sites,3);gfs_velocity_fit_init(&centers,3);gfs_velocity_fit_init(&visc,3);
        double low=u[i].P,high=u[i].P;
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;int j=f->j;double dx[3],dv[3],pd[3]={u[j].P-u[i].P,0,0};
            for(int d=0;d<3;d++){dx[d]=f->r[d]+b->w.mesh.geometry[j].centroid[d]-g->centroid[d];dv[d]=u[j].v[d]-u[i].v[d];}
            if(!gfs_velocity_fit_add_weight(&sites,f->r,dv,f->area)||
               !gfs_velocity_fit_add_weight(&centers,dx,pd,f->area)||
               !gfs_velocity_fit_add_face(&visc,f->r,dv,f->area))bad=1;
            low=fmin(low,u[j].P);high=fmax(high,u[j].P);
        }
        double gp[3][3];
        if(!gfs_velocity_fit_solve(&sites,c->gradv,NULL)||!gfs_velocity_fit_solve(&centers,gp,NULL)||
           !gfs_velocity_fit_solve(&visc,c->visc,NULL)){bad=1;continue;}
        for(int a=0;a<3;a++)for(int d=0;d<3;d++)sites.R[a][d]=(a==d);
        if(!gfs_velocity_fit_solve(&sites,c->inv,NULL)){bad=1;continue;}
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
static double v3_viscosity(const g3sim*s,const Var3*b,const GfsVarPressureState*u,int i,const GfsFvNativeFace*f,double closing){
    if(closing<=0)return 0;
    int j=f->j;const double(*a)[3]=b->shape[i].visc,(*l)[3]=b->shape[j].visc;
    double reconstructed=closing;
    for(int t=0;t<3;t++)for(int d=0;d<3;d++)
        reconstructed+=f->normal[t]*(a[t][d]*f->centroid[d]-l[t][d]*(f->centroid[d]-f->r[d]));
    double fraction=gfs_variational_compression_fraction(a[0][0]+a[1][1]+a[2][2],v3_curl(a),
                         l[0][0]+l[1][1]+l[2][2],v3_curl(l));
    double delta=fmin(closing,fmax(fmax(0.,reconstructed),fraction*closing));
    double ci=s->cs[i],cj=s->cs[j],ri=u[i].m/u[i].V,rj=u[j].m/u[j].V,zi=ri*ci,zj=rj*cj;
    double bi=.25*(s->gamma+1)*delta*zj/(zi+zj),bj=.25*(s->gamma+1)*delta*zi/(zi+zj);
    double Zi=ri*(hypot(ci,bi)+bi),Zj=rj*(hypot(cj,bj)+bj);
    return delta*(Zi/(Zi+Zj))*Zj;
}
