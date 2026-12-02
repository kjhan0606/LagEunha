/* A product of distances is bounded below by the scalar product of the
 * two radius vectors in frames aligned with both initial rays. In those
 * fixed frames the bound and its exact virtual-work adjoint are quadratic
 * and linear in time. Both bounds and first derivatives agree initially. */
/* GFS_VAR_OWNERSHIP_SCALE=kappa (default 1; same law in 1D/2D/3D): the pair bound s(Wi-Wj) <= kappa*G.
 * kappa=1 keeps every generator inside its own cell (G=d^2 for a face pair, d_ij*d_nearest for a
 * support cut). kappa>1 lets a generator lie outside its cell by up to (kappa-1)d/2 behind the face:
 * the Laguerre cells stay convex and non-empty, and two generators can pass at a distance below the
 * exclusion that kappa=1 enforces in shear. One factor on the bound, its time derivatives and its
 * virtual-work force. */
static double vp_ownership_scale(void){static double k=-1;if(k<0){const char*e=getenv("GFS_VAR_OWNERSHIP_SCALE");k=e?atof(e):1;if(!(k>=1))k=1;}return k;}
/* GFS_VAR_OWNERSHIP_WALL=1 (same rule as 1D): a support cut whose third site is the mirror image of
 * the donor across a reflecting wall (k<0) keeps the unscaled bound. With no bound elsewhere this is
 * what stops a generator at the wall: its cell must shrink with the distance to its own image. */
static int vp_ownership_wall(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_OWNERSHIP_WALL");v=e&&!strcmp(e,"1");}return v;}
static double vp_cut_scale(int k){return vp_ownership_wall()&&k<0?1:vp_ownership_scale();}
typedef struct {double n[2],e[2],d,a,b;} MovingRay;
static MovingRay moving_ray(int i,int j,const GfsVarPressureState *u,const OwnershipSet *set){
    SharedEdge face={.i=i,.j=j};
    double r[3]={0},v[3]={0};
    if(j>=0)contact_motion(face,u,set->base,set->h,&set->w->c,0,r,v);
    else{
        const GfsVarPressureState *origin=set->base?set->base:u;
        const double wall=j==-1?0:set->w->c.L[1];
        r[1]=2*(wall-origin[i].x[1]);
        v[1]=-2*u[i].v[1];
        if(set->h>0){
            double end=origin[i].x[1]+set->h*u[i].v[1];
            v[1]=-2*(end-origin[i].x[1])/set->h;
        }
    }
    MovingRay p={0};p.d=hypot(r[0],r[1]);
    p.n[0]=r[0]/p.d;p.n[1]=r[1]/p.d;
    p.e[0]=-p.n[1];p.e[1]=p.n[0];
    p.a=p.n[0]*v[0]+p.n[1]*v[1];
    p.b=p.e[0]*v[0]+p.e[1]*v[1];
    if(p.b<0){p.b=-p.b;p.e[0]=-p.e[0];p.e[1]=-p.e[1];}
    return p;
}
static SharedEdge cut_edge(const OwnershipSet *set,const SharedGraph *g,int id){
    if(id<g->nf)return g->edge[id];
    const int *ids=set->w->support_cuts[id-g->nf];
    return (SharedEdge){.i=ids[0],.j=ids[1]};
}
static void cut_kinematics(const OwnershipSet *set,const SharedGraph *g,int id,
    const GfsVarPressureState *u,double t,double *value,double *dot,double *quad){
    SharedEdge f=cut_edge(set,g,id);
    const double kap=vp_ownership_scale();
    if(id<g->nf){
        double r[3],v[3];contact_motion(f,u,set->base,set->h,&set->w->c,t,r,v);
        *value=kap*contact_dot(r,r);*dot=2*kap*contact_dot(r,v);*quad=kap*contact_dot(v,v);
        return;
    }
    int k=set->w->support_cuts[id-g->nf][2];const double kc=vp_cut_scale(k);
    MovingRay p=moving_ray(f.i,f.j,u,set),q=moving_ray(f.i,k,u,set);
    *quad=kc*(p.a*q.a+p.b*q.b);
    double slope=kc*(p.a*q.d+q.a*p.d);
    *value=kc*p.d*q.d+t*(slope+t*(*quad));*dot=slope+2*t*(*quad);
}
/* The generators move linearly on a frozen stage. Cache only coefficients
 * independent of the currently active constraints, separately for each stage. */
static int cache_contact_rays(OwnershipSet *set,const SharedGraph *g,const GfsVarPressureState *u){
    int total=g->nf+set->w->cut_count;
    set->rays=calloc((size_t)total,sizeof(*set->rays));
    if(!set->rays)return 0;
    for(int e=0;e<total;e++){
        ContactRayCache *ray=set->rays+e;
        if(e<g->nf){
            contact_motion(g->edge[e],u,set->base,set->h,&set->w->c,0.,ray->r,ray->v);
        }else{
            cut_kinematics(set,g,e,u,0.,ray->r,ray->r+1,ray->r+2);
        }
    }
    return 1;
}
static void stage_cut_kinematics(const OwnershipSet *set,const SharedGraph *g,int id,
    const GfsVarPressureState *u,double t,double *value,double *dot,double *quad){
    if(!set->rays){cut_kinematics(set,g,id,u,t,value,dot,quad);return;}
    const ContactRayCache *ray=set->rays+id;
    if(id<g->nf){
        double r[3]={ray->r[0]+t*ray->v[0],ray->r[1]+t*ray->v[1],0};
        const double kap=vp_ownership_scale();
        *value=kap*contact_dot(r,r);*dot=2*kap*contact_dot(r,ray->v);*quad=kap*contact_dot(ray->v,ray->v);
    }else{
        *quad=ray->r[2];*dot=ray->r[1]+2*t*(*quad);
        *value=ray->r[0]+t*(ray->r[1]+t*(*quad));
    }
}
static void cut_force(const OwnershipSet *set,const SharedGraph *g,int id,
    const GfsVarPressureState *u,double time,double fraction,double mid,double cov,FaceShapeCell *c){
    SharedEdge f=cut_edge(set,g,id);
    fraction*=id<g->nf?vp_ownership_scale():vp_cut_scale(set->w->support_cuts[id-g->nf][2]);
    if(id<g->nf){
        double r[3],v[3];contact_motion(f,u,set->base,set->h,&set->w->c,time,r,v);
        for(int d=0;d<2;d++){
            double force=2*fraction*(mid*r[d]+cov*v[d]);
            c[f.i].contact_force[d]-=force;c[f.j].contact_force[d]+=force;
        }
        return;
    }
    int k=set->w->support_cuts[id-g->nf][2];
    MovingRay p=moving_ray(f.i,f.j,u,set),q=moving_ray(f.i,k,u,set);
    for(int d=0;d<2;d++){
        double aj=p.n[d]*q.a+p.e[d]*q.b,ak=q.n[d]*p.a+q.e[d]*p.b;
        double fj=fraction*(mid*(p.n[d]*q.d+time*aj)+cov*aj);
        double fk=fraction*(mid*(q.n[d]*p.d+time*ak)+cov*ak);
        c[f.i].contact_force[d]-=fj;c[f.j].contact_force[d]+=fj;
        if(k>=0){c[f.i].contact_force[d]-=fk;c[k].contact_force[d]+=fk;}
        else if(d==1)c[f.i].contact_force[d]-=2*fk;
    }
}
