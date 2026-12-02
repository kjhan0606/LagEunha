#include "response_factor.h"
#include "cache.h"
/* Pair constraint sign*(Wi-Wj) <= |xj-xi|². Integrate contact on a frozen
 * pressure graph with linearly moving generators. No collision coefficient. */
typedef struct {
    int edge,sign,active;
    double *response,lambda,slope;
} OwnershipContact;

typedef struct {
    double r[3],v[3];
} ContactRayCache;


typedef struct {
    OwnershipContact *entries;
    int count,capacity,pivots; double *gram; int gram_capacity,gram_count; ContactRayCache *rays;
    GfsVarPressureWorkspace *w; ContactCache *cache; unsigned char *active_edge; const GfsVarPressureState *base; double h;
} OwnershipSet;

static double contact_dot(const double x[3],const double y[3]){
    return v3_dot(x,y);
}
static void contact_motion(SharedEdge face,const GfsVarPressureState *u,const GfsVarPressureState *base,double h,const GfsVarPressureConfig *cfg,double t,double r[3],double v[3]){
    for(int k=0;k<3;k++){
        const GfsVarPressureState *origin=base?base:u;
        const int i=face.i,j=face.j;
        double q0=origin[j].x[k]-origin[i].x[k];
        const double length=cfg->L[k];
        const int periodic=cfg->bc[k]==0;
        if(periodic)q0-=length*nearbyint(q0/length);
        v[k]=u[j].v[k]-u[i].v[k];
        if(h>0){
            double qi=origin[i].x[k]+h*u[i].v[k];
            double qj=origin[j].x[k]+h*u[j].v[k];
            if(periodic){qi-=length*floor(qi/length);qj-=length*floor(qj/length);}
            double change=qj-qi-q0;
            v[k]=(periodic ? change-length*nearbyint(change/length) : change)/h;
        }
        r[k]=q0+t*v[k];
    }
}
/* The first root with a negative derivative. Tangencies with no crossing
 * do not activate an inequality. tol is solely floating-point roundoff. */
static double contact_root(double a,double b,double c,double tol,double btol){
    if(a< -tol)return -HUGE_VAL;
    if(a<=tol){
        if(b< -btol || (fabs(b)<=btol && c<0))return 0.;
        if(c<0 && b>btol)return -b/c;
        return HUGE_VAL;
    }
    double discriminant=b*b-4*c*a;
    if(!(discriminant>0.))return HUGE_VAL;
    double s=sqrt(discriminant);
    if(b<0.)return 2*a/(-b+s);
    return c<0.?(-b-s)/(2*c):HUGE_VAL;
}

#include "three_site.h"

static int duplicate_face_constraint(const OwnershipSet *set,const SharedGraph *g,int e){
    if(e<g->nf)return 0;
    const int *cut=set->w->support_cuts[e-g->nf];
    if(cut[1]!=cut[2])return 0;
    int i=cut[0],j=cut[1];
    if(i>j){int tmp=i;i=j;j=tmp;}
    int lo=g->row[i]+1,hi=g->row[i+1];
    while(lo<hi){
        int mid=lo+(hi-lo)/2;
        if(g->col[mid]<j)lo=mid+1;else hi=mid;
    }
    return lo<g->row[i+1] && g->col[lo]==j;
}

static double first_in_range(const SharedGraph*g,const GfsVarPressureState*u,const OwnershipSet*set,
    const double *W,const double*z,const double*zdot,double t,int*which,int*side,int begin,int end){
    double earliest=HUGE_VAL;*which=-1;
    for(int k=begin;k<end;k++){
        if((set->active_edge && set->active_edge[k]) || duplicate_face_constraint(set,g,k))continue;
        SharedEdge f=cut_edge(set,g,k);int i=f.i,j=f.j;
        double G,dG,vv;stage_cut_kinematics(set,g,k,u,t,&G,&dG,&vv);
        double wi=W?W[i]:u[i].fraction,wj=W?W[j]:u[j].fraction;
        if(set->base && !W){wi=set->base[i].W;wj=set->base[j].W;}
        double dw=wi-wj,dz=z[i]-z[j],ddz=zdot?zdot[i]-zdot[j]:0.;
        double tol=128*DBL_EPSILON*(G+fabs(wi)+fabs(wj));
        double btol=128*DBL_EPSILON*(fabs(dG)+fabs(z[i])+fabs(z[j]));
        for(int s=k<g->nf?-1:1;s<=1;s+=2){
            double root=contact_root(G-s*dw,dG-s*dz,vv-.5*s*ddz,tol,btol);
            if(root<0)fprintf(stderr,"[contact infeasible] e=%d side=%d i=%d j=%d support=%d t=%.17g G=%.17g sW=%.17g tolerance=%.17g\n",k,s,i,j,k<g->nf?j:set->w->support_cuts[k-g->nf][2],t,G,s*dw,tol);
            if(root<earliest){earliest=root;*which=k;*side=s;}
        }
    }
    return earliest;
}

static double next_contact(const SharedGraph*g,const GfsVarPressureState*u,const OwnershipSet*set,
    const double *W,const double*z,const double*zdot,double t,int*which,int*side){
    const int end=g->nf+set->w->cut_count;
    const int workers=omp_get_max_threads();
    if(workers<=1 || end<4096 || omp_in_parallel())
        return first_in_range(g,u,set,W,z,zdot,t,which,side,0,end);
    /* Retain the exact earliest-root tie order of the scalar implementation. */
    const int chunks=workers<end?workers:end;
    double roots[chunks];int edges[chunks],sides[chunks];
#pragma omp parallel for schedule(static)
    for(int c=0;c<chunks;c++){
        int begin=(int)((long long)c*end/chunks);
        int stop=(int)((long long)(c+1)*end/chunks);
        sides[c]=0;
        roots[c]=first_in_range(g,u,set,W,z,zdot,t,&edges[c],&sides[c],begin,stop);
    }
    double first=HUGE_VAL;*which=-1;
    for(int c=0;c<chunks;c++)if(roots[c]<first){
        first=roots[c];*which=edges[c];*side=sides[c];
    }
    return first;
}

#include "graph_pivot.inc"
static int contact_add(OwnershipSet *set, SharedGraph *g,int edge,int sign,int *solves,double elapsed,int seed){
    int status=independent_contact(set,g,edge,sign,elapsed,seed);
    if(status<=0)return status==0;
    for(int k=0;k<set->count;k++){
        OwnershipContact*c=set->entries+k;
        if(c->edge==edge && c->sign==sign){
            c->active=1;set->active_edge[edge]=1;return 1;
        }
    }
    if(set->count==set->capacity){
        int cap=2*set->capacity+4;
        void *ptr=realloc(set->entries,(size_t)cap*sizeof(*set->entries));
        if(!ptr)return 0;
        set->entries=ptr;set->capacity=cap;
    }
    SharedEdge f=cut_edge(set,g,edge);
    double *response=contact_cached_column(set->cache,g,f.i,f.j,sign,solves);
    if(!response){fprintf(stderr,"[contact column failed] i=%d j=%d\n",f.i,f.j);return 0;}
    set->entries[set->count++]=(OwnershipContact){edge,sign,1,response,0.,0.};
    set->active_edge[edge]=1;return 1;
}

/* Rows remain in insertion order. For this frozen graph the inner product
 * of a constraint row and a solved response column is independent of the
 * event time and of which other rows are active. Store the lower triangle. */
static int contact_gram(OwnershipSet *set,const SharedGraph *g){
    if(set->gram_capacity<set->count){
        int cap=set->capacity;
        double *data=malloc((size_t)cap*cap*sizeof(*data));
        if(!data)return 0;
        for(int row=0;row<set->gram_count;row++)
            memcpy(data+(size_t)row*cap,set->gram+(size_t)row*set->gram_capacity,(row+1)*sizeof(*data));
        free(set->gram);set->gram=data;set->gram_capacity=cap;
    }
    for(int k=set->gram_count;k<set->count;k++){
        const OwnershipContact *row=set->entries+k;
        SharedEdge face=cut_edge(set,g,row->edge);
        for(int l=0;l<=k;l++){
            const double *response=set->entries[l].response;
            set->gram[(size_t)k*set->gram_capacity+l]=row->sign*(response[face.i]-response[face.j]);
        }
    }
    set->gram_count=set->count;
    return 1;
}
/* Given an active set, both the multipliers and the projected rates are
 * affine in time. The dense matrix here has one row per active pair. */
static int contact_project(OwnershipSet*set,const SharedGraph*g,const GfsVarPressureState*u,
    double t,double*z,double*zdot){
    int m=0;
    for(int k=0;k<set->count;k++)m+=set->entries[k].active;
    memcpy(z,g->rate,(size_t)g->n*sizeof(double));memset(zdot,0,(size_t)g->n*sizeof(double));
    if(!m)return 1;
    if(!contact_gram(set,g))return 0;
    OwnershipContact **a=malloc(m*sizeof(*a));
    double *matrix=malloc((size_t)m*m*sizeof(double)),*rhs=malloc(2*(size_t)m*sizeof(double));
    int ok=0;if(!a||!matrix||!rhs)goto done;
    int j=0;for(int k=0;k<set->count;k++)if(set->entries[k].active)a[j++]=set->entries+k;
    for(int k=0;k<m;k++){
        SharedEdge f=cut_edge(set,g,a[k]->edge);
        double G,dG,vv;stage_cut_kinematics(set,g,a[k]->edge,u,t,&G,&dG,&vv);
        rhs[k]=a[k]->sign*(z[f.i]-z[f.j])-dG;
        rhs[m+k]=-2*vv;
        const double *row=set->gram+(size_t)(a[k]-set->entries)*set->gram_capacity;
        for(int l=0;l<=k;l++)matrix[k+l*m]=row[a[l]-set->entries];
    }
    int pivot=LAPACKE_dposv(LAPACK_COL_MAJOR,'L',m,2,matrix,m,rhs,m);
    if(pivot){fprintf(stderr,"[contact rank] rows=%d pivot=%d t=%.17g\n",m,pivot,t);goto done;}
    for(int k=0;k<m;k++){
        a[k]->lambda=rhs[k];a[k]->slope=rhs[m+k];
    }
    /* Independent output intervals keep the scalar summation order. */
    const int block=256;
#pragma omp parallel for schedule(static) if ((size_t)m*g->n>=131072 && !omp_in_parallel())
    for(int first=0;first<g->n;first+=block){
        const int last=first+block<g->n?first+block:g->n;
        for(int k=0;k<m;k++){
            const double *y=a[k]->response;
            for(int i=first;i<last;i++){
                z[i]-=rhs[k]*y[i];zdot[i]-=rhs[m+k]*y[i];
            }
        }
    }
    ok=1;
done:
    free(a);free(matrix);free(rhs);return ok;
}

#include "batch.inc"
static int contact_method(GfsVarPressureWorkspace*w,GfsVarPressureState*u,FaceShapeCell*c,
   SharedGraph*g,GfsVarPressureAudit*a,double *heat,int*solves,int grouped){
    int n=g->n,edge=-1,side=0,ok=0,events=0;
    double h=w->face_horizon;
    for(int i=0;i<n;i++)memset(c[i].contact_force,0,sizeof(c[i].contact_force));
    OwnershipSet set={.w=w,.base=w->blend_base,.h=h};

    double initial=next_contact(g,u,&set,NULL,g->rate,NULL,0.,&edge,&side);
    if(initial<0.)return -1;
    if(initial>h || (h>0 && initial==h))return 0; /* Ordinary free pressure graph. */
    set.cache=contact_cache_matrix(w,g);if(!set.cache)return -1;
    set.active_edge=calloc(g->nf+w->cut_count,sizeof(unsigned char));
    double *data=calloc(4*(size_t)n,sizeof(double)),t=0.;
    if(!set.active_edge||!data)goto done;
    if(!cache_contact_rays(&set,g,u))goto done;
    double *W=data,*z=W+n,*zdot=z+n,*average=zdot+n;
    for(int i=0;i<n;i++)W[i]=set.base?set.base[i].W:u[i].W;
    while(1){
        if(!contact_project(&set,g,u,t,z,zdot))goto done;
        int changed=0,release=-1;
        double exit_time=HUGE_VAL;
        for(int k=0;k<set.count;k++){
            OwnershipContact*entry=set.entries+k;if(!entry->active)continue;
            if(entry->lambda<0. || (entry->lambda==0. && entry->slope<0.)){
                entry->active=0;set.active_edge[entry->edge]=0;changed=1;break;
            }
            if(entry->slope<0. && -entry->lambda/entry->slope<exit_time){
                exit_time=-entry->lambda/entry->slope;release=k;
            }
        }
        if(changed){if(++events>g->nf){fprintf(stderr,"[contact pivots exhausted] count=%d\n",events);goto done;}continue;}
        double entry_time=next_contact(g,u,&set,W,z,zdot,t,&edge,&side);
        if(entry_time<0.)goto done;
        double dt=fmin(h-t,fmin(entry_time,exit_time));
        int event_in=entry_time<=dt && (h==0. || t+dt<h);
        int event_out=exit_time<=dt && (h==0. || t+dt<h);
        if(dt>0 || (h==0 && !event_in && !event_out)){
            double fraction=h>0.?dt/h:1.;
            for(int i=0;i<n;i++){
                double mid=z[i]+.5*dt*zdot[i];
                W[i]+=dt*mid;average[i]+=fraction*mid;
            }
            for(int k=0;k<g->nf;k++){
                SharedEdge f=g->edge[k];
                double q=((z[f.i]-z[f.j])-(g->kin[f.i]-g->kin[f.j]))/(2*f.f->distance);
                double dq=dt*(zdot[f.i]-zdot[f.j])/(2*f.f->distance);
                double mid=q+.5*dq;
                double variance=dq*dq/12.;
                double integral=fraction*f.f->area*(mid*mid+variance);
                heat[f.i]+=integral*f.left_z;heat[f.j]+=integral*f.right_z;
            }
            for(int k=0;k<set.count;k++){
                OwnershipContact*entry=set.entries+k;if(!entry->active)continue;
                SharedEdge f=cut_edge(&set,g,entry->edge);
                double mid=entry->lambda+.5*dt*entry->slope;
                g->lambda[f.i]+=fraction*entry->sign*mid;
                g->lambda[f.j]-=fraction*entry->sign*mid;
                cut_force(&set,g,entry->edge,u,t+.5*dt,fraction,mid,dt*dt*entry->slope/12.,c);

            }
            t+=dt;
        }
        if(!event_in&&!event_out)break;
        if(++events>g->nf){fprintf(stderr,"[contact pivots exhausted] count=%d\n",events);goto done;}
        if(event_out){
            set.entries[release].active=0;set.active_edge[set.entries[release].edge]=0;
        }
        if(event_in){
            if(!contact_add(&set,g,edge,side,solves,dt,0))goto done;
            if(grouped && dt==0. && t==0. && events==1 && !contact_seed(&set,g,u,W,z,zdot,t,solves))goto done;
        }
    }
    memcpy(g->rate,average,(size_t)n*sizeof(double));
    a->active=set.count;ok=1;
done:


    if(set.pivots)fprintf(stderr,"[contact basis] exchanges=%d\n",set.pivots);
    free(set.gram);free(set.rays);free(set.entries);free(set.active_edge);free(data);
    return ok?1:-1;
}

static int contact_average(GfsVarPressureWorkspace*w,GfsVarPressureState*u,FaceShapeCell*c,
   SharedGraph*g,GfsVarPressureAudit*a,double *heat,int*solves){
    int status=contact_method(w,u,c,g,a,heat,solves,1);
    if(status>=0)return status;
    memset(g->lambda,0,g->n*sizeof(double));memset(heat,0,g->n*sizeof(double));a->active=0;
    return contact_method(w,u,c,g,a,heat,solves,0);
}
