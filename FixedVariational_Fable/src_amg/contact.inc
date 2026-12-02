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

    double tm_next=0,tm_proj=0,tm_add=0,tm_rest=0,tm0=omp_get_wtime(),tq;int nproj=0,nnext=0;
    double initial=next_contact(g,u,&set,NULL,g->rate,NULL,0.,&edge,&side);
    if(initial<0.)return -1;
    if(initial>h || (h>0 && initial==h))return 0; /* Ordinary free pressure graph. */
    tq=omp_get_wtime();set.cache=contact_cache_matrix(w,g);if(!set.cache)return -1;double tm_cache=omp_get_wtime()-tq;
    set.active_edge=calloc(g->nf+w->cut_count,sizeof(unsigned char));
    double *data=calloc(4*(size_t)n,sizeof(double)),t=0.;
    if(!set.active_edge||!data)goto done;
    tq=omp_get_wtime();if(!cache_contact_rays(&set,g,u))goto done;double tm_rays=omp_get_wtime()-tq,tm_seed=0;
    double *W=data,*z=W+n,*zdot=z+n,*average=zdot+n;
    for(int i=0;i<n;i++)W[i]=set.base?set.base[i].W:u[i].W;
    while(1){
        tq=omp_get_wtime();if(!contact_project(&set,g,u,t,z,zdot))goto done;tm_proj+=omp_get_wtime()-tq;nproj++;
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
        tq=omp_get_wtime();double entry_time=next_contact(g,u,&set,W,z,zdot,t,&edge,&side);tm_next+=omp_get_wtime()-tq;nnext++;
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
            tq=omp_get_wtime();if(!contact_add(&set,g,edge,side,solves,dt,0))goto done;tm_add+=omp_get_wtime()-tq;
            tq=omp_get_wtime();if(grouped && dt==0. && t==0. && events==1 && !contact_seed(&set,g,u,W,z,zdot,t,solves))goto done;tm_seed+=omp_get_wtime()-tq;
        }
    }
    memcpy(g->rate,average,(size_t)n*sizeof(double));
    a->active=set.count;ok=1;
done:


    if(set.pivots)fprintf(stderr,"[contact basis] exchanges=%d\n",set.pivots);
    if(getenv("LAG3D_CONTACT_TIMING"))fprintf(stderr,"[contact timing] total=%.3f next=%.3f(%d) project=%.3f(%d) add=%.3f events=%d active=%d cache=%.3f rays=%.3f seed=%.3f grouped=%d\n",omp_get_wtime()-tm0,tm_next,nnext,tm_proj,nproj,tm_add,events,set.count,tm_cache,tm_rays,tm_seed,grouped);
    free(set.gram);free(set.rays);free(set.entries);free(set.active_edge);free(data);
    return ok?1:-1;
}

static int contact_discrete(GfsVarPressureWorkspace*,GfsVarPressureState*,FaceShapeCell*,SharedGraph*,GfsVarPressureAudit*,double*,int*);
static int contact_average(GfsVarPressureWorkspace*w,GfsVarPressureState*u,FaceShapeCell*c,
   SharedGraph*g,GfsVarPressureAudit*a,double *heat,int*solves){
    {static int disc=-1;if(disc<0){const char*e=getenv("LAG3D_CONTACT_DISCRETE");disc=e&&!strcmp(e,"1");}
     if(disc){for(int i=0;i<g->n;i++)memset(c[i].contact_force,0,sizeof(c[i].contact_force));
      int st=contact_discrete(w,u,c,g,a,heat,solves);if(st>=0)return st;
      fprintf(stderr,"[contact discrete] fallback to event method\n");
      memset(g->lambda,0,g->n*sizeof(double));memset(heat,0,g->n*sizeof(double));}}
    int status=contact_method(w,u,c,g,a,heat,solves,1);
    if(status>=0)return status;
    memset(g->lambda,0,g->n*sizeof(double));memset(heat,0,g->n*sizeof(double));a->active=0;
    return contact_method(w,u,c,g,a,heat,solves,0);
}

/* LAG3D_CONTACT_DISCRETE=1: stage-discrete ownership contact.
 * The constraint s*(W_i-W_j) <= G_e is imposed at the stage end t=h (h>0) or on the rate for
 * pairs tight at t=0 (h=0), as equalities on a forest of active pairs. Each component of the
 * forest is contracted to one unknown, so a primal-dual active-set iteration costs one reduced
 * PCG solve, independent of the number of active pairs. Exact work identity: the reaction does
 * work lambda*(G(h)-G(0))/h on the generators through a force evaluated at h/2, and
 * lambda*s*dz on the weights; their difference is lambda*slack(0)/h >= 0, booked as heat on the
 * pair. Face heat uses the constant stage rate (no within-stage variance term). */
typedef struct {int edge,sign,i,j,active;double c,lambda,slack0,key;} CdEntry;
static const CdEntry*cd_sort_base;
static int cd_key_order(const void*a,const void*b){double x=cd_sort_base[*(const int*)a].key,y=cd_sort_base[*(const int*)b].key;return (x<y)-(x>y);}
static int cd_find(int*uf,int v){while(uf[v]!=v){uf[v]=uf[uf[v]];v=uf[v];}return v;}
static int cd_path(int s,int t,const int*hd,const int*nx,const int*to,const int*ed,const unsigned char*alive,
                   int*stamp,int st,int*pv,int*pedg,int*queue){
    int qh=0,qt=0;queue[qt++]=s;stamp[s]=st;pv[s]=-1;
    while(qh<qt){int a=queue[qh++];if(a==t)return 1;
        for(int p=hd[a];p>=0;p=nx[p]){if(!alive[ed[p]])continue;int b=to[p];if(stamp[b]==st)continue;
            stamp[b]=st;pv[b]=a;pedg[b]=ed[p];queue[qt++]=b;}}
    return 0;
}
static int cd_forest(CdEntry*en,int m,unsigned char*flag,int*hd,int*stamp,int*pv,int*pedg,int*queue,int*drops){
    int *list=malloc((size_t)(m+1)*sizeof(int)),*nx=malloc((size_t)(2*m+1)*sizeof(int)),*to=malloc((size_t)(2*m+1)*sizeof(int)),
        *ed=malloc((size_t)(2*m+1)*sizeof(int));unsigned char*alive=calloc((size_t)m+1,1);
    if(!list||!nx||!to||!ed||!alive){free(list);free(nx);free(to);free(ed);free(alive);return 0;}
    static int st=0;int na=0,nn=0,ne=0;
    for(int k=0;k<m;k++)if(en[k].active&&en[k].key<1e199){en[k].key=en[k].lambda;list[na++]=k;}
    for(int k=0;k<m;k++)if(en[k].active&&en[k].key>=1e199)list[na+nn++]=k;
    cd_sort_base=en;qsort(list,na,sizeof(int),cd_key_order);qsort(list+na,nn,sizeof(int),cd_key_order);
    for(int q=0;q<na+nn;q++){int k=list[q];CdEntry*E=en+k;int drop=k;
        if(++st==0x7fffffff){st=1;}
        if(cd_path(E->i,E->j,hd,nx,to,ed,alive,stamp,st,pv,pedg,queue)){
            if(q>=na){double best=HUGE_VAL;
                for(int v=E->j;v!=E->i;v=pv[v]){int p=pedg[v],a=pv[v];
                    int alpha=(a==en[p].i)?E->sign*en[p].sign:-E->sign*en[p].sign;
                    if(alpha>0&&en[p].lambda<best){best=en[p].lambda;drop=p;}}}
        }else drop=-1;
        if(drop>=0){CdEntry*D=en+drop;D->active=0;alive[drop]=0;flag[2*(size_t)D->edge+(D->sign>0)]=0;++*drops;}
        if(drop!=k){alive[k]=1;
            to[ne]=E->j;ed[ne]=k;nx[ne]=hd[E->i];hd[E->i]=ne++;
            to[ne]=E->i;ed[ne]=k;nx[ne]=hd[E->j];hd[E->j]=ne++;}
    }
    for(int k=0;k<m;k++){hd[en[k].i]=-1;hd[en[k].j]=-1;if(en[k].key>=1e199)en[k].key=0;}
    free(list);free(nx);free(to);free(ed);free(alive);return 1;
}
static void cd_apply(sparse_matrix_t A,struct matrix_descr ds,const int*root,const int*mem,int nm,int n,const double*q,double*x,double*y){
    memcpy(x,q,(size_t)n*sizeof(double));
    for(int k=0;k<nm;k++)x[mem[k]]=q[root[mem[k]]];
    mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,1,A,ds,x,0,y);
    for(int k=0;k<nm;k++){y[root[mem[k]]]+=y[mem[k]];y[mem[k]]=0;}
}
static int cd_pcg(sparse_matrix_t A,struct matrix_descr ds,const int*root,const int*mem,int nm,int n,
                  const double*dr,const double*b,double*q,int*iterations){
    double *r=malloc(5*(size_t)n*sizeof(double));if(!r)return 0;
    double *zz=r+n,*p=zz+n,*ap=p+n,*x=ap+n,nb=cblas_dnrm2(n,b,1),prev=0;int ok=0,restart=1;
    for(int k=0;k<nm;k++)q[mem[k]]=0;
    if(nb==0){memset(q,0,(size_t)n*sizeof(double));free(r);return 1;}
    cd_apply(A,ds,root,mem,nm,n,q,x,ap);
#pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++)r[i]=b[i]-ap[i];
    for(int it=0;it<4000;it++){
        if(cblas_dnrm2(n,r,1)<=2e-14*nb){
            cd_apply(A,ds,root,mem,nm,n,q,x,ap);
            double e=0;for(int i=0;i<n;i++){double d=b[i]-ap[i];e+=d*d;}
            if(sqrt(e)<=5e-14*nb){ok=1;break;}
#pragma omp parallel for schedule(static)
            for(int i=0;i<n;i++)r[i]=b[i]-ap[i];
            restart=1;
        }
#pragma omp parallel for schedule(static)
        for(int i=0;i<n;i++)zz[i]=dr[i]>0?r[i]/dr[i]:0;
        double rz=cblas_ddot(n,r,1,zz,1);if(!(rz>0&&isfinite(rz)))break;
        if(restart){memcpy(p,zz,(size_t)n*sizeof(double));restart=0;}else{double beta=rz/prev;
#pragma omp parallel for schedule(static)
            for(int i=0;i<n;i++)p[i]=zz[i]+beta*p[i];}
        cd_apply(A,ds,root,mem,nm,n,p,x,ap);
        double den=cblas_ddot(n,p,1,ap,1);if(!(den>0&&isfinite(den)))break;
        double al=rz/den;cblas_daxpy(n,al,p,1,q,1);cblas_daxpy(n,-al,ap,1,r,1);prev=rz;++*iterations;
    }
    free(r);return ok;
}
static double cd_slack(const OwnershipSet*set,const SharedGraph*g,int e,int s,int i,int j,const GfsVarPressureState*u,
                       const double*W,const double*z,double t,double*G0,double*dG0){
    double G,dG,vv;stage_cut_kinematics(set,g,e,u,t,&G,&dG,&vv);
    if(G0){double a,b2,c2;stage_cut_kinematics(set,g,e,u,0.,&a,&b2,&c2);*G0=a;*dG0=b2;}
    return G-s*((W[i]-W[j])+t*(z[i]-z[j]));
}
static int contact_discrete(GfsVarPressureWorkspace*w,GfsVarPressureState*u,FaceShapeCell*c,
   SharedGraph*g,GfsVarPressureAudit*a,double *heat,int*solves){
    const int n=g->n,total=g->nf+w->cut_count;const double h=w->face_horizon;
    const int timing=getenv("LAG3D_CONTACT_TIMING")!=NULL;double t0=omp_get_wtime();
    OwnershipSet set={.w=w,.base=w->blend_base,.h=h};
    int ok=-1,m=0,cap=0,iters=0,nsolve=0,it=0,drops=0;
    CdEntry*en=NULL;unsigned char*flag=calloc((size_t)total*2,1);
    double *W=malloc((size_t)n*sizeof(double)),*z=malloc((size_t)n*sizeof(double)),*o=calloc(n,sizeof(double)),
           *q=calloc(n,sizeof(double)),*b=malloc((size_t)n*sizeof(double)),*y=malloc((size_t)n*sizeof(double)),
           *dr=malloc((size_t)n*sizeof(double)),*acc=calloc(n,sizeof(double));
    int *root=malloc((size_t)n*sizeof(int)),*par=malloc((size_t)n*sizeof(int)),*pe=malloc((size_t)n*sizeof(int)),
        *order=malloc((size_t)n*sizeof(int)),*mem=malloc((size_t)n*sizeof(int)),*uf=malloc((size_t)n*sizeof(int)),*ufl=malloc((size_t)n*sizeof(int));int nuf=0;
    int *hd=malloc((size_t)n*sizeof(int)),*stamp=calloc(n,sizeof(int)),*pv=malloc((size_t)n*sizeof(int)),*pedg=malloc((size_t)n*sizeof(int)),*queue=malloc((size_t)n*sizeof(int));
    sparse_matrix_t A=NULL;struct matrix_descr ds={SPARSE_MATRIX_TYPE_SYMMETRIC,SPARSE_FILL_MODE_UPPER,SPARSE_DIAG_NON_UNIT};
    if(!flag||!W||!z||!o||!q||!b||!y||!dr||!acc||!root||!par||!pe||!order||!mem||!uf||!ufl||!hd||!stamp||!pv||!pedg||!queue)goto done;
    for(int i=0;i<n;i++){uf[i]=i;hd[i]=-1;}
    if(!cache_contact_rays(&set,g,u))goto done;
    for(int i=0;i<n;i++){W[i]=set.base?set.base[i].W:u[i].W;z[i]=g->rate[i];root[i]=i;par[i]=-1;}
    double zmean=0;for(int i=0;i<n;i++)zmean+=z[i]/n;
    double dscale=0;for(int i=0;i<n;i++)dscale=fmax(dscale,fabs(g->drive[i]));
    if(mkl_sparse_d_create_csr(&A,SPARSE_INDEX_BASE_ZERO,n,n,g->row,g->row+1,g->col,g->mat)!=SPARSE_STATUS_SUCCESS)goto done;
    mkl_sparse_set_mv_hint(A,SPARSE_OPERATION_NON_TRANSPOSE,ds,64);mkl_sparse_optimize(A);
    int touched=0,released_prev=0;
    for(it=0;it<40;it++){
        /* 1. violated constraints under the current rates enter the set */
        int added=0;
#pragma omp parallel for schedule(static) reduction(+:added)
        for(int e=0;e<total;e++){
            if(duplicate_face_constraint(&set,g,e))continue;
            SharedEdge f=cut_edge(&set,g,e);int i=f.i,j=f.j;
            for(int s=e<g->nf?-1:1;s<=1;s+=2){
                unsigned char*fl=flag+2*(size_t)e+(s>0);if(*fl&1)continue;
                double G0,dG0,sl=cd_slack(&set,g,e,s,i,j,u,W,z,h,&G0,&dG0);
                double tol=128*DBL_EPSILON*(G0+fabs(W[i])+fabs(W[j]));
                int viol;
                if(h>0)viol=sl< -tol;
                else{double s0=G0-s*(W[i]-W[j]);double btol=128*DBL_EPSILON*(fabs(dG0)+fabs(z[i])+fabs(z[j]));
                     viol=s0<=tol && dG0-s*(z[i]-z[j])< -btol;}
                if(viol){*fl|=2;added++;}
            }
        }
        if(added){
            for(int e=0;e<total;e++)for(int s=0;s<2;s++){unsigned char*fl=flag+2*(size_t)e+s;if(!(*fl&2))continue;*fl=1;
                if(m==cap){cap=2*cap+64;void*p=realloc(en,(size_t)cap*sizeof(*en));if(!p)goto done;en=p;}
                SharedEdge f=cut_edge(&set,g,e);int sg=s?1:-1;double G0,dG0;
                double Gh=cd_slack(&set,g,e,sg,f.i,f.j,u,W,z,h,&G0,&dG0)+sg*((W[f.i]-W[f.j])+h*(z[f.i]-z[f.j]));
                double cc=h>0?(Gh-sg*(W[f.i]-W[f.j]))/h:dG0;
                double vi=-cd_slack(&set,g,e,sg,f.i,f.j,u,W,z,h,NULL,NULL);en[m++]=(CdEntry){e,sg,f.i,f.j,1,cc,0.,G0-sg*(W[f.i]-W[f.j]),1e300*0+HUGE_VAL};en[m-1].key=1e200+fmax(vi,0)*1e100;}
        }
        if(it==0&&!added){ok=0;break;} /* free rates feasible: ordinary graph */
        if(it>0&&!added&&!released_prev){ok=1;break;}
        /* 2. forest of active pairs. Previously active pairs (a forest) enter by decreasing multiplier.
         * A new violator that closes a cycle is a dependent row, row_e = sum_p alpha_p row_p on the tree
         * path, alpha_p = +-1; raising its multiplier lowers lambda_p on alpha_p>0, so the pair that
         * leaves is the smallest lambda_p with alpha_p>0 (dual ratio test, Goldfarb-Idnani). */
        for(int k=0;k<touched;k++){int v=order[k];root[v]=v;par[v]=-1;o[v]=0;acc[v]=0;}
        touched=0;int nm=0;
        if(!cd_forest(en,m,flag,hd,stamp,pv,pedg,queue,&drops))goto done;
        unsigned char*used=calloc(m?m:1,1);if(!used)goto done;
        for(int k0=0;k0<m;k0++){if(!en[k0].active||used[k0])continue;
            if(par[en[k0].i]>=0||par[en[k0].j]>=0)continue;
            int start=en[k0].i,head=touched;par[start]=start;pe[start]=-1;root[start]=start;o[start]=0;order[touched++]=start;
            for(int qh=head;qh<touched;qh++){int cur=order[qh];
                for(int k=0;k<m;k++){if(!en[k].active||used[k])continue;
                    int oth=en[k].i==cur?en[k].j:en[k].j==cur?en[k].i:-1;if(oth<0)continue;
                    used[k]=1;
                    if(par[oth]>=0){fprintf(stderr,"[contact discrete] unexpected cycle\n");goto done;}
                    par[oth]=cur;pe[oth]=k;root[oth]=root[cur];
                    o[oth]=(cur==en[k].i)?o[cur]-en[k].sign*en[k].c:o[cur]+en[k].sign*en[k].c;
                    order[touched++]=oth;mem[nm++]=oth;}
            }
        }
        free(used);
        /* reduced Jacobi diagonal */
        memcpy(dr,g->diag,(size_t)n*sizeof(double));
        for(int k=0;k<nm;k++){int v=mem[k];dr[root[v]]+=g->diag[v];dr[v]=0;}
        for(int k=0;k<touched;k++){int v=order[k];for(int p=g->row[v]+1;p<g->row[v+1];p++){int j=g->col[p];
            if(par[j]>=0&&root[j]==root[v])dr[root[v]]+=2*g->mat[p];}}
        /* rhs = P^T (drive - G o) */
        mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,1,A,ds,o,0,y);
        for(int i=0;i<n;i++)b[i]=g->drive[i]-y[i];
        for(int k=0;k<nm;k++){b[root[mem[k]]]+=b[mem[k]];b[mem[k]]=0;}
        for(int i=0;i<n;i++)q[i]=z[i]-o[i];
        if(!cd_pcg(A,ds,root,mem,nm,n,dr,b,q,&iters)){fprintf(stderr,"[contact discrete] reduced pcg failed it=%d m=%d\n",it,m);goto done;}
        nsolve++;
        for(int i=0;i<n;i++)z[i]=q[i]+o[i];
        for(int k=0;k<nm;k++){int v=mem[k];z[v]=q[root[v]]+o[v];}
        {double zm=0;for(int i=0;i<n;i++)zm+=z[i]/n;for(int i=0;i<n;i++)z[i]+=zmean-zm;}
        /* 3. multipliers by leaf-to-root peeling of the residual drive - G z */
        mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,1,A,ds,z,0,y);
        for(int k=0;k<touched;k++){int v=order[k];acc[v]=g->drive[v]-y[v];}
        for(int k=0;k<m;k++)en[k].lambda=0;
        for(int k=touched-1;k>=0;k--){int v=order[k];if(pe[v]<0)continue;int e=pe[v],p=par[v];
            en[e].lambda=(v==en[e].i)?en[e].sign*acc[v]:-en[e].sign*acc[v];acc[p]+=acc[v];}
        released_prev=0;
        for(int k=0;k<m;k++)if(en[k].active&&en[k].lambda<-1e-12*fmax(dscale,1e-300)){en[k].active=0;flag[2*(size_t)en[k].edge+(en[k].sign>0)]=0;released_prev++;}
    }
    if(ok<0&&it>=40){int act0=0;for(int k=0;k<m;k++)act0+=en[k].active;
        fprintf(stderr,"[contact discrete] pdas exhausted h=%.4g entries=%d active=%d released=%d drops=%d\n",h,m,act0,released_prev,drops);}
    if(ok==1){int act0=0;for(int k=0;k<m;k++)act0+=en[k].active;if(!act0)ok=0;}
    if(ok==1){
        int act=0;memset(g->lambda,0,(size_t)n*sizeof(double));
        for(int k=0;k<m;k++){if(!en[k].active)continue;act++;CdEntry*E=en+k;
            g->lambda[E->i]+=E->sign*E->lambda;g->lambda[E->j]-=E->sign*E->lambda;
            cut_force(&set,g,E->edge,u,.5*h,1.,E->lambda,0.,c);
            if(h>0){double imp=E->lambda*E->slack0/h;heat[E->i]+=.5*imp;heat[E->j]+=.5*imp;}}
        for(int k=0;k<g->nf;k++){SharedEdge f=g->edge[k];
            double qf=((z[f.i]-z[f.j])-(g->kin[f.i]-g->kin[f.j]))/(2*f.f->distance);
            heat[f.i]+=f.f->area*qf*qf*f.left_z;heat[f.j]+=f.f->area*qf*qf*f.right_z;}
        memcpy(g->rate,z,(size_t)n*sizeof(double));a->active=act;*solves+=nsolve;
    }
    if(timing){double smin=HUGE_VAL,lmin=HUGE_VAL;int sneg=0;for(int k=0;k<m;k++)if(en[k].active){smin=fmin(smin,en[k].slack0);lmin=fmin(lmin,en[k].lambda);sneg+=en[k].slack0<0;}
      fprintf(stderr,"[contact discrete] h=%.4g ok=%d pdas=%d solves=%d iterations=%d entries=%d drops=%d seconds=%.3f min_slack0=%.3g neg_slack0=%d min_lambda=%.3g\n",h,ok,it,nsolve,iters,m,drops,omp_get_wtime()-t0,smin,sneg,lmin);}
done:
    if(A)mkl_sparse_destroy(A);
    free(set.rays);free(en);free(flag);free(W);free(z);free(o);free(q);free(b);free(y);free(dr);free(acc);
    free(root);free(par);free(pe);free(order);free(mem);free(uf);free(ufl);free(hd);free(stamp);free(pv);free(pedg);free(queue);
    return ok;
}
