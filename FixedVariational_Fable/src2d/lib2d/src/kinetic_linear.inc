/* Solve the same face-current equations on paths and on arbitrary sparse meshes.
 * Fixed rates are Dirichlet data; an unconstrained component has one free origin. */
typedef struct {
    int initialized, profile, try_iterative, solves, iterations, fallbacks;
    double solver_seconds, verified_residual;
    int *offset,*neighbor;
    double *weight,*workspace;
} SharedFactor;

static void current_release(SharedFactor *p){
    free(p->offset);free(p->neighbor);free(p->weight);free(p->workspace);
}

static int current_path(const SharedGraph *g){
    if(g->nz!=2*g->n-1)return 0;
    for(int i=0;i<g->n-1;i++)
        if(g->row[i+1]-g->row[i]!=2 || g->col[g->row[i]+1]!=i+1)return 0;
    return 1;
}
static inline double boundary_rate(const SharedGraph *g,int i){
    return g->fixed[i]<0?g->lower[i]:(g->fixed[i]==1?g->upper[i]:0.);
}
static inline double conductance(const SharedGraph *g,int i){return -g->mat[g->row[i]+1];}

/* Every free node satisfies J_right-J_left=b. Given rates at a segment's two
 * ends the remaining constant current follows from the sum of its voltage drops. */
static int current_path_solve(SharedGraph *g){
    const int n=g->n;
    int a=0;while(a<n && !g->fixed[a])a++;
    if(a==n)return 0;
    g->sol[a]=boundary_rate(g,a);
    long double current=0;
    for(int i=0;i<a;i++){current+=g->drive[i];g->rhs[i]=(double)current;}
    long double value=g->sol[a];
    for(int i=a-1;i>=0;i--){value+=g->rhs[i]/conductance(g,i);g->sol[i]=(double)value;}
    for(int l=a;l<n;){
        int r=l+1;while(r<n&&!g->fixed[r])r++;
        if(r==n){
            current=0;
            for(int i=n-1;i>l;i--){current-=g->drive[i];g->rhs[i-1]=(double)current;}
            value=g->sol[l];
            for(int i=l;i<n-1;i++){value-=g->rhs[i]/conductance(g,i);g->sol[i+1]=(double)value;}
            break;
        }
        long double R=0,drop=0;
        current=0;
        for(int i=l;i<r;i++){
            if(i>l)current+=g->drive[i];
            long double inv=1.L/conductance(g,i);R+=inv;drop+=current*inv;
        }
        current=((long double)g->sol[l]-boundary_rate(g,r)-drop)/R;
        value=g->sol[l];
        for(int i=l;i<r-1;i++){
            if(i>l)current+=g->drive[i];
            value-=current/conductance(g,i);g->sol[i+1]=(double)value;
        }
        g->sol[r]=boundary_rate(g,r);l=r;
    }
    return 1;
}
static int current_matrix(const SharedGraph *g,SharedFactor *p){
    if(p->offset)return 1;
    int n=g->n;
    p->offset=calloc(n+1,sizeof(int));p->neighbor=malloc(2*(g->nz-n)*sizeof(int));
    p->weight=malloc(2*(g->nz-n)*sizeof(double));p->workspace=calloc(4*(size_t)n,sizeof(double));
    int *next=calloc(n,sizeof(int));
    if(!p->offset||!p->neighbor||!p->weight||!p->workspace||!next){free(next);return 0;}
    for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){p->offset[i+1]++;p->offset[g->col[k]+1]++;}
    for(int i=0;i<n;i++)p->offset[i+1]+=p->offset[i];
    memcpy(next,p->offset,n*sizeof(int));
    for(int i=0;i<n;i++)for(int k=g->row[i]+1;k<g->row[i+1];k++){
        int j=g->col[k],ij=next[i]++,ji=next[j]++;
        p->neighbor[ij]=j;p->neighbor[ji]=i;p->weight[ij]=p->weight[ji]=-g->mat[k];
    }
    free(next);return 1;
}
static void current_apply(const SharedGraph *g,const SharedFactor *p,const double *x,double *y,int free_graph){
    int n=g->n;
#pragma omp parallel for schedule(static) if(n>4096)
    for(int i=0;i<n;i++){
        double value=0;
        if(free_graph||!g->fixed[i])for(int k=p->offset[i];k<p->offset[i+1];k++)
            value+=p->weight[k]*(x[i]-x[p->neighbor[k]]);
        y[i]=value;
    }
}

static int current_solve_load(SharedGraph *g,SharedFactor *p,int free_graph){
    p->solves++;int n=g->n;

    if(current_path(g))return current_path_solve(g);
    if(!current_matrix(g,p))return 0;
    double *res=p->workspace,*dir=res+n,*ap=dir+n,*z=ap+n;
    /* Solve in the Laplacian quotient directly, without an artificial point
     * source or a preferred plane. The caller chooses the admissible origin. */
    for(int i=0;i<n;i++)g->sol[i]=(!free_graph&&g->fixed[i])?boundary_rate(g,i):0.;
    current_apply(g,p,g->sol,ap,free_graph);
    double rz=0;
#pragma omp parallel for reduction(+:rz) if(n>4096)
    for(int i=0;i<n;i++){
        res[i]=free_graph||!g->fixed[i]?g->drive[i]-ap[i]:0.;
        dir[i]=res[i]/g->diag[i];rz+=res[i]*dir[i];
    }
    if(rz==0)return 1;
    const double initial=rz, threshold=initial*1e-24;
    for(int it=0;it<n;it++){
        current_apply(g,p,dir,ap,free_graph);
        double denominator=0;
#pragma omp parallel for reduction(+:denominator) if(n>4096)
        for(int i=0;i<n;i++)denominator+=dir[i]*ap[i];
        if(!(denominator>0))return 0;
        double alpha=rz/denominator,rz_new=0;
#pragma omp parallel for reduction(+:rz_new) if(n>4096)
        for(int i=0;i<n;i++){
            g->sol[i]+=alpha*dir[i];res[i]-=alpha*ap[i];
            z[i]=res[i]/g->diag[i];rz_new+=z[i]*res[i];
        }
        p->iterations++;
        if(rz_new<=threshold){
            current_apply(g,p,g->sol,ap,free_graph);
            double true_res=0;
#pragma omp parallel for reduction(+:true_res) if(n>4096)
            for(int i=0;i<n;i++)if(free_graph||!g->fixed[i]){
                double v=g->drive[i]-ap[i];true_res+=v*v/g->diag[i];
            }
            p->verified_residual=sqrt(true_res/initial);
            return p->verified_residual<2e-10;
        }
        double beta=rz_new/rz;
#pragma omp parallel for if(n>4096)
        for(int i=0;i<n;i++)dir[i]=z[i]+beta*dir[i];
        rz=rz_new;
    }
    return 0;
}

static int shared_solve(SharedGraph *g,SharedFactor *p,int free_graph){
    if(!current_solve_load(g,p,free_graph))return 0;
    if(!free_graph)return 1;
    SharedGraph kinetic=*g;
    kinetic.drive=g->trace;kinetic.sol=g->sol+g->n;
    return current_solve_load(&kinetic,p,free_graph);
}
