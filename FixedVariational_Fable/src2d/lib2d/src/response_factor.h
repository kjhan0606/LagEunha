/* One sparse contact-response factor per frozen graph. Fix one gauge row for
 * Cholesky, then express the answer in the original Jacobi quotient gauge. */
typedef struct {
    void *pt[64];
    MKL_INT iparm[64];
    double *pinned;
    double factor_s,backsolve_s,verify_s;
    int initialized,columns,ordinary_refinement,fallbacks; MKL_INT *sparse_rhs; MKL_INT *order; int *order_ready;
} ResponseFactor;
static int response_phase_batch(ResponseFactor *s,const SharedGraph *g,MKL_INT phase,MKL_INT count,double *b,double *x){
    MKL_INT n=g->n,one=1,kind=2,perm=0,quiet=0,error=0;
    const double start=omp_get_wtime();
    pardiso(s->pt,&one,&one,&kind,&phase,&n,s->pinned,g->row,g->col,s->sparse_rhs?s->sparse_rhs:(s->order?s->order:&perm),&count,s->iparm,&quiet,b,x,&error);
    const double elapsed=omp_get_wtime()-start;
    if(phase==12)s->factor_s+=elapsed;
    if(phase==33)s->backsolve_s+=elapsed;
    return error==0;
}
static int response_phase(ResponseFactor *s,const SharedGraph *g,MKL_INT phase,double *b,double *x){
    return response_phase_batch(s,g,phase,1,b,x);
}
static int check_response(ResponseFactor *s,const SharedGraph *g,const double *b,double *x){
    const double started=omp_get_wtime();
    const int n=g->n;
    long double total=0,weighted=0;
    for(int i=0;i<n;i++){total+=g->diag[i];weighted+=g->diag[i]*x[i];}
    double gauge=(double)(weighted/total);
    for(int i=0;i<n;i++)x[i]-=gauge;
    double *lx=malloc(n*sizeof(double));if(!lx)return 0;
    shared_L(g,x,lx);
    long double residual=0,scale=0;
    for(int i=0;i<n;i++){
        double delta=b[i]-lx[i];
        residual+=delta*delta/g->diag[i];scale+=b[i]*b[i]/g->diag[i];
    }
    free(lx);s->verify_s+=omp_get_wtime()-started;
    return residual<4e-20L*scale;
}
static int response_column(ResponseFactor *s,const SharedGraph *g,double *b,double *x){
    int n=g->n;
    int nonzero=0;
    for(int i=0;i<n && !nonzero;i++)nonzero=(b[i]!=0);
    if(!nonzero){memset(x,0,n*sizeof(*x));return 1;}
    if(!s->initialized){
        MKL_INT kind=2;
        pardisoinit(s->pt,&kind,s->iparm);
        s->iparm[34]=1;
        if(getenv("LAG_CONTACT_SPARSE_RHS_TEST")){
            s->sparse_rhs=calloc(n,sizeof(*s->sparse_rhs));
            if(!s->sparse_rhs)return 0;
            s->iparm[30]=2;
            s->iparm[7]=0;
        }
        if(s->order && !s->sparse_rhs)s->iparm[4]=*s->order_ready ? 1 : 2; /* Native CSR uses zero-based indices. */
        s->pinned=malloc((size_t)g->nz*sizeof(double));if(!s->pinned)return 0;
        memcpy(s->pinned,g->mat,(size_t)g->nz*sizeof(double));
        for(int k=g->row[0];k<g->row[1];k++)s->pinned[k]=k==g->row[0]?1.:0.;
        s->ordinary_refinement=s->iparm[7];
        s->initialized=1;
        if(!response_phase(s,g,12,b,x))return 0;
        if(s->order && !s->sparse_rhs && !*s->order_ready){
            unsigned char *used=calloc(n,sizeof(*used)); if(!used)return 0;
            for(int i=0;i<n;i++){
                int j=s->order[i];
                if(j<0 || j>=n || used[j]){free(used);return 0;}
                used[j]=1;
            }
            free(used);*s->order_ready=1;
        }
    }
    if(s->sparse_rhs){
        double gauge=b[0]; b[0]=0.;
        for(int i=0;i<n;i++)s->sparse_rhs[i]=(b[i]!=0);
        const int solved=response_phase(s,g,33,b,x);
        b[0]=gauge;
        if(!solved||!check_response(s,g,b,x)){
            fprintf(stderr,"[sparse rhs] failed original certificate solved=%d\n",solved);
            return 0;
        }
        s->columns++;
        return 1;
    }
    if(!getenv("LAG_CHECK_CONTACT_BEFORE_REFINE")){
        double gauge=b[0];b[0]=0.;
        int solved=response_phase(s,g,33,b,x);b[0]=gauge;
        if(!solved)return 0;
        s->columns++;
        return check_response(s,g,b,x);
    }
    s->iparm[7]=0;
    double gauge_load=b[0];b[0]=0.;
    int solved=response_phase(s,g,33,b,x);b[0]=gauge_load;
    if(!solved){
        s->iparm[7]=s->ordinary_refinement;b[0]=0.;
        solved=response_phase(s,g,33,b,x);b[0]=gauge_load;s->iparm[7]=0;
        if(!solved||!check_response(s,g,b,x))return 0;
        s->fallbacks++;s->columns++;return 1;
    }
    if(check_response(s,g,b,x)){s->columns++;return 1;}
    if(s->iparm[7]!=0||!s->ordinary_refinement)return 0;
    s->iparm[7]=s->ordinary_refinement;
    b[0]=0.;int refined=response_phase(s,g,33,b,x);b[0]=gauge_load;
    s->iparm[7]=0;
    if(!refined||!check_response(s,g,b,x))return 0;
    s->fallbacks++;s->columns++;return 1;
}
static void response_release(ResponseFactor *s,const SharedGraph *g){
    if(s->initialized){
        double dummy=0.;response_phase(s,g,-1,&dummy,&dummy);
        fprintf(stderr,"[contact factor] factorizations=1 response_columns=%d refined=%d factor_s=%.9g backsolve_s=%.9g verify_s=%.9g\n",
                s->columns,s->fallbacks,s->factor_s,s->backsolve_s,s->verify_s);
    }
    free(s->pinned);free(s->sparse_rhs);
}
