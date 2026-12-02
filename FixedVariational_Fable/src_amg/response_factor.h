/* One sparse contact-response factor per frozen graph. Fix one gauge row for
 * Cholesky, then express the answer in the original Jacobi quotient gauge. */
typedef struct {
    void *pt[64];
    MKL_INT iparm[64];
    double *pinned;
    int initialized,columns,ordinary_refinement,fallbacks,cg_columns,cg_failures,cg_iterations; MKL_INT *order; int *order_ready; void *amg; int amg_failed; double amg_seconds;
} ResponseFactor;
static int response_phase(ResponseFactor *s,const SharedGraph *g,MKL_INT phase,double *b,double *x){
    MKL_INT n=g->n,one=1,kind=2,perm=0,quiet=0,error=0;
    pardiso(s->pt,&one,&one,&kind,&phase,&n,s->pinned,g->row,g->col,s->order?s->order:&perm,&one,s->iparm,&quiet,b,x,&error);
    return error==0;
}
static int check_response(const SharedGraph *g,const double *b,double *x){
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
    free(lx);
    return residual<4e-20L*scale;
}
extern void *gfs_var_amg_create(int,const int *,const int *,const double *);
extern int gfs_var_amg_apply(void *,int,const double *,double *);
extern void gfs_var_amg_destroy(void *);
/* LAG3D_CONTACT_AMG=1: same SPD system and the same acceptance test (check_response), one AMG
 * hierarchy per frozen contact graph instead of a Jacobi preconditioner per column. */
static int response_amg_pcg(ResponseFactor *s,const SharedGraph *g,const double *b,double *x,int *iterations){
    const int n=g->n;
    if(!s->amg&&!s->amg_failed){double t0=omp_get_wtime();s->amg=gfs_var_amg_create(n,g->row,g->col,g->mat);s->amg_seconds+=omp_get_wtime()-t0;if(!s->amg)s->amg_failed=1;}
    if(!s->amg)return 0;
    sparse_matrix_t a=NULL;struct matrix_descr ds={SPARSE_MATRIX_TYPE_SYMMETRIC,SPARSE_FILL_MODE_UPPER,SPARSE_DIAG_NON_UNIT};
    if(mkl_sparse_d_create_csr(&a,SPARSE_INDEX_BASE_ZERO,n,n,g->row,g->row+1,g->col,g->mat)!=SPARSE_STATUS_SUCCESS)return 0;
    double *r=malloc(4*(size_t)n*sizeof(double));if(!r){mkl_sparse_destroy(a);return 0;}
    double *z=r+n,*p=z+n,*ap=p+n,norm_b=cblas_dnrm2(n,b,1),prev=0;int ok=0,restart=1;
    memset(x,0,(size_t)n*sizeof(*x));memcpy(r,b,(size_t)n*sizeof(*r));
    /* project the constant null space out of the residual so the singular coarse level sees a consistent load */
    for(int it=0;it<400;it++){
        long double mean=0;for(int i=0;i<n;i++)mean+=r[i];mean/=n;for(int i=0;i<n;i++)r[i]-=(double)mean;
        if(!gfs_var_amg_apply(s->amg,n,r,z))break;
        double rz=cblas_ddot(n,r,1,z,1);if(!(rz>0&&isfinite(rz)))break;
        if(restart){memcpy(p,z,(size_t)n*sizeof(*p));restart=0;}else{double beta=rz/prev;
#pragma omp parallel for schedule(static)
            for(int i=0;i<n;i++)p[i]=z[i]+beta*p[i];}
        mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,1,a,ds,p,0,ap);
        double den=cblas_ddot(n,p,1,ap,1);if(!(den>0&&isfinite(den)))break;
        double al=rz/den;cblas_daxpy(n,al,p,1,x,1);cblas_daxpy(n,-al,ap,1,r,1);prev=rz;++*iterations;
        if(cblas_dnrm2(n,r,1)>2e-14*norm_b)continue;
        memcpy(r,b,(size_t)n*sizeof(*r));mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,-1,a,ds,x,1,r);
        if(cblas_dnrm2(n,r,1)<=5e-14*norm_b){ok=1;break;}
        restart=1;
    }
    free(r);mkl_sparse_destroy(a);return ok;
}
static int response_column(ResponseFactor *s,const SharedGraph *g,double *b,double *x){
    int n=g->n;
    int nonzero=0;
    for(int i=0;i<n && !nonzero;i++)nonzero=(b[i]!=0);
    if(!nonzero){memset(x,0,n*sizeof(*x));return 1;}
    {static int amg=-1;if(amg<0){const char*e=getenv("LAG3D_CONTACT_AMG");amg=e&&!strcmp(e,"1");}
     if(amg){int it=0;if(response_amg_pcg(s,g,b,x,&it)&&check_response(g,b,x)){s->cg_columns++;s->cg_iterations+=it;return 1;}s->cg_failures++;}}
    if(getenv("LAG3D_CONTACT_PCG")){
        SharedGraph view=*g;
        view.work=g->mat; view.rhs=b; view.sol=x;
        double worst=0; int iterations=0;
        if(shared_pcg_initial(&view,1,&iterations,&worst,0) && check_response(g,b,x)){
            s->cg_columns++;s->cg_iterations+=iterations;return 1;
        }
        s->cg_failures++;
    }
    if(!s->initialized){
        MKL_INT kind=2;
        pardisoinit(s->pt,&kind,s->iparm);
        s->iparm[34]=1;
        if(s->order)s->iparm[4]=*s->order_ready ? 1 : 2; /* Native CSR uses zero-based indices. */
        s->pinned=malloc((size_t)g->nz*sizeof(double));if(!s->pinned)return 0;
        memcpy(s->pinned,g->mat,(size_t)g->nz*sizeof(double));
        for(int k=g->row[0];k<g->row[1];k++)s->pinned[k]=k==g->row[0]?1.:0.;
        s->ordinary_refinement=s->iparm[7];
        s->initialized=1;
        if(!response_phase(s,g,12,b,x))return 0;
        if(s->order && !*s->order_ready){
            unsigned char *used=calloc(n,sizeof(*used)); if(!used)return 0;
            for(int i=0;i<n;i++){
                int j=s->order[i];
                if(j<0 || j>=n || used[j]){free(used);return 0;}
                used[j]=1;
            }
            free(used);*s->order_ready=1;
        }
    }
    s->iparm[7]=0;
    double gauge_load=b[0];b[0]=0.;
    int solved=response_phase(s,g,33,b,x);b[0]=gauge_load;
    if(!solved){
        s->iparm[7]=s->ordinary_refinement;b[0]=0.;
        solved=response_phase(s,g,33,b,x);b[0]=gauge_load;s->iparm[7]=0;
        if(!solved||!check_response(g,b,x))return 0;
        s->fallbacks++;s->columns++;return 1;
    }
    if(check_response(g,b,x)){s->columns++;return 1;}
    if(s->iparm[7]!=0||!s->ordinary_refinement)return 0;
    s->iparm[7]=s->ordinary_refinement;
    b[0]=0.;int refined=response_phase(s,g,33,b,x);b[0]=gauge_load;
    s->iparm[7]=0;
    if(!refined||!check_response(g,b,x))return 0;
    s->fallbacks++;s->columns++;return 1;
}
static void response_release(ResponseFactor *s,const SharedGraph *g){
    if(s->cg_columns || s->cg_failures)
        fprintf(stderr,"[contact pcg] columns=%d failures=%d iterations=%d\n",
                s->cg_columns,s->cg_failures,s->cg_iterations);
    if(s->initialized){
        double dummy=0.;response_phase(s,g,-1,&dummy,&dummy);
        fprintf(stderr,"[contact factor] factorizations=1 response_columns=%d refined=%d\n",s->columns,s->fallbacks);
    }
    if(s->amg){fprintf(stderr,"[contact amg] setup_s=%.3f\n",s->amg_seconds);gfs_var_amg_destroy(s->amg);}
    free(s->pinned);
}
