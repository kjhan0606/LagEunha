#include <float.h>
/* Solve the same pinned or constrained SPD system assembled for PARDISO.
 * Verify the residual against the actual matrix before accepting either
 * column. The direct path can overwrite both columns on any failure. */
#ifdef GFS_VAR_AMG
extern void *gfs_var_amg_create(int,const int *,const int *,const double *);
extern int gfs_var_amg_apply(void *,int,const double *,double *);
extern void gfs_var_amg_destroy(void *);
#endif
static int shared_pcg_initial(SharedGraph *g,int columns,int *iterations,double *worst,int use_guess)
{
    const int n=g->n;
    double *storage=malloc(4*(size_t)n*sizeof(double));
    if(!storage)return 0;
    double *r=storage,*z=r+n,*p=z+n,*ap=p+n;
    sparse_matrix_t a=NULL;
    struct matrix_descr descriptor={SPARSE_MATRIX_TYPE_SYMMETRIC,
                                    SPARSE_FILL_MODE_UPPER,SPARSE_DIAG_NON_UNIT};
    int ok=mkl_sparse_d_create_csr(&a,SPARSE_INDEX_BASE_ZERO,n,n,g->row,
                                   g->row+1,g->col,g->work)==SPARSE_STATUS_SUCCESS;
    if(ok){
        mkl_sparse_set_mv_hint(a,SPARSE_OPERATION_NON_TRANSPOSE,descriptor,128);
        ok=mkl_sparse_optimize(a)==SPARSE_STATUS_SUCCESS;
    }
    #ifdef GFS_VAR_GPU_PCG
    const char *gpu=getenv("LAG_VAR_GRAPH_CUDA");
    if(ok && gpu && !strcmp(gpu,"1")){
        int verified=gfs_var_graph_cuda_solve(&g->cuda_rows,n,g->row,g->col,g->work,
                                              g->diag,g->rhs,g->sol,columns,use_guess,iterations);
        for(int col=0;verified && col<columns;++col){
            const double *b=g->rhs+(size_t)n*col;
            const double *x=g->sol+(size_t)n*col;
            memcpy(r,b,(size_t)n*sizeof(*r));
            verified=mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,-1,a,descriptor,x,1,r)==SPARSE_STATUS_SUCCESS;
            double norm_b=cblas_dnrm2(n,b,1),norm_r=cblas_dnrm2(n,r,1);
            verified=verified && isfinite(norm_r) && norm_r<=5e-14*norm_b;
            if(verified && norm_b>0)*worst=fmax(*worst,norm_r/norm_b);
        }
        if(verified){
            ++g->cuda_success;
            mkl_sparse_destroy(a);free(storage);return 1;
        }
        ++g->cuda_rejected;
        use_guess=0;
    }
    #endif
    #ifdef GFS_VAR_AMG
    const char *setting=getenv("LAG_VAR_GRAPH_AMG");
    const int use_amg=setting && !strcmp(setting,"1");
    void *hierarchy=NULL;
    /* LAG_VAR_GRAPH_AMG_REUSE=1: keep the hierarchy between solves. A preconditioner built for an
     * earlier matrix of the same size is still symmetric positive definite, and every solution is
     * verified with the true residual of the current matrix. It is rebuilt when the iteration count
     * exceeds 1.5 x the count of its first use, or when a solve with it does not converge. */
    static void *amg_kept=NULL;static int amg_kept_n=0,amg_kept_base=0,amg_reuse=-1;
    if(amg_reuse<0){const char*e=getenv("LAG_VAR_GRAPH_AMG_REUSE");amg_reuse=e&&!strcmp(e,"1");}
    int amg_reused=0;const int amg_it0=*iterations;
    if(ok && use_amg){
        if(amg_reuse && amg_kept && amg_kept_n==n){hierarchy=amg_kept;amg_reused=1;}
        else{
            if(amg_kept){gfs_var_amg_destroy(amg_kept);amg_kept=NULL;}
            hierarchy=gfs_var_amg_create(n,g->row,g->col,g->work);
            ok=hierarchy!=NULL;
        }
    }
    amg_again:;
    #endif
    double pcg_dmax=0;for(int i=0;i<n;++i)if(g->diag[i]>pcg_dmax)pcg_dmax=g->diag[i];
    for(int col=0;ok && col<columns;++col){
        double *x=g->sol+(size_t)n*col;
        const double *b=g->rhs+(size_t)n*col;
        const double norm_b=cblas_dnrm2(n,b,1);
        if(norm_b==0){memset(x,0,(size_t)n*sizeof(*x));continue;}
        memcpy(r,b,(size_t)n*sizeof(*r));
        if(use_guess){
            if(mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,-1,a,descriptor,x,1,r)!=SPARSE_STATUS_SUCCESS){
                ok=0;break;
            }
            double relative=cblas_dnrm2(n,r,1)/norm_b;
            if(relative<=5e-14){*worst=fmax(*worst,relative);continue;}
            if(!(relative<1.)){
                memset(x,0,(size_t)n*sizeof(*x));
                memcpy(r,b,(size_t)n*sizeof(*r));
            }
        }else memset(x,0,(size_t)n*sizeof(*x));
        double previous=0;
        int restart_direction=1,converged=0;
        int pcg_restarts=0;double pcg_best=HUGE_VAL,pcg_last=0;
        for(int it=0;it<1024;++it){
            #ifdef GFS_VAR_AMG
            if(use_amg){
                if(!gfs_var_amg_apply(hierarchy,n,r,z))break;
            }else
            #endif
            {
                #pragma omp parallel for schedule(static)
                for(int i=0;i<n;++i)z[i]=r[i]/g->diag[i];
            }
            double rz=cblas_ddot(n,r,1,z,1);
            if(!(rz>0 && isfinite(rz)))break;
            if(restart_direction){
                memcpy(p,z,(size_t)n*sizeof(*p));
                restart_direction=0;
            }else{
                double beta=rz/previous;
                #pragma omp parallel for schedule(static)
                for(int i=0;i<n;++i)p[i]=z[i]+beta*p[i];
            }
            if(mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,1,a,descriptor,p,0,ap)!=SPARSE_STATUS_SUCCESS)break;
            double denom=cblas_ddot(n,p,1,ap,1);
            if(!(denom>0 && isfinite(denom)))break;
            double alpha=rz/denom;
            cblas_daxpy(n,alpha,p,1,x,1);
            cblas_daxpy(n,-alpha,ap,1,r,1);
            ++*iterations;
            previous=rz;
            if(cblas_dnrm2(n,r,1)>2e-14*norm_b)continue;
            memcpy(r,b,(size_t)n*sizeof(*r));
            if(mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE,-1,a,descriptor,x,1,r)!=SPARSE_STATUS_SUCCESS)break;
            double relative=cblas_dnrm2(n,r,1)/norm_b;
            /* Rounding floor of the true residual: eps*(|A||x|+|b|), |A|<=2 max diag
             * (normwise backward error <= eps). No solver can do better. */
            if(relative<=5e-14 || relative*norm_b<=DBL_EPSILON*(2*pcg_dmax*cblas_dnrm2(n,x,1)+norm_b)){
                *worst=fmax(*worst,relative);
                converged=1;
                break;
            }
            restart_direction=1;++pcg_restarts;pcg_last=relative;if(relative<pcg_best)pcg_best=relative;
        }
        if(!converged&&getenv("LAG_VAR_GRAPH_PCG_DIAG")){
            double sb=0,dmax=0,dmin=HUGE_VAL;for(int i=0;i<n;++i){sb+=b[i];if(g->diag[i]>dmax)dmax=g->diag[i];if(g->diag[i]<dmin)dmin=g->diag[i];}
            fprintf(stderr,"[pcg diag] col=%d restarts=%d best_rel=%.3e last_rel=%.3e recursive_rel=%.3e |b|=%.3e |x|=%.3e sum(b)/|b|=%.3e diag max/min=%.3e/%.3e eps*dmax*|x|/|b|=%.3e\n",
                    col,pcg_restarts,pcg_best,pcg_last,cblas_dnrm2(n,r,1)/norm_b,norm_b,cblas_dnrm2(n,x,1),sb/norm_b,dmax,dmin,2.2e-16*dmax*cblas_dnrm2(n,x,1)/norm_b);
        }
        ok=converged;
    }
    #ifdef GFS_VAR_AMG
    if(use_amg && hierarchy){
        const int per=(*iterations-amg_it0)/(columns>0?columns:1);
        if(amg_reused && !ok){
            /* stale preconditioner: rebuild for this matrix and solve again */
            gfs_var_amg_destroy(hierarchy);amg_kept=NULL;amg_reused=0;
            hierarchy=gfs_var_amg_create(n,g->row,g->col,g->work);
            if(hierarchy){ok=1;goto amg_again;}
        }
        if(amg_reuse && ok && hierarchy){
            if(!amg_reused){amg_kept=hierarchy;amg_kept_n=n;amg_kept_base=per;}
            else if(per>1.5*amg_kept_base+4){gfs_var_amg_destroy(hierarchy);amg_kept=NULL;}
        }else if(hierarchy){gfs_var_amg_destroy(hierarchy);if(hierarchy==amg_kept)amg_kept=NULL;}
    }
    #endif
    if(a)mkl_sparse_destroy(a);
    free(storage);
    return ok;
}

/* Archived operators use the original, zero-initialized PCG entry point. */
static int shared_pcg_columns(SharedGraph *g,int columns,int *iterations,double *worst){
    return shared_pcg_initial(g,columns,iterations,worst,0);
}
