/* Exact box-constrained path Laplacian. Remove the unconstrained current;
 * the remaining energy is the sum of squared slopes in cumulative resistance.
 * Between contacted bounds its minimizer is a straight line. */
static int path_obstacle(SharedGraph *g,GfsVarPressureAudit *a,int *count){
    const int n=g->n;
    long double *mem=calloc(6*(size_t)n,sizeof(*mem));if(!mem)return 0;
    long double *R=mem,*free_rate=R+n,*lo=free_rate+n,*hi=lo+n,*y=hi+n,*slope=y+n;
    long double flux=0,mean=0,maxlo=-INFINITY,minhi=INFINITY;
    int left_lo=-1,left_hi=-1,start=-1,start_upper=0;
    for(int i=0;i<n;i++){
        if(i){long double resistance=1.L/conductance(g,i-1);
            flux+=g->drive[i-1];R[i]=R[i-1]+resistance;
            free_rate[i]=free_rate[i-1]-flux*resistance;}
        mean+=free_rate[i]/n;
        lo[i]=(long double)g->lower[i]-free_rate[i];hi[i]=(long double)g->upper[i]-free_rate[i];
        if(start<0){
            if(lo[i]>minhi){start=left_hi;start_upper=1;}
            else if(hi[i]<maxlo)start=left_lo;
            else{
                if(lo[i]>maxlo){maxlo=lo[i];left_lo=i;}
                if(hi[i]<minhi){minhi=hi[i];left_hi=i;}
            }
        }
    }
    if(start<0){
        long double origin=fmaxl(maxlo,fminl(-mean,minhi));
        for(int i=0;i<n;i++)y[i]=origin;
    }else{
        long double v=start_upper?minhi:maxlo;
        for(int i=0;i<=start;i++)y[i]=v;
        while(start<n-1){
            long double low=-INFINITY,high=INFINITY;int l=-1,u=-1,stop=n-1;
            long double chosen=0;
            for(int j=start+1;j<n;j++){
                long double distance=R[j]-R[start];
                long double lower=(lo[j]-v)/distance,upper=(hi[j]-v)/distance;
                if(lower>high){stop=u;chosen=high;break;}
                if(upper<low){stop=l;chosen=low;break;}
                if(lower>=low){low=lower;l=j;}
                if(upper<=high){high=upper;u=j;}
                if(j==n-1){
                    if(low>0){stop=l;chosen=low;}
                    else if(high<0){stop=u;chosen=high;}
                }
            }
            if(stop<=start||!isfinite(chosen)){free(mem);return 0;}
            for(int j=start+1;j<=stop;j++){
                slope[j-1]=chosen;
                y[j]=v+chosen*(R[j]-R[start]);
            }
            if(chosen!=0){y[stop]=stop==u&&chosen==high?hi[stop]:lo[stop];}
            start=stop;v=y[stop];
        }
    }
    int active=0;
    for(int i=0;i<n;i++){
        const double reaction=(double)((i<n-1?slope[i]:0.L)-(i?slope[i-1]:0.L));
        double rate=(double)(free_rate[i]+y[i]);
        if(reaction>0){rate=g->upper[i];g->fixed[i]=1;active++;}
        if(reaction<0){rate=g->lower[i];g->fixed[i]=-1;active++;}
        g->rate[i]=fmin(g->upper[i],fmax(g->lower[i],rate));g->lambda[i]=reaction;
        if(!isfinite(g->rate[i])||!isfinite(reaction)){free(mem);return 0;}
    }
    /* Certify the returned rates, the local signed reactions and primal bounds.
     * Use the true face currents; allow roundoff from representing a common origin. */
    shared_L(g,g->rate,g->rhs);
    double maxerr=0,scale=0;
    for(int i=0;i<n;i++){
        maxerr=fmax(maxerr,fabs(g->drive[i]-g->rhs[i]-g->lambda[i]));
        scale=fmax(scale,fabs(g->drive[i])+g->diag[i]*fabs(g->rate[i])+fabs(g->lambda[i]));
    }
    a->active=active;(*count)++;free(mem);
    if(maxerr>2e-11*fmax(scale,1e-30)){
        fprintf(stderr,"[path KKT] residual=%g scale=%g\n",maxerr,scale);return 0;
    }
    return 1;
}
