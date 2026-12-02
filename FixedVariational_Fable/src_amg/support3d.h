/* Candidate search examines every pair that can reach the support bound.
 * Whole bins are skipped only with a proven bound on their minimum weight. */
static int register_support(GfsVarPressureWorkspace *w,int i,int j,int k){
    for(int e=0;e<w->cut_count;e++){
        int *cut=w->support_cuts[e];
        if(cut[0]==i && cut[1]==j && cut[2]==k)return 1;
    }
    if(w->cut_count==w->cut_capacity){
        int n=2*w->cut_capacity+8;
        void *q=realloc(w->support_cuts,(size_t)n*sizeof(*w->support_cuts));
        if(!q)return 0;
        w->support_cuts=q;w->cut_capacity=n;
    }
    int *c=w->support_cuts[w->cut_count++];c[0]=i;c[1]=j;c[2]=k;
    return 1;
}
static int v3_support(g3sim *s,Var3 *b){
    GfsVarPressureWorkspace *w=&b->w;
    int bins=s->nc[0]*s->nc[1]*s->nc[2],ok=1;
    double *lower=malloc((size_t)bins*sizeof(*lower));
    if(!lower)return 0;
    /* GFS_VAR_OWNERSHIP_SCALE (three_site.h, included later): a pair can reach the bound only if
     * dw >= kappa*ell*d >= kappa*ell^2, so the screens use the same kappa as the bound itself. */
    static double support_scale=-1;if(support_scale<0){const char*e=getenv("GFS_VAR_OWNERSHIP_SCALE");support_scale=e?atof(e):1;if(!(support_scale>=1))support_scale=1;}
    double global=INFINITY;
    for(int k=0;k<bins;k++){
        double m=INFINITY;
        for(int j=s->head[k];j>=0;j=s->next[j])m=fmin(m,s->w2[j]);
        lower[k]=m;global=fmin(global,m);
    }
    for(int i=0;i<w->c.n;i++){
        const double wi=s->w2[i],ell=sqrt(w->cap[i]/.9),guard=128*DBL_EPSILON*(fabs(wi)+fabs(global)+ell*ell);
        if(wi-global+guard<support_scale*ell*ell)continue;
        const double x[3]={s->x[i],s->y[i],s->z[i]},radius=(wi-global+guard)/(support_scale*ell);
        int start[3],len[3];
        for(int a=0;a<3;a++){
            int center=(int)floor((x[a]-s->lo[a])/s->cw[a]);
            int extent=(int)ceil(fmin(radius/s->cw[a],s->nc[a]));
            len[a]=2*extent+1<s->nc[a]?2*extent+1:s->nc[a];
            start[a]=center-extent;
        }
        for(int k=0;k<len[2];k++)for(int y=0;y<len[1];y++)for(int xbin=0;xbin<len[0];xbin++){
            int ax=(start[0]+xbin+2*s->nc[0])%s->nc[0];
            int ay=(start[1]+y+2*s->nc[1])%s->nc[1];
            int az=(start[2]+k+2*s->nc[2])%s->nc[2];
            int cell=(az*s->nc[1]+ay)*s->nc[0]+ax;
            if(wi-lower[cell]+guard<support_scale*ell*ell)continue;
            for(int j=s->head[cell];j>=0;j=s->next[j]){
                if(i==j||wi<=s->w2[j])continue;
                double d[3]={s->x[j]-x[0],s->y[j]-x[1],s->z[j]-x[2]};
                for(int a=0;a<3;a++)d[a]-=s->L[a]*nearbyint(d[a]/s->L[a]);
                double bound=support_scale*ell*sqrt(v3_dot(d,d)),dw=wi-s->w2[j];
                double tol=64*DBL_EPSILON*(bound+fabs(wi)+fabs(s->w2[j]));
                if(dw<bound-tol)continue;
                for(int q=w->near_row[i];q<w->near_row[i+1];q++){
                    if(!register_support(w,i,j,w->near[q].j)){free(lower);return 0;}
                }
                if(dw>bound+tol)ok=0;
            }
        }
    }
    free(lower);return ok;
}
