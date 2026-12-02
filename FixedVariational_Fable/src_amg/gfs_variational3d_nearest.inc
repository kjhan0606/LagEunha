/* Nearest generators depend only on their positions. Search the periodic
 * link cells before building the single weighted power mesh at this stage. */
typedef struct {Var3Neighbor *list;size_t n,cap;} Var3Ties;

static int v3_find_nearest(const g3sim *s,int i,Var3Ties *ties,double *nearest){
    double x[3]={s->x[i],s->y[i],s->z[i]};
    int cell[3],last=1;
    double coord_scale=0;
    for(int k=0;k<3;k++){
        cell[k]=(int)floor((x[k]-s->lo[k])/s->cw[k]);
        if(cell[k]<0)cell[k]=0;
        if(cell[k]>=s->nc[k])cell[k]=s->nc[k]-1;
        if(s->nc[k]>last)last=s->nc[k];
        coord_scale=fmax(coord_scale,fabs(x[k])+s->L[k]);
    }
    double best=INFINITY,outer2=INFINITY;
    size_t first=ties->n;
    for(int r=0;r<=last+1;r++){
        for(int dz=-r;dz<=r;dz++)for(int dy=-r;dy<=r;dy++)for(int dx=-r;dx<=r;dx++){
            if(r && abs(dx)!=r && abs(dy)!=r && abs(dz)!=r)continue;
            int c[3]={cell[0]+dx,cell[1]+dy,cell[2]+dz};double shift[3];
            for(int k=0;k<3;k++){
                int turn=c[k]>=0?c[k]/s->nc[k]:-((-c[k]+s->nc[k]-1)/s->nc[k]);
                c[k]-=turn*s->nc[k];shift[k]=turn*s->L[k];
            }
            int bin=(c[2]*s->nc[1]+c[1])*s->nc[0]+c[0];
            for(int j=s->head[bin];j>=0;j=s->next[j]){
                if(j==i && !shift[0] && !shift[1] && !shift[2])continue;
                double rel[3]={(s->x[j]+shift[0])-x[0],(s->y[j]+shift[1])-x[1],
                               (s->z[j]+shift[2])-x[2]};
                double d2=v3_dot(rel,rel);
                if(d2>outer2)continue;
                double d=sqrt(d2);
                if(!(d>0&&isfinite(d)))return 0;
                if(d<best){
                    if(best-d>16*DBL_EPSILON*d)ties->n=first;
                    best=d;
                    /* Loose prefilter only. Membership below uses the original distance test. */
                    outer2=d2*(1+40*DBL_EPSILON);
                }
                if(d-best>16*DBL_EPSILON*best)continue;
                if(ties->n==ties->cap){
                    ties->cap=2*ties->cap+128;
                    ties->list=realloc(ties->list,ties->cap*sizeof(*ties->list));
                    if(!ties->list)abort();
                }
                Var3Neighbor *e=ties->list+ties->n++;
                e->j=j;memcpy(e->grad,rel,sizeof(rel));
            }
        }
        /* Every unvisited bin is at least r*min(bin width) away.
         * Include a roundoff allowance for building translated coordinates. */
        if(r*s->cwmin<=best*(1+16*DBL_EPSILON)+32*DBL_EPSILON*coord_scale)continue;
        size_t out=first;
        for(size_t k=first;k<ties->n;k++){
            Var3Neighbor e=ties->list[k];
            if(fabs(m3_norm(e.grad)-best)>16*DBL_EPSILON*best)continue;
            for(int axis=0;axis<3;axis++)e.grad[axis]*=1.8;
            ties->list[out++]=e;
        }
        ties->n=out;*nearest=best;
        return out>first;
    }
    return 0;
}

static int v3_set_weights(g3sim *s,Var3 *b,const GfsVarPressureState *u){
    GfsVarPressureWorkspace *w=&b->w;
    int n=w->c.n,bad=0;
    /* Each thread owns a consecutive range of sites and one tie buffer. */
#pragma omp parallel shared(bad)
    {
        int tid=0,nt=1;
#ifdef _OPENMP
        tid=omp_get_thread_num();nt=omp_get_num_threads();
#endif
        int start=(int)((long long)n*tid/nt),end=(int)((long long)n*(tid+1)/nt);
        Var3Ties ties={0};
        for(int i=start;i<end;i++){
            size_t first=ties.n;double d;
            if(!v3_find_nearest(s,i,&ties,&d)||!isfinite(u[i].W) || ties.n-first>INT_MAX){
#pragma omp atomic write
                bad=1;
                w->near_row[i]=0;
                continue;
            }
            w->cap[i]=.9*d*d;s->w2[i]=b->converting?u[i].fraction*w->cap[i]:u[i].W;
            w->near_row[i]=(int)(ties.n-first);
        }
#pragma omp barrier
#pragma omp single
        {
            size_t sum=0;
            for(int i=0;i<n;i++){
                int cnt=w->near_row[i];
                if(sum+(size_t)cnt>INT_MAX){bad=1;break;}
                w->near_row[i]=(int)sum;sum+=cnt;
            }
            w->near_row[n]=(int)sum;
            if(!bad && sum>b->space_near){
                b->space_near=sum+sum/8+1;
                w->near=realloc(w->near,b->space_near*sizeof(*w->near));
                if(!w->near)abort();
            }
        }
        if(!bad && ties.n)memcpy(w->near+w->near_row[start],ties.list,ties.n*sizeof(*ties.list));
        free(ties.list);
    }
    return !bad;
}
