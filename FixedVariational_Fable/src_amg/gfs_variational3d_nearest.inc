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
    /* Sites are handled in consecutive chunks, each with its own tie buffer, so that the threads share the
     * work evenly when the generators are clustered; the list is assembled in site order as before. */
    const int chunk=512,nch=(n+chunk-1)/chunk;
    Var3Ties *ct=calloc((size_t)(nch>0?nch:1),sizeof(*ct));
    if(!ct)abort();
#pragma omp parallel for schedule(dynamic,1) shared(bad)
    for(int c=0;c<nch;c++){
        Var3Ties *ties=ct+c;const int start=c*chunk,end=start+chunk<n?start+chunk:n;
        for(int i=start;i<end;i++){
            size_t first=ties->n;double d;
            if(!v3_find_nearest(s,i,ties,&d)||!isfinite(u[i].W) || ties->n-first>INT_MAX){
#pragma omp atomic write
                bad=1;
                w->near_row[i]=0;
                continue;
            }
            w->cap[i]=.9*d*d;s->w2[i]=b->converting?u[i].fraction*w->cap[i]:u[i].W;
            w->near_row[i]=(int)(ties->n-first);
        }
    }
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
#pragma omp parallel for schedule(dynamic,8)
    for(int c=0;c<nch;c++){
        if(!bad && ct[c].n)memcpy(w->near+w->near_row[c*chunk],ct[c].list,ct[c].n*sizeof(*ct[c].list));
        free(ct[c].list);
    }
    free(ct);
    return !bad;
}
