typedef struct {int i,j,sign;double *y;} ResponseColumn;
typedef struct ContactCache {
    int valid,count,capacity;
    SharedGraph graph;
    ResponseFactor factor;
    ResponseColumn *column;
} ContactCache;
static void probe_exact_batches(ContactCache *c){
    if(!getenv("LAG_CONTACT_BATCH_PROBE") || c->count<256 || !c->factor.initialized)return;
    const SharedGraph *g=&c->graph;
    const int n=g->n,columns=c->count;
    // Use the original diagonal and multiplication for the certificate.
    double *diag=malloc((size_t)n*sizeof(*diag));
    double *loads=malloc((size_t)32*n*sizeof(*loads));
    double *answers=malloc((size_t)32*n*sizeof(*answers));
    if(!diag || !loads || !answers)exit(78);
    for(int i=0;i<n;i++)diag[i]=g->mat[g->row[i]];
    SharedGraph matrix=*g;
    matrix.diag=diag;
    ResponseFactor *factor=&c->factor;
    factor->iparm[7]=0;
    const int batch_widths[]={1,4,8,16,32};
    for(int arm=0;arm<5;arm++){
        const int width=batch_widths[arm];
        double seconds=0.,check_seconds=0.;
        int passed=0;
        for(int from=0;from<columns;from+=width){
            const int count=columns-from<width?columns-from:width;
            memset(loads,0,(size_t)count*n*sizeof(*loads));
            for(int q=0;q<count;q++){
                const ResponseColumn row=c->column[from+q];
                double *b=loads+(size_t)q*n;
                if(row.i)b[row.i]=row.sign;
                if(row.j)b[row.j]=-row.sign;
            }
            const double start=omp_get_wtime();
            if(!response_phase_batch(factor,&matrix,33,count,loads,answers))exit(79);
            seconds+=omp_get_wtime()-start;
            const double check_start=omp_get_wtime();
            for(int q=0;q<count;q++){
                const ResponseColumn row=c->column[from+q];
                double *b=loads+(size_t)q*n;
                b[row.i]=row.sign;b[row.j]=-row.sign;
                passed+=check_response(factor,&matrix,b,answers+(size_t)q*n);
            }
            check_seconds+=omp_get_wtime()-check_start;
        }
        fprintf(stderr,"[RT exact batch probe] width=%d columns=%d pass=%d solve_s=%.9g verify_s=%.9g\n",
                width,columns,passed,seconds,check_seconds);
    }
    free(diag);free(loads);free(answers);
    exit(77);
}

static void contact_cache_reset(ContactCache *c){
    if(!c)return;
    probe_exact_batches(c);
    response_release(&c->factor,&c->graph);
    for(int k=0;k<c->count;k++)free(c->column[k].y);
    free(c->column);free(c->graph.row);free(c->graph.col);free(c->graph.mat);
    memset(c,0,sizeof(*c));
}
static void contact_cache_destroy(ContactCache *c){
    if(c){contact_cache_reset(c);free(c);}
}
static ContactCache *contact_cache_matrix(GfsVarPressureWorkspace *w,const SharedGraph *g){
    if(!w->contact_cache)w->contact_cache=calloc(1,sizeof(ContactCache));
    ContactCache *c=w->contact_cache;if(!c)return NULL;
    size_t rows=((size_t)g->n+1)*sizeof(int),cols=(size_t)g->nz*sizeof(int),vals=(size_t)g->nz*sizeof(double);
    if(c->valid && c->graph.n==g->n && c->graph.nz==g->nz &&
       !memcmp(c->graph.row,g->row,rows) && !memcmp(c->graph.col,g->col,cols) &&
       !memcmp(c->graph.mat,g->mat,vals))return c;
    contact_cache_reset(c);
    c->graph.n=g->n;c->graph.nz=g->nz;
    c->graph.row=malloc(rows);c->graph.col=malloc(cols);c->graph.mat=malloc(vals);
    if(!c->graph.row||!c->graph.col||!c->graph.mat)return NULL;
    memcpy(c->graph.row,g->row,rows);memcpy(c->graph.col,g->col,cols);memcpy(c->graph.mat,g->mat,vals);
    if(!w->ordering)w->ordering=malloc(g->n*sizeof(*w->ordering));
    if(!w->ordering)return NULL;
    c->factor.order=w->ordering;c->factor.order_ready=&w->ordering_ready;
    c->valid=1;return c;
}
static double *contact_cached_column(ContactCache *cache,SharedGraph *g,int i,int j,int sign,int *solves){
    for(int k=0;k<cache->count;k++){
        ResponseColumn col=cache->column[k];
        if(col.i==i&&col.j==j&&col.sign==sign)return col.y;
    }
    if(cache->count==cache->capacity){
        int cap=2*cache->capacity+8;
        void *ptr=realloc(cache->column,(size_t)cap*sizeof(*cache->column));if(!ptr)return NULL;
        cache->column=ptr;cache->capacity=cap;
    }
    double *load=calloc(g->n,sizeof(double)),*y=malloc((size_t)g->n*sizeof(double));
    if(!load||!y){free(load);free(y);return NULL;}
    load[i]=sign;load[j]=-sign;int ok=response_column(&cache->factor,g,load,y);
    free(load);if(!ok){free(y);return NULL;}
    cache->column[cache->count++]=(ResponseColumn){i,j,sign,y};(*solves)++;return y;
}
