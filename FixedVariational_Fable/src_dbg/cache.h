typedef struct {int i,j,sign;double *y;} ResponseColumn;
typedef struct ContactCache {
    int valid,count,capacity;
    SharedGraph graph;
    ResponseFactor factor;
    ResponseColumn *column;
} ContactCache;
static void contact_cache_reset(ContactCache *c){
    if(!c)return;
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
