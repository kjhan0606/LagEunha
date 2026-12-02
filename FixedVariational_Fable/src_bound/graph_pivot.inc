/* A constraint depends on other active weight differences precisely when
 * its two vertices are already connected. Moving its dual upward preserves
 * the primal pressure load until a multiplier on the path reaches zero. */
static int independent_contact(OwnershipSet *set,const SharedGraph *g,int edge,int sign,double elapsed,int seed){
    SharedEdge face=cut_edge(set,g,edge);
    int source=sign>0?face.i:face.j,target=sign>0?face.j:face.i;
    int *nodes=malloc((2+(size_t)set->count)*sizeof(int));
    int *parent=malloc(g->n*sizeof(int)),*code=malloc(g->n*sizeof(int));
    if(!nodes||!parent||!code){free(nodes);free(parent);free(code);return -1;}
    memset(parent,-1,g->n*sizeof(int));nodes[0]=source;parent[source]=source;
    int length=1;
    for(int q=0;q<length&&parent[target]<0;q++){
        int curr=nodes[q];
        for(int p=0;p<set->count;p++){
            OwnershipContact *row=set->entries+p;if(!row->active)continue;
            SharedEdge e=cut_edge(set,g,row->edge);
            int head=row->sign>0?e.j:e.i,tail=row->sign>0?e.i:e.j;
            int other=curr==tail?head:curr==head?tail:-1;
            if(other<0||parent[other]>=0)continue;
            nodes[length++]=other;parent[other]=curr;code[other]=curr==tail?p+1:-(p+1);
        }
    }
    int outcome=1;
    if(parent[target]>=0){
        if(seed){outcome=0;goto done;}
        double minimum=HUGE_VAL,slope=HUGE_VAL;int drop=-1;
        for(int v=target;v!=source;v=parent[v]){
            int k=code[v]-1;if(k<0)continue;
            OwnershipContact *row=set->entries+k;
            double value=row->lambda+elapsed*row->slope;
            if(value<minimum||(value==minimum&&row->slope<slope)){
                drop=k;minimum=value;slope=row->slope;
            }
        }
        if(drop<0){outcome=-1;goto done;}
        set->entries[drop].active=0;set->active_edge[set->entries[drop].edge]=0;
        set->pivots++;
    }
done:
    free(nodes);free(parent);free(code);return outcome;
}
