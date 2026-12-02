/* A bound on every ordered support pair in a spatial rectangle. The
 * ordinary exact check handles every pair the bound cannot certify. */
typedef struct {
    double xmin, xmax, ymin, ymax, minimum_weight;
    int first_child, second_child, head;
} SupportNode;

static int support_tree_build(SupportNode *nodes, int *count,
                              const GfsVarPressureState *state,
                              const int *head, const int *next, int nx,
                              int x0, int x1, int y0, int y1)
{
    int id=(*count)++;
    SupportNode *node=nodes+id;
    *node=(SupportNode){INFINITY,-INFINITY,INFINITY,-INFINITY,INFINITY,-1,-1,-1};
    if(x1-x0==1 && y1-y0==1){
        node->head=head[y0*nx+x0];
        for(int j=node->head;j>=0;j=next[j]){
            node->xmin=fmin(node->xmin,state[j].x[0]);
            node->xmax=fmax(node->xmax,state[j].x[0]);
            node->ymin=fmin(node->ymin,state[j].x[1]);
            node->ymax=fmax(node->ymax,state[j].x[1]);
            node->minimum_weight=fmin(node->minimum_weight,state[j].W);
        }
        return id;
    }
    if(x1-x0>=y1-y0){
        int mid=x0+(x1-x0)/2;
        node->first_child=support_tree_build(nodes,count,state,head,next,nx,x0,mid,y0,y1);
        node->second_child=support_tree_build(nodes,count,state,head,next,nx,mid,x1,y0,y1);
    }else{
        int mid=y0+(y1-y0)/2;
        node->first_child=support_tree_build(nodes,count,state,head,next,nx,x0,x1,y0,mid);
        node->second_child=support_tree_build(nodes,count,state,head,next,nx,x0,x1,mid,y1);
    }
    const SupportNode *left=nodes+node->first_child,*right=nodes+node->second_child;
    node->xmin=fmin(left->xmin,right->xmin);
    node->xmax=fmax(left->xmax,right->xmax);
    node->ymin=fmin(left->ymin,right->ymin);
    node->ymax=fmax(left->ymax,right->ymax);
    node->minimum_weight=fmin(left->minimum_weight,right->minimum_weight);
    return id;
}

static double support_interval_distance(double x,double low,double high,double period)
{
    if(x>=low && x<=high)return 0.;
    if(x<low)return period>0 ? fmin(low-x,x+(period-high)) : low-x;
    return period>0 ? fmin(x-high,(period-x)+low) : x-high;
}

static int support_tree_uncertain(const SupportNode *nodes,int id,
                                  const GfsVarPressureState *state,const int *next,
                                  int i,double lx,double ly,double ell,double bias,double pad)
{
    const SupportNode *node=nodes+id;
    const double eps=128*DBL_EPSILON;
    const double wi=state[i].W, x=state[i].x[0],y=state[i].x[1];
    if(wi<=node->minimum_weight)return 0;
    double dx=support_interval_distance(x,node->xmin,node->xmax,lx);
    double dy=support_interval_distance(y,node->ymin,node->ymax,ly);
    /* The infinity norm is a lower bound on Euclidean distance. All
       partners are also at least ell away, including in the query bin. */
    double distance=fmax(ell,fmax(dx,dy)-pad);
    if(wi-node->minimum_weight+bias<(1-eps)*ell*distance)return 0;
    if(node->first_child>=0)
        return support_tree_uncertain(nodes,node->first_child,state,next,i,lx,ly,ell,bias,pad) ||
               support_tree_uncertain(nodes,node->second_child,state,next,i,lx,ly,ell,bias,pad);
    for(int j=node->head;j>=0;j=next[j])if(i!=j && wi>state[j].W){
        dx=clearance_offset(state[j].x[0]-x,lx);
        dy=state[j].x[1]-y;
        if(ly>0)dy=clearance_offset(dy,ly);
        if(wi-state[j].W+bias>=(1-eps)*ell*(hypot(dx,dy)-pad))return 1;
    }
    return 0;
}
