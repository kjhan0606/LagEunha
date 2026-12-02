/* On a dependent row the time derivatives along the unique active path are
   fixed geometrically. Form the slack polynomial directly on that path so
   that a subtraction between projected fluid velocities cannot induce a
   fictitious pivot when several rows describe the same contact motion. */
static int dependent_slack(const LineRow *row,int m,int width,int first,
        const LineRow *test,double t,double *velocity,double *quadratic) {
    int n=width+1,parent[n],via[n],queue[n];
    int src=(test->sign>0?test->l:test->r)-first,dst=(test->sign>0?test->r:test->l)-first;
    for(int j=0;j<n;j++)parent[j]=-1;
    int count=1;parent[src]=src;queue[0]=src;
    for(int j=0;j<count&&parent[dst]<0;j++)for(int k=0;k<m;k++){
        if(!row[k].active)continue;
        int l=(row[k].sign>0?row[k].l:row[k].r)-first,r=(row[k].sign>0?row[k].r:row[k].l)-first;
        int u=queue[j],v=u==l?r:u==r?l:-1;
        if(v<0||parent[v]>=0)continue;
        via[v]=u==l?k+1:-(k+1);parent[v]=u;queue[count++]=v;
    }
    if(parent[dst]<0)return 0;
    const LineRow *p=test;
    long double s=0,c=0,ms=0,mc=0;
    int sg=1;
    for(int j=dst;;){
        long double d=p->edge.length+(long double)t*p->edge.speed,b=p->near.length+(long double)t*p->near.speed;
        long double s0=d*p->near.speed,s1=b*p->edge.speed,c0=(long double)p->edge.speed*p->near.speed;
        s+=sg*(s0+s1);c+=sg*c0;ms+=fabsl(s0)+fabsl(s1);mc+=fabsl(c0);
        if(j==src)break;
        int edge=via[j];sg=edge>0?-1:1;p=&row[abs(edge)-1];j=parent[j];
    }
    *velocity=fabsl(s)<=128*DBL_EPSILON*ms?0:(double)s;
    *quadratic=fabsl(c)<=128*DBL_EPSILON*mc?0:(double)c;
    return 1;
}