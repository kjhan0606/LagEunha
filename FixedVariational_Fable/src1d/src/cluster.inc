/* Exact contact on a connected interval of 1D face-current unknowns. Rows
   occupy [l,r) with one common sign; disconnected intervals never couple. */
typedef struct {
    int l,r,sign,active,tied;
    SupportBond edge,near,other;
    double lambda,slope;
} LineRow;
static int remember_cut(GfsVarPressureWorkspace *w,int i,int j);
static void bind_row(const GfsVarPressureWorkspace*w,const GfsVarPressureState*o,const GfsVarPressureState*s,
                     LineRow*p,double t,double *stop){
    int owner=p->sign>0?p->l:p->r;
    p->edge=(SupportBond){p->l,p->r,0,o[p->r].x[0]-o[p->l].x[0],s[p->r].v[0]-s[p->l].v[0]};
    SupportBond a=support_bond(&w->c,o,s,owner-1),b=support_bond(&w->c,o,s,owner);
    if(a.wall&&gfs_fv_boundary_type(w->c.bc[0],a.wall>0)!=GFS_FV_REFLECT)a.length=HUGE_VAL;
    if(b.wall&&gfs_fv_boundary_type(w->c.bc[0],b.wall>0)!=GFS_FV_REFLECT)b.length=HUGE_VAL;
    double ds=a.speed-b.speed,d0=a.length-b.length;
    if(isfinite(d0)&&ds!=0){
        double switch_at=-d0/ds;
        if(switch_at>t && switch_at<*stop)*stop=switch_at;
    }
    /* If t equals the computed crossing, use the side immediately afterward. */
    double offset=d0+t*ds;
    if(ds!=0 && t==-d0/ds)offset=0;
    int first=offset<0||(offset==0&&ds<=0);
    p->near=first?a:b;p->other=first?b:a;p->tied=(offset==0&&ds==0);
}
static double line_overlap(const LineRow*a,const LineRow*b,const double*inv){
    int begin=a->l>b->l?a->l:b->l,end=a->r<b->r?a->r:b->r;double total=0;
    for(int j=begin;j<end;j++)total+=inv[j];
    return a->sign*b->sign*total;
}
static int line_basis(LineRow *rows,int count,int enter,int n,double dt){
    int source=rows[enter].sign>0?rows[enter].l:rows[enter].r;
    int target=rows[enter].sign>0?rows[enter].r:rows[enter].l;
    int parent[n],via[n],queue[n],end=1;
    for(int k=0;k<n;k++)parent[k]=-1;parent[source]=source;queue[0]=source;
    for(int a=0;a<end&&parent[target]<0;a++)for(int k=0;k<count;k++){
        LineRow*p=rows+k;if(!p->active)continue;
        int left=p->sign>0?p->l:p->r,right=p->sign>0?p->r:p->l;
        int j=queue[a],nb=j==left?right:j==right?left:-1;
        if(nb<0||parent[nb]>=0)continue;
        via[nb]=j==left?k+1:-(k+1);parent[nb]=j;queue[end++]=nb;
    }
    if(parent[target]>=0){
        int release=-1;double least=HUGE_VAL;
        for(int j=target;j!=source;j=parent[j]){
            int k=via[j]-1;if(k<0)continue;
            double m=rows[k].lambda+dt*rows[k].slope;
            if(m<least){least=m;release=k;}
        }
        if(release<0)return 0;
        rows[release].active=0;
    }
    rows[enter].active=1;return 1;
}
#include "dependent.inc"
static int line_cluster(GfsVarPressureWorkspace*w,const GfsVarPressureState *o,const GfsVarPressureState*s,
                        GfsVarPressureRate*r,int first,int last,double h,const double*q,const double*inv,
                        double*mean,double*square,const unsigned char *keep,const double*kinetic){
    int width=last-first,capacity=2*width+w->cut_count,m=0;
    LineRow *row=calloc(capacity,sizeof(*row));int *chosen=malloc(capacity*sizeof(int));
    double *storage=calloc(2*(size_t)width,sizeof(double));
    double *matrix=malloc((size_t)(width+1)*(width+1)*sizeof(double)),*rhs=malloc(2*(width+1)*sizeof(double));
    int ok=0,cause=0;double debug_t=0;int debug_row=-1;
    if(!row||!chosen||!storage||!matrix||!rhs)goto done;
    double *z=storage,*a=z+width;
    for(int e=first;e<last;e++){
        w->end_drop[e]=(long double)o[e].W-o[e+1].W;w->end_side[e]=0;
        for(int sign=-1;sign<=1;sign+=2)row[m++]=(LineRow){.l=e,.r=e+1,.sign=sign};
    }
    for(int k=0;k<w->cut_count;k++){
        if(!keep[k])continue;
        int i=w->line_cuts[k][0],j=w->line_cuts[k][1];int l=i<j?i:j,u=i<j?j:i;
        if(l>=first&&u<=last)row[m++]=(LineRow){.l=l,.r=u,.sign=i<j?1:-1};
    }
    double t=0;int events=0;
    for(;;){
        debug_t=t;double stop=h;int nactive=0;
        for(int k=0;k<m;k++){
            bind_row(w,o,s,row+k,t,&stop);
            if(row[k].active)chosen[nactive++]=k;
        }
        for(int i=0;i<width;i++){z[i]=q[first+i];a[i]=0;}
        if(nactive){
            if(nactive>width){cause=1;goto done;}
            for(int l=0;l<nactive;l++){
                LineRow*p=row+chosen[l];double rate=0;
                for(int e=p->l;e<p->r;e++)rate+=q[e];
                double d=p->edge.length+t*p->edge.speed,b=p->near.length+t*p->near.speed;
                rhs[l]=p->sign*rate-(p->edge.speed*b+d*p->near.speed);
                rhs[nactive+l]=-2*p->edge.speed*p->near.speed;
                for(int k=0;k<nactive;k++)matrix[l+k*nactive]=line_overlap(p,row+chosen[k],inv);
            }
            if(LAPACKE_dposv(LAPACK_COL_MAJOR,'L',nactive,2,matrix,nactive,rhs,nactive)){cause=2;goto done;}
            int remove=-1;
            for(int l=0;l<nactive;l++){
                LineRow*p=row+chosen[l];p->lambda=rhs[l];p->slope=rhs[nactive+l];
                if(p->lambda<0||(p->lambda==0&&p->slope<0)){remove=chosen[l];break;}
                for(int e=p->l;e<p->r;e++){
                    z[e-first]-=p->sign*inv[e]*p->lambda;
                    a[e-first]-=p->sign*inv[e]*p->slope;
                }
            }
            if(remove>=0){row[remove].active=0;if(++events>8*(m+1)){cause=3;goto done;}continue;}
        }
        double enter=HUGE_VAL,release=HUGE_VAL;int eid=-1,rid=-1;
        for(int k=0;k<m;k++){
            LineRow*p=row+k;
            if(p->active){
                if(p->slope<0 && -p->lambda/p->slope<release){release=-p->lambda/p->slope;rid=k;}
                continue;
            }
            long double drop=0;double rate=0,acc=0,mag=0;
            for(int e=p->l;e<p->r;e++){drop+=w->end_drop[e];rate+=z[e-first];acc+=a[e-first];mag+=fabs(z[e-first]);}
            double d=p->edge.length+t*p->edge.speed,b=p->near.length+t*p->near.speed;
            if(!(d>0&&b>0)){cause=4;goto done;}
            double deriv=p->edge.speed*b+d*p->near.speed;
            double tol=128*DBL_EPSILON*(d*b+fabs(o[p->l].W)+fabs(o[p->r].W));
            double slack=(double)((long double)d*b-p->sign*drop);
            double vel=deriv-p->sign*rate,curvature=p->edge.speed*p->near.speed-.5*p->sign*acc;
            double dtol=128*DBL_EPSILON*(mag+fabs(deriv));
            double hit=gfs_contact_crossing_time(slack,vel,h?curvature:0,tol,dtol);
            if(nactive && hit>=0 && hit<=stop-t && dependent_slack(row,m,width,first,p,t,&vel,&curvature))
                hit=gfs_contact_crossing_time(slack,vel,h?curvature:0,tol,0);
            if(hit<0){cause=5;debug_row=k;goto done;}
            if(hit<enter){enter=hit;eid=k;}
        }
        double dt=fmin(stop-t,fmin(enter,release)),weight=h?dt/h:1.;
        int on=enter<=dt&&(h==0||t+dt<h),off=release<=dt&&(h==0||t+dt<h);
        if(dt>0||(h==0&&!on&&!off)){
            for(int e=first;e<last;e++){
                double mid=z[e-first]+.5*dt*a[e-first],change=dt*a[e-first];
                w->end_drop[e]+=(long double)dt*mid;mean[e]+=weight*mid;square[e]+=weight*((mid-kinetic[e])*(mid-kinetic[e])+change*change/12.);
            }
            for(int l=0;l<nactive;l++){
                LineRow*p=row+chosen[l];double tm=t+.5*dt,lambda=p->lambda+.5*dt*p->slope,cov=dt*dt*p->slope/12.;
                double edge_imp=weight*(lambda*(p->near.length+tm*p->near.speed)+cov*p->near.speed);
                double near_imp=weight*(lambda*(p->edge.length+tm*p->edge.speed)+cov*p->edge.speed);
                support_force(r,p->edge,edge_imp);
                support_force(r,p->near,p->tied?.5*near_imp:near_imp);
                if(p->tied)support_force(r,p->other,.5*near_imp);
                w->touched_cell[p->l]=w->touched_cell[p->r]=1;w->contact_events++;
            }
        }
        t+=dt;
        if(!on&&!off&&t>=h){
            for(int k=0;k<m;k++)if(row[k].active){
                int l=row[k].l,u=row[k].r;
                store_line_endpoint(w,row[k].sign>0?l:u,row[k].sign>0?u:l);
            }
            ok=1;break;
        }
        if(++events>8*(m+1)){cause=6;goto done;}
        if(off)row[rid].active=0;
        if(on&&!line_basis(row,m,eid,w->c.n,dt)){cause=7;goto done;}
        if(t>=stop&&stop<h)for(int k=0;k<m;k++)row[k].active=0;
    }
done:
    if(!ok){static int count[8];if(count[cause]++<12)
      fprintf(stderr,"[line contact failure] cause=%d span=%d:%d time=%.17g horizon=%.17g row=%d\n",cause,first,last,debug_t,h,debug_row);}
    free(rhs);free(matrix);free(storage);free(row);free(chosen);return ok;
}
