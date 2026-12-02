#include "support_tree.h"
/* A conservative short-list for the unchanged ordered-pair certificate.
   Sites too close to a bound are checked by the original arithmetic. */
static int screen_wrap(int x,int n){return x<0?x+n:(x>=n?x-n:x);}
static int screen_clearance(const GfsVarPressureWorkspace *w,const GfsVarPressureState *s,
                            unsigned char *pending){
    const int n=w->c.n,wall=w->c.bc[1]==1;
    const double lx=w->c.L[0],ly=w->c.L[1];
    if(w->c.bc[0]!=0 || (w->c.bc[1]!=0 && !wall) || !(lx>0 && ly>0))return -1;
    const double spacing=sqrt(lx*ly/n);
    int nx=(int)floor(lx/spacing),ny=(int)floor(ly/spacing);
    if(nx<4||ny<4)return -1;
    const int count=nx*ny;
    const double hx=lx/nx,hy=ly/ny, pad=128*DBL_EPSILON*(lx+ly);
    int *head=malloc(count*sizeof(*head)),*next=malloc(n*sizeof(*next));
    SupportNode *nodes=malloc((2*(size_t)count-1)*sizeof(*nodes));
    if(!head||!next||!nodes){free(head);free(next);free(nodes);return -1;}
    for(int b=0;b<count;b++)head[b]=-1;
    double wmin=INFINITY,wmax=-INFINITY;int remaining=0;
    for(int i=0;i<n;i++){
        const double x=s[i].x[0],y=s[i].x[1];
        if(!(x>=0 && x<lx && y>=0 && y<ly && (!wall||y>0) && isfinite(s[i].W))){
            remaining=-1;goto done;
        }
        int ix=(int)(x/hx),iy=(int)(y/hy);
        if(ix>=nx||iy>=ny){remaining=-1;goto done;}
        int b=iy*nx+ix;
        next[i]=head[b];head[b]=i;
        wmin=fmin(wmin,s[i].W);wmax=fmax(wmax,s[i].W);
    }
    int node_count=0;
    support_tree_build(nodes,&node_count,s,head,next,nx,0,nx,0,ny);
#pragma omp parallel for reduction(+:remaining) schedule(static) if(n>2048)
    for(int i=0;i<n;i++){
        const double x=s[i].x[0],y=s[i].x[1],wi=s[i].W;
        const int ix=(int)(x/hx),iy=(int)(y/hy);
        /* A site outside the adjacent bins is at least one bin width away. */
        double ell=fmin(hx,hy);
        if(wall)ell=fmin(ell,2*fmin(y,ly-y));
        double d2=ell*ell;
        for(int yy=iy-1;yy<=iy+1;yy++){
            if(wall && (yy<0||yy>=ny))continue;
            int by=screen_wrap(yy,ny);
            for(int xx=ix-1;xx<=ix+1;xx++){
                int b=by*nx+screen_wrap(xx,nx);
                for(int j=head[b];j>=0;j=next[j])if(i!=j){
                    double dx=clearance_offset(s[j].x[0]-x,lx),dy=s[j].x[1]-y;
                    if(!wall)dy=clearance_offset(dy,ly);
                    d2=fmin(d2,dx*dx+dy*dy);
                }
            }
        }
        ell=sqrt(d2)-pad;
        int uncertain=!(ell>0);
        const double eps=128*DBL_EPSILON;
        const double bias=eps*(fabs(wi)+fmax(fabs(wmin),fabs(wmax)));

        if(!uncertain && wi-wmin+bias>=(1-eps)*ell*ell)
            uncertain=support_tree_uncertain(nodes,0,s,next,i,lx,wall?0.:ly,ell,bias,pad);
        pending[i]=(unsigned char)uncertain;remaining+=uncertain;
    }
done:
    free(head);free(next);free(nodes);return remaining;
}
