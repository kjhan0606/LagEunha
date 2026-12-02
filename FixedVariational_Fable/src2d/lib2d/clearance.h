/* Check all ordered generators that could violate the support radius, independent
 * of the Laguerre neighbor list. Periodic rectangular interior, 2D Sedov. */
typedef struct { double x; int id; } ClearanceSite;
static int clearance_order(const void *a,const void *b){
    const ClearanceSite *p=a,*q=b;
    return p->x<q->x?-1:p->x>q->x?1:(p->id>q->id)-(p->id<q->id);
}
static double clearance_offset(double x,double L){return x-nearbyint(x/L)*L;}
/* Same factor as vp_ownership_scale (three_site.h is included later). The scan radius and the
 * screen keep kappa=1, which only makes them more conservative. */
static double clearance_scale(void){static double k=-1;if(k<0){const char*e=getenv("GFS_VAR_OWNERSHIP_SCALE");k=e?atof(e):1;if(!(k>=1))k=1;}return k;}
static int clearance_register(GfsVarPressureWorkspace *w,int i,int j,int k){
    /* A nearest Euclidean neighbor need not be a weighted face neighbor.
       The contact basis omits equivalent rows when the actual mesh contains both. */
    for(int m=0;m<w->cut_count;m++){
        const int *ids=w->support_cuts[m];if(ids[0]==i&&ids[1]==j&&ids[2]==k)return 1;
    }
    if(w->cut_count==w->cut_capacity){
        int n=2*w->cut_capacity+4;
        void *ptr=realloc(w->support_cuts,(size_t)n*sizeof(*w->support_cuts));
        if(!ptr)return 0;
        w->support_cuts=ptr;w->cut_capacity=n;
    }
    int *ids=w->support_cuts[w->cut_count++];ids[0]=i;ids[1]=j;ids[2]=k;
    fprintf(stderr,"%s donor=%d other=%d support=%d\n",
            w->clearance_predicting?"[predicted triplet]":"[support triplet]",i,j,k);
    return 1;
}
#include "screen.h"

/* Work for distinct donor cells is independent. Store each donor's ordered
 * candidate list, then merge in the original sorted order. */
typedef struct {int *neighbors,count,capacity,nearest,invalid;double worst;int other;} ClearanceResult;
static int clearance_check_impl(GfsVarPressureWorkspace *w,const GfsVarPressureState *s,const unsigned char *pending,int verify_pruned){
    const int n=w->c.n;
    const double lx=w->c.L[0],ly=w->c.L[1];
    double wmin=INFINITY,wmax=-INFINITY,worst=0;
    int donor=-1,other=-1,support=-1,ok=1;
    ClearanceSite *site=malloc(3*(size_t)n*sizeof(*site));
    ClearanceResult *results=calloc(n,sizeof(*results));
    if(!site||!results){free(site);free(results);return 0;}
    for(int i=0;i<n;i++){
        if(!isfinite(s[i].W)){free(site);free(results);return 0;}
        wmin=fmin(wmin,s[i].W);wmax=fmax(wmax,s[i].W);
        site[n+i]=(ClearanceSite){s[i].x[0]-floor(s[i].x[0]/lx)*lx,i};
    }
    qsort(site+n,n,sizeof(*site),clearance_order);
    for(int a=0;a<n;a++){
        site[a]=(ClearanceSite){site[n+a].x-lx,site[n+a].id};
        site[2*n+a]=(ClearanceSite){site[n+a].x+lx,site[n+a].id};
    }
#pragma omp parallel for schedule(static) if(n>2048)
    for(int a=n;a<2*n;a++){
        int i=site[a].id,nearest=-1;
        ClearanceResult *result=results+(a-n);
        if(pending&&!pending[i])continue;
        double d2=INFINITY;
        for(int sign=-1;sign<=1;sign+=2){
            for(int k=a+sign;k>=0&&k<3*n;k+=sign){
                double dx=site[k].x-site[a].x;
                if(dx*dx>d2)break;
                int j=site[k].id;if(i==j)continue;
                double dy=s[j].x[1]-s[i].x[1];
                if(w->c.bc[1]==0)dy=clearance_offset(dy,ly);
                double r2=dx*dx+dy*dy;
                if(r2<d2){d2=r2;nearest=j;}
            }
        }
        if(!(d2>0&&isfinite(d2))){result->invalid=1;continue;}
        if(w->c.bc[1]==1){
            double y=s[i].x[1];
            if(!(y>0&&y<ly)){result->invalid=1;continue;}
            const double wall_distance=2*fmin(y,ly-y);
            if(wall_distance*wall_distance<d2){
                d2=wall_distance*wall_distance;
                nearest=y<.5*ly?-1:-2;
            }
        }
        result->nearest=nearest;
        const double ell=sqrt(d2),roundoff=128*DBL_EPSILON;
        const double radius=((s[i].W-wmin)+roundoff*(fabs(s[i].W)+fmax(fabs(wmin),fabs(wmax))))/
                            ((1-roundoff)*ell);
        for(int sign=-1;sign<=1;sign+=2){
            for(int k=a+sign;k>=0&&k<3*n;k+=sign){
                double dx=site[k].x-site[a].x;
                if(fabs(dx)>radius||fabs(dx)>.5*lx)break;
                int j=site[k].id;if(i==j||s[i].W<=s[j].W)continue;
                double dy=s[j].x[1]-s[i].x[1];
                if(w->c.bc[1]==0)dy=clearance_offset(dy,ly);
                static int wallb=-1;if(wallb<0){const char*e=getenv("GFS_VAR_OWNERSHIP_WALL");wallb=e&&!strcmp(e,"1");}
                double B=(wallb&&nearest<0?1:clearance_scale())*ell*hypot(dx,dy),dw=s[i].W-s[j].W;
                const double scale=B+fabs(s[i].W)+fabs(s[j].W);
                if(dw>=B-roundoff*scale){
                    if(result->count==result->capacity){
                        int capacity=2*result->capacity+4;
                        void *ptr=realloc(result->neighbors,(size_t)capacity*sizeof(int));
                        if(!ptr){result->invalid=1;break;}
                        result->neighbors=ptr;result->capacity=capacity;
                    }
                    result->neighbors[result->count++]=j;
                }
                if(dw>B+64*DBL_EPSILON*scale){
                    double value=dw/B;
                    if(value>result->worst){result->worst=value;result->other=j;}
                }
            }
            if(result->invalid)break;
        }
    }
    for(int a=n;a<2*n&&ok;a++){
        int i=site[a].id;ClearanceResult *result=results+(a-n);
        if(result->invalid){ok=0;break;}
        if(verify_pruned && result->count){ok=0;break;}
        for(int j=0;j<result->count;j++)
            if(!clearance_register(w,i,result->neighbors[j],result->nearest)){ok=0;break;}
        if(result->worst>worst){
            worst=result->worst;donor=i;other=result->other;support=result->nearest;
        }
    }
    for(int i=0;i<n;i++)free(results[i].neighbors);
    free(results);free(site);
    if(!ok)return 0;
    if(donor>=0){
        fprintf(stderr,"[clearance event] donor=%d other=%d support=%d ratio=%.17g\n",donor,other,support,worst);
        return 0;
    }
    return 1;
}

static int clearance_check(GfsVarPressureWorkspace *w,const GfsVarPressureState *s){
    unsigned char *pending=malloc(w->c.n);
    int n=pending?screen_clearance(w,s,pending):-1;
    fprintf(stderr,"[RT clearance screen] pending=%d\n",n);
    int ok=n==0 || clearance_check_impl(w,s,n<0?NULL:pending,0);
    if(n>=0 && getenv("LAG_CLEARANCE_AUDIT")){
        for(int i=0;i<w->c.n;i++)pending[i]=!pending[i];
        if(!clearance_check_impl(w,s,pending,1)){
            fprintf(stderr,"[RT clearance audit failed]\n");
            abort();
        }
        fprintf(stderr,"[RT clearance audit] certified=%d\n",w->c.n-n);
    }
    free(pending);return ok;
}
