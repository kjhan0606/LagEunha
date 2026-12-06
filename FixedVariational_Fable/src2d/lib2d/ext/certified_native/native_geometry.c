/* Actual project interval/Voro2D/strict Voro3D geometry for the new FV
 * branch. The linked-cell search follows the existing native g3 adapter;
 * its security radius includes the actual weight range. No jitter, mesh
 * steering, finite face-area deletion, or substitute tessellation. */
#include <stdio.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <omp.h>
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/indxflag.h"
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Voro/voro.h"
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/gfs_fv_native.h"
#define FV_VERTEX_CAP 8192
typedef struct {double **xy; int *count,**owner;} PolygonExport;
typedef struct {
    Voro2D_point *p2,*s2;Voro2D_Corner *corner;
    Voro3D_point *p3,*s3,*polygon;Voro3D_Vertex *vertex;
    int *parent,*mirror,*work;unsigned char *used;double (*rel)[3];int capacity;double *ball;
} NativeWork;
static void *fv_memory(void *p,size_t bytes){
    void *out=realloc(p,bytes?bytes:1);if(!out){fprintf(stderr,"FV geometry allocation failed\n");exit(12);}return out;
}
static double fv_dot(const double a[3],const double b[3],int d){double s=0;for(int k=0;k<d;k++)s+=a[k]*b[k];return s;}
static double fv_wrap(double x,double lo,double L){return lo+(x-lo-L*floor((x-lo)/L));}
static void fv_grow(NativeWork *w,int n,int d){
    if(n<=w->capacity)return;int cap=2*n+64;
    if(d==2){w->p2=fv_memory(w->p2,cap*sizeof(*w->p2));w->s2=fv_memory(w->s2,(cap+8)*sizeof(*w->s2));memset(w->s2,0,8*sizeof(*w->s2));}
    if(d==3){w->p3=fv_memory(w->p3,cap*sizeof(*w->p3));w->s3=fv_memory(w->s3,(cap+8)*sizeof(*w->s3));memset(w->s3,0,8*sizeof(*w->s3));}
    w->parent=fv_memory(w->parent,cap*sizeof(int));w->mirror=fv_memory(w->mirror,cap*sizeof(int));
    w->rel=fv_memory(w->rel,cap*sizeof(*w->rel));w->used=fv_memory(w->used,cap);w->capacity=cap;
}
static GfsFvNativeFace *fv_face(GfsFvGeometry *g){
    if(g->faces==g->face_capacity){g->face_capacity=2*g->face_capacity+16;g->face=fv_memory(g->face,g->face_capacity*sizeof(*g->face));}
    GfsFvNativeFace *f=g->face+g->faces++;memset(f,0,sizeof(*f));f->point=g->points;return f;
}
static void fv_point(GfsFvGeometry *g,GfsFvNativeFace *f,const double x[3],double weight){
    if(!(weight>0))return;
    if(g->points==g->point_capacity){g->point_capacity=2*g->point_capacity+64;g->point=fv_memory(g->point,g->point_capacity*sizeof(*g->point));}
    GfsFvPoint *p=g->point+g->points++;memcpy(p->x,x,3*sizeof(double));p->weight=weight;f->count++;
}
static void fv_finish_face(GfsFvGeometry *g,GfsFvNativeFace *f,int dim){
    f->distance=sqrt(fv_dot(f->r,f->r,dim));
    for(int a=0;a<dim;a++)f->normal[a]=f->r[a]/f->distance;
    for(int k=0;k<f->count;k++){
        GfsFvPoint *p=g->point+f->point+k;f->area+=p->weight;
        for(int a=0;a<dim;a++)f->centroid[a]+=p->weight*p->x[a];
    }
    for(int a=0;a<dim;a++)f->centroid[a]/=f->area;
}
static int fv_cell_moments(GfsFvGeometry *g,int dim){
    g->V=0;double first[3]={0},closure[3]={0},area=0;
    for(int k=0;k<g->faces;k++){
        GfsFvNativeFace *f=g->face+k;
        if(!(f->area>0)||!(f->distance>0))return 1;
        area+=f->area;for(int a=0;a<dim;a++)closure[a]+=f->area*f->normal[a];
        for(int q=0;q<f->count;q++){
            GfsFvPoint *p=g->point+f->point+q;double radial=fv_dot(p->x,f->normal,dim);
            g->V+=p->weight*radial/dim;
            for(int a=0;a<dim;a++)first[a]+=p->weight*radial*p->x[a]/(dim+1);
        }
    }
    if(!(g->V>0)||!isfinite(g->V))return 1;
    for(int a=0;a<dim;a++){
        if(fabs(closure[a])>4096*DBL_EPSILON*area)return 1;
        g->centroid[a]=first[a]/g->V;
    }
    return 0;
}
static int fv_intervals(GfsFvMesh *m){
    int n=m->n;
    for(int i=0;i<n;i++){
        GfsFvGeometry *g=m->geometry+i;g->faces=g->points=0;
        for(int sign=-1;sign<=1;sign+=2){
            int j=i+sign;double xj,point[3]={0};int wall=0;
            if(j<0||j>=n){
                int bc=gfs_fv_boundary_type(m->bc[0],sign>0);
                if(bc==GFS_FV_PERIODIC){j=(j+n)%n;xj=m->cell[j].q[0]+sign*m->L[0];}
                else{
                    j=i;wall=sign>0?8:1;
                    if(bc==GFS_FV_MOVING_TRANSMIT)xj=2*m->cell[i].q[0]-m->cell[sign>0?n-2:1].q[0];
                    else xj=2*(m->lo[0]+(sign>0?m->L[0]:0))-m->cell[i].q[0];
                }
            }else xj=m->cell[j].q[0];
            double r=xj-m->cell[i].q[0];if(!(sign*r>0))return 1;
            point[0]=.5*r+(m->cell[i].W-m->cell[j].W)/(2*r);
            GfsFvNativeFace *f=fv_face(g);f->j=j;f->mirror=wall;f->r[0]=r;
            fv_point(g,f,point,1);fv_finish_face(g,f,1);
        }
        if(fv_cell_moments(g,1))return 1;
    }
    return 0;
}
#include "certified.h"
/* GFS_FV_CELL_SEARCH_EXPAND=1 (2026-11-28): a Laguerre cell may lie wholly outside the first search square around its
 * generator (cell displaced by its weight; measured in KH at t=1.757 and behind the cylinder at t=0.20: cells of normal
 * volume ~2 spacings from their generators). The construction then returned failure although the loop over R below
 * exists to enlarge the search; with the switch an empty start box moves on to the next R. The acceptance test of each R
 * (omitted neighbours cannot cut the cell) is unchanged. */
static int fv_search_expand(void){static int v=-1;if(v<0){const char*e=getenv("GFS_FV_CELL_SEARCH_EXPAND");v=!(e&&!strcmp(e,"0"));}return v;}   /* default on since 2026-11-28 (approved) */
/* GFS_FV_CELL_SEARCH_LOCALW=1: weight bound by distance, the same rule as g3_block_complete of the 3D solver. A generator
 * j at distance d can cut a cell of radius r only if d < r+sqrt(r^2+W_j-W_i). The block of radius R (in link boxes) is
 * complete when this fails for every generator outside it. fv_boxw[k-1][box] is the largest weight within k boxes
 * (k = 1..3) of a box; generators of ring k lie at least (k-1) box widths away; the global maximum is used beyond ring 3.
 * Set by the caller for the mesh being built (NULL: the global maximum alone, as before). */
static const double *fv_boxw=NULL;static long fv_boxw_total=0;
static int fv_localw_on(void){static int v=-1;if(v<0){const char*e=getenv("GFS_FV_CELL_SEARCH_LOCALW");v=e&&!strcmp(e,"1");}return v;}
static double *fv_boxw_build(const GfsFvMesh *m,const int nc[3],const int *head,const int *next){
    const int dim=m->dim;const long total=(long)nc[0]*nc[1]*nc[2];
    double *out=fv_memory(NULL,3*(size_t)total*sizeof(double)),*base=fv_memory(NULL,2*(size_t)total*sizeof(double)),*tmp=base+total;
    #pragma omp parallel for schedule(static) if(total>4096)
    for(long c=0;c<total;c++){double mx=-HUGE_VAL;for(int j=head[c];j>=0;j=next[j])if(m->cell[j].W>mx)mx=m->cell[j].W;base[c]=mx;}
    const long str[3]={1,nc[0],(long)nc[0]*nc[1]};
    for(int k=0;k<3;k++){
        const double *src=k?out+(k-1)*total:base;double *dst=out+k*total;
        memcpy(dst,src,(size_t)total*sizeof(double));
        for(int a=0;a<dim;a++){
            memcpy(tmp,dst,(size_t)total*sizeof(double));
            #pragma omp parallel for schedule(static) if(total>4096)
            for(long c=0;c<total;c++){
                const int ia=(int)((c/str[a])%nc[a]);double mx=tmp[c];
                for(int sg=-1;sg<=1;sg+=2){
                    int ja=ia+sg;
                    if(m->bc[a]==GFS_FV_PERIODIC)ja=(ja+nc[a])%nc[a];
                    else if(ja<0||ja>=nc[a])continue;      /* images mirror boxes already inside the range */
                    const double v=tmp[c+(long)(ja-ia)*str[a]];if(v>mx)mx=v;
                }
                dst[c]=mx;
            }
        }
    }
    free(base);return out;
}
static int fv_block_complete(long box,double Wi,double r,int R,double cwmin,double Wmax){
    if(!fv_boxw)return !(r+sqrt(r*r+fmax(0,Wmax-Wi))>R*cwmin);
    for(int k=R+1;k<=3;k++){
        const double mx=fv_boxw[(k-1)*fv_boxw_total+box];
        if(r+sqrt(r*r+fmax(0,mx-Wi))>(k-1)*cwmin)return 0;
    }
    const int K=R>3?R:3;
    return !(r+sqrt(r*r+fmax(0,Wmax-Wi))>K*cwmin);
}
/* Candidate search for a cell whose bounding sphere holds many generators (GFS_FV_CELL_SEARCH_BALL=1); the same
 * method as g3_ball_gather of the 3D solver. A generator j can cut a cell only if it lies inside the power ball of
 * one of the cell's vertices v, |x_j-v|^2-W_j < |v|^2-W_i. The vertices come from a provisional cell built from
 * every generator of the inner (2*2+1)^dim boxes and one generator of the sampled outer boxes of the block; it
 * contains the true cell. The block is then bisected: a part outside every ball is dropped as a whole. */
static int fv_ball_on(void){static int v=-1;if(v<0){const char*e=getenv("GFS_FV_CELL_SEARCH_BALL");v=e&&!strcmp(e,"1");}return v;}
/* generators of the box at offset delta: mode 0 all, 1 the first one, 2 those inside a ball */
static int fv_box_points(GfsFvMesh *m,int i,NativeWork *w,const int nc[3],const int *head,const int *next,const double (*x)[3],
        const int ci[3],const int delta[3],int count,int mode,const double *ball,int nv){
    const int dim=m->dim;int cell[3]={0},mirror=0;double shift[3]={0};
    for(int a=0;a<dim;a++){
        int c=ci[a]+delta[a];
        if(m->bc[a]==GFS_FV_PERIODIC){int wrap=(int)floor((double)c/nc[a]);cell[a]=c-wrap*nc[a];shift[a]=wrap*m->L[a];}
        else{if(c<0){cell[a]=-1-c;mirror|=1<<a;}else if(c>=nc[a]){cell[a]=2*nc[a]-1-c;mirror|=1<<(a+3);}else cell[a]=c;if(cell[a]<0||cell[a]>=nc[a])return count;}
    }
    int b=(cell[2]*nc[1]+cell[1])*nc[0]+cell[0];
    for(int j=head[b];j>=0;j=next[j]){
        double rel[3]={0};int identical=mirror==0;
        for(int a=0;a<dim;a++){
            double q=x[j][a]+shift[a];if(shift[a]!=0)identical=0;
            if(mirror&(1<<a))q=2*m->lo[a]-q;
            if(mirror&(1<<(a+3)))q=2*(m->lo[a]+m->L[a])-q;
            rel[a]=q-x[i][a];
        }
        if(identical&&j==i)continue;
        if(mode==2){
            int hit=0;const double wj=m->cell[j].W;
            for(int k=0;k<nv&&!hit;k++){
                const double e0=rel[0]-ball[4*k],e1=rel[1]-ball[4*k+1],e2=rel[2]-ball[4*k+2];
                if(e0*e0+e1*e1+e2*e2<ball[4*k+3]+wj)hit=1;
            }
            if(!hit)continue;
        }
        fv_grow(w,count+1,dim);w->parent[count]=j;w->mirror[count]=mirror;
        memcpy(w->rel[count],rel,sizeof(rel));
        if(dim==2){Voro2D_point *p=w->p2+count;memset(p,0,sizeof(*p));p->x=rel[0];p->y=rel[1];p->w2=m->cell[j].W;p->indx=count;}
        else{Voro3D_point *p=w->p3+count;memset(p,0,sizeof(*p));p->x=rel[0];p->y=rel[1];p->z=rel[2];p->w2=m->cell[j].W;p->indx=count;}
        count++;
        if(mode==1)break;
    }
    return count;
}
/* Returns the number of candidates of the block of radius R, or -1 when the provisional cell cannot be built. */
static int fv_ball_gather(GfsFvMesh *m,int i,NativeWork *w,const int nc[3],const double cw[3],const int *head,const int *next,
        const double (*x)[3],const int ci[3],int R,double cwmin,double Wmax){
    const int dim=m->dim,Rin=R<2?R:2,st=R>=9?3:(R>=5?2:1),mz=dim==3?1:0;int count=0,d[3]={0};
    for(d[2]=-Rin*mz;d[2]<=Rin*mz;d[2]++)for(d[1]=-Rin;d[1]<=Rin;d[1]++)for(d[0]=-Rin;d[0]<=Rin;d[0]++)
        count=fv_box_points(m,i,w,nc,head,next,x,ci,d,count,0,NULL,0);
    const int q=R/st;
    for(int c2=-q*mz;c2<=q*mz;c2++)for(int c1=-q;c1<=q;c1++)for(int c0=-q;c0<=q;c0++){
        d[0]=c0*st;d[1]=c1*st;d[2]=c2*st;
        if(abs(d[0])<=Rin&&abs(d[1])<=Rin&&abs(d[2])<=Rin)continue;
        count=fv_box_points(m,i,w,nc,head,next,x,ci,d,count,1,NULL,0);
    }
    if(count<dim+1)return -1;
    if(!w->ball)w->ball=fv_memory(NULL,4*(size_t)FV_VERTEX_CAP*sizeof(double));
    double *ball=w->ball;const double Wi=m->cell[i].W;int nv=0,vertices;
    if(dim==2){
        Voro2D_point center={0};center.w2=Wi;center.indx=-1;
        vertices=Voro2D_FindVCPowerStrict(&center,w->p2,w->s2+8,count,w->corner,FV_VERTEX_CAP,2*R*cwmin);
        if(vertices<=0||vertices>=FV_VERTEX_CAP)return -1;
        Voro2D_Corner *p=w->corner;
        for(int k=0;k<vertices;k++){ball[4*nv]=p->x;ball[4*nv+1]=p->y;ball[4*nv+2]=0;nv++;p=p->upperlink;}
    }else{
        Voro3D_point center={0};center.w2=Wi;center.indx=-1;
        vertices=Voro3D_FindVCPowerStrict(&center,w->p3,w->s3+8,count,w->vertex,FV_VERTEX_CAP,2*R*cwmin,0,w->work);
        if(vertices<=0||vertices>=FV_VERTEX_CAP)return -1;
        for(int k=0;k<vertices;k++)if(w->vertex[k].status==Active){ball[4*nv]=w->vertex[k].x;ball[4*nv+1]=w->vertex[k].y;ball[4*nv+2]=w->vertex[k].z;nv++;}
    }
    if(nv<dim+1)return -1;
    for(int k=0;k<nv;k++){
        const double r2=ball[4*k]*ball[4*k]+ball[4*k+1]*ball[4*k+1]+ball[4*k+2]*ball[4*k+2];
        ball[4*k+3]=r2-Wi+1e-9*(r2+fabs(Wi)+fabs(Wmax)+cwmin*cwmin);
    }
    int stack[96][6],sp=1;count=0;
    for(int a=0;a<3;a++){stack[0][2*a]=a<dim?-R:0;stack[0][2*a+1]=a<dim?R:0;}
    while(sp>0){
        int lo[3],hi[3];sp--;
        for(int a=0;a<3;a++){lo[a]=stack[sp][2*a];hi[a]=stack[sp][2*a+1];}
        int touch_inner=1,inside_inner=1,single=1;
        for(int a=0;a<dim;a++){
            if(lo[a]>Rin||hi[a]<-Rin)touch_inner=0;
            if(lo[a]<-Rin||hi[a]>Rin)inside_inner=0;
            if(lo[a]!=hi[a])single=0;
        }
        if(!touch_inner){
            int hit=0;
            for(int k=0;k<nv&&!hit;k++){
                double d2=0;
                for(int a=0;a<dim;a++){
                    const double bl=m->lo[a]+(ci[a]+lo[a])*cw[a]-x[i][a],bh=m->lo[a]+(ci[a]+hi[a]+1)*cw[a]-x[i][a];
                    const double v=ball[4*k+a],e=v<bl?bl-v:(v>bh?v-bh:0);d2+=e*e;
                }
                if(d2<ball[4*k+3]+Wmax)hit=1;
            }
            if(!hit)continue;
        }
        if(!single){
            int ax=0,len=hi[0]-lo[0];
            for(int a=1;a<dim;a++)if(hi[a]-lo[a]>len){len=hi[a]-lo[a];ax=a;}
            const int mid=lo[ax]+(hi[ax]-lo[ax])/2;
            if(sp+2>96){fprintf(stderr,"FV geometry: ball search stack\n");exit(12);}
            for(int a=0;a<3;a++){stack[sp][2*a]=lo[a];stack[sp][2*a+1]=hi[a];stack[sp+1][2*a]=lo[a];stack[sp+1][2*a+1]=hi[a];}
            stack[sp][2*ax+1]=mid;stack[sp+1][2*ax]=mid+1;sp+=2;
            continue;
        }
        count=fv_box_points(m,i,w,nc,head,next,x,ci,lo,count,inside_inner?0:2,ball,nv);
    }
    return count;
}
static int fv_native_cell(GfsFvMesh *m,int i,NativeWork *w,const int nc[3],
        const double cw[3],const int *head,const int *next,const double (*x)[3],double Wmax,int *max_candidates,PolygonExport *export){
    const int dim=m->dim;int ci[3]={0},Rlimit=2;
    double cwmin=HUGE_VAL;
    for(int a=0;a<dim;a++){ci[a]=(int)floor((x[i][a]-m->lo[a])/cw[a]);if(ci[a]>=nc[a])ci[a]=nc[a]-1;if(ci[a]<0)ci[a]=0;Rlimit=Rlimit>2*nc[a]+4?Rlimit:2*nc[a]+4;cwmin=fmin(cwmin,cw[a]);}
    GfsFvGeometry *g=m->geometry+i;
    for(int R=1;R<=Rlimit;R++){
        int count=0,balled=0;
        if(R>=3&&fv_ball_on()){const int nb=fv_ball_gather(m,i,w,nc,cw,head,next,x,ci,R,cwmin,Wmax);if(nb>=0){count=nb;balled=1;}}
        if(!balled)for(int dz=dim==3?-R:0;dz<=(dim==3?R:0);dz++)for(int dy=-R;dy<=R;dy++)for(int dx=-R;dx<=R;dx++){
            int delta[3]={dx,dy,dz},cell[3]={0},mirror=0,skip=0;double shift[3]={0};
            for(int a=0;a<dim;a++){
                int c=ci[a]+delta[a];
                if(m->bc[a]==GFS_FV_PERIODIC){int wrap=(int)floor((double)c/nc[a]);cell[a]=c-wrap*nc[a];shift[a]=wrap*m->L[a];}
                else{if(c<0){cell[a]=-1-c;mirror|=1<<a;}else if(c>=nc[a]){cell[a]=2*nc[a]-1-c;mirror|=1<<(a+3);}else cell[a]=c;if(cell[a]<0||cell[a]>=nc[a])skip=1;}
            }
            if(skip)continue;
            int b=(cell[2]*nc[1]+cell[1])*nc[0]+cell[0];
            for(int j=head[b];j>=0;j=next[j]){
                double rel[3]={0};int identical=mirror==0;
                for(int a=0;a<dim;a++){
                    double q=x[j][a]+shift[a];if(shift[a]!=0)identical=0;
                    if(mirror&(1<<a))q=2*m->lo[a]-q;
                    if(mirror&(1<<(a+3)))q=2*(m->lo[a]+m->L[a])-q;
                    rel[a]=q-x[i][a];
                }
                if(identical&&j==i)continue;
                fv_grow(w,count+1,dim);w->parent[count]=j;w->mirror[count]=mirror;
                memcpy(w->rel[count],rel,sizeof(rel));
                if(dim==2){Voro2D_point *p=w->p2+count;memset(p,0,sizeof(*p));p->x=rel[0];p->y=rel[1];p->w2=m->cell[j].W;p->indx=count;}
                else{Voro3D_point *p=w->p3+count;memset(p,0,sizeof(*p));p->x=rel[0];p->y=rel[1];p->z=rel[2];p->w2=m->cell[j].W;p->indx=count;}
                count++;
            }
        }
        if(count>*max_candidates)*max_candidates=count;
        if(count<dim+1)continue;
        double radius2=0;int bad=0,vertices;
        if(dim==2){
            Voro2D_point center={0};center.w2=m->cell[i].W;center.indx=-1;
            vertices=Voro2D_FindVCPowerStrict(&center,w->p2,w->s2+8,count,w->corner,FV_VERTEX_CAP,2*R*cwmin);
            if(vertices<=0&&fv_search_expand()&&R<Rlimit)continue;   /* the cell lies outside this start box: enlarge it */
            if(vertices<=0||vertices>=FV_VERTEX_CAP)return 1;
            Voro2D_Corner *p=w->corner;
            for(int k=0;k<vertices;k++){if(p->upperrelated<0)bad=1;radius2=fmax(radius2,p->x*p->x+p->y*p->y);p=p->upperlink;}
        }else{
            Voro3D_point center={0};center.w2=m->cell[i].W;center.indx=-1;
            vertices=Voro3D_FindVCPowerStrict(&center,w->p3,w->s3+8,count,w->vertex,FV_VERTEX_CAP,2*R*cwmin,0,w->work);
            if(vertices<=0&&fv_search_expand()&&R<Rlimit)continue;
            if(vertices<=0||vertices>=FV_VERTEX_CAP)return 1;
            for(int k=0;k<vertices;k++)if(w->vertex[k].status==Active){
                Voro3D_Vertex *p=w->vertex+k;radius2=fmax(radius2,p->x*p->x+p->y*p->y+p->z*p->z);
                for(int a=0;a<3;a++)if(p->related[a]<0)bad=1;
            }
        }
        /* Omitted neighbors are at least R*cwmin away. For every cell point
         * |x|<=radius their radical half-space cannot cut this cell if
         * d>radius+sqrt(radius^2+max(Wmax-Wi,0)). Gauge invariant. */
        double radius=sqrt(radius2),needed=radius+sqrt(radius2+fmax(0,Wmax-m->cell[i].W));
        if(bad||!fv_block_complete(((long)ci[2]*nc[1]+ci[1])*nc[0]+ci[0],m->cell[i].W,radius,R,cwmin,Wmax)){
            if(R>=2&&fv_ball_on()){int nr=bad?2*R:(int)ceil(needed/cwmin);if(nr>Rlimit)nr=Rlimit;if(nr>R+1)R=nr-1;}   /* jump to the needed block */
            continue;
        }
        g->faces=g->points=0;
        if(dim==2){
            const double node[3]={-sqrt(.6),0,sqrt(.6)},weight[3]={5./9,8./9,5./9};
            Voro2D_Corner *a=w->corner;
            if(export){
                export->xy[i]=malloc(2*(size_t)vertices*sizeof(double));export->owner[i]=malloc((size_t)vertices*sizeof(int));if(!export->xy[i]||!export->owner[i])return 1;
                export->count[i]=vertices;
                Voro2D_Corner *p=a;
                for(int k=0;k<vertices;k++){
                    int id=w->s2[8+p->upperrelated].indx;
                    if(id<0||id>=count)return 1;
                    int j=w->parent[id];
                    double sx0=w->rel[id][0]-(m->cell[j].q[0]-m->cell[i].q[0]);
                    double sy0=w->rel[id][1]-(m->cell[j].q[1]-m->cell[i].q[1]);
                    int sx=(int)llround(sx0),sy=(int)llround(sy0);
                    if(w->mirror[id]||abs(sx)>1||abs(sy)>1||fabs(sx0-sx)>1e-12||fabs(sy0-sy)>1e-12)return 1;
                    export->xy[i][2*k]=m->cell[i].q[0]+p->x;
                    export->xy[i][2*k+1]=m->cell[i].q[1]+p->y;
                    export->owner[i][k]=j+m->n*((sx+1)+3*(sy+1));
                    p=p->upperlink;
                }
            }
            for(int k=0;k<vertices;k++){
                Voro2D_Corner *b=a->upperlink;int id=w->s2[8+a->upperrelated].indx;
                if(id<0||id>=count)return 1;
                double A=hypot(b->x-a->x,b->y-a->y);
                if(A>0){GfsFvNativeFace *f=fv_face(g);f->j=w->parent[id];f->mirror=w->mirror[id];memcpy(f->r,w->rel[id],sizeof(f->r));
                    for(int q=0;q<3;q++){double v[3]={.5*((1-node[q])*a->x+(1+node[q])*b->x),.5*((1-node[q])*a->y+(1+node[q])*b->y),0};fv_point(g,f,v,.5*A*weight[q]);}
                    fv_finish_face(g,f,dim);}
                a=b;
            }
        }else{
            const double node[3]={.5*(1-sqrt(.6)),.5,.5*(1+sqrt(.6))},weight[3]={5./18,4./9,5./18};
            memset(w->used,0,count);
            for(int k=0;k<vertices;k++)if(w->vertex[k].status==Active)for(int a=0;a<3;a++){
                int related=w->vertex[k].related[a];if(related<0||related>=count)return 1;if(w->used[related])continue;w->used[related]=1;
                int id=w->s3[8+related].indx;if(id<0||id>=count)return 1;
                int size=Voro3D_FaceExtractBounded(w->vertex,vertices,related,w->polygon,FV_VERTEX_CAP);if(size<3){fprintf(stderr,"[FV_GEOMETRY] bounded face extraction failed cell=%d face=%d nv=%d status=%d cap=%d\n",i,related,vertices,size,FV_VERTEX_CAP);return 1;}
                GfsFvNativeFace *f=fv_face(g);f->j=w->parent[id];f->mirror=w->mirror[id];memcpy(f->r,w->rel[id],sizeof(f->r));
                for(int t=1;t<size-1;t++){
                    double v0[3]={w->polygon[0].x,w->polygon[0].y,w->polygon[0].z};
                    double v1[3]={w->polygon[t].x,w->polygon[t].y,w->polygon[t].z};
                    double v2[3]={w->polygon[t+1].x,w->polygon[t+1].y,w->polygon[t+1].z};
                    double u[3],v[3];for(int b=0;b<3;b++){u[b]=v1[b]-v0[b];v[b]=v2[b]-v0[b];}
                    double cross[3]={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]},jac=sqrt(fv_dot(cross,cross,3));
                    for(int s=0;s<3;s++)for(int r=0;r<3;r++){
                        double p[3];for(int b=0;b<3;b++)p[b]=(1-node[s])*(1-node[r])*v0[b]+node[s]*v1[b]+(1-node[s])*node[r]*v2[b];
                        fv_point(g,f,p,jac*(1-node[s])*weight[s]*weight[r]);
                    }
                }
                if(!f->count){g->faces--;continue;}fv_finish_face(g,f,dim);
            }
        }
        return fv_cell_moments(g,dim);
    }
    return 1;
}
static int geometry_export(GfsFvMesh *m,PolygonExport *export){
    double start=omp_get_wtime();int bad=0,d=m->dim,n=m->n;
    if(d<1||d>3||n<2)return 1;
    for(int i=0;i<n;i++)for(int a=0;a<d;a++){
        int lower=gfs_fv_boundary_type(m->bc[a],0),upper=gfs_fv_boundary_type(m->bc[a],1);
        if(!isfinite(m->cell[i].q[a])||!isfinite(m->cell[i].W))return 1;
        if(d>1&&(lower==GFS_FV_MOVING_TRANSMIT||upper==GFS_FV_MOVING_TRANSMIT))return 1;
        if(lower!=GFS_FV_PERIODIC&&lower!=GFS_FV_MOVING_TRANSMIT&&!(m->cell[i].q[a]>m->lo[a]))return 1;
        if(upper!=GFS_FV_PERIODIC&&upper!=GFS_FV_MOVING_TRANSMIT&&!(m->cell[i].q[a]<m->lo[a]+m->L[a]))return 1;
    }
    if(!m->geometry)m->geometry=calloc(n,sizeof(*m->geometry));
    if(d==1)bad=fv_intervals(m);
    else{
        double box=1;for(int a=0;a<d;a++)box*=m->L[a];double h=pow(box/n,1./d),cw[3]={1,1,1};int nc[3]={1,1,1},total=1;
        for(int a=0;a<d;a++){nc[a]=(int)floor(m->L[a]/(2*h));if(nc[a]<1)nc[a]=1;cw[a]=m->L[a]/nc[a];total*=nc[a];}
        int *head=fv_memory(NULL,total*sizeof(int)),*next=fv_memory(NULL,n*sizeof(int));double (*x)[3]=fv_memory(NULL,n*sizeof(*x));double Wmax=-HUGE_VAL;
        for(int i=0;i<total;i++)head[i]=-1;
        for(int i=0;i<n;i++){
            int c[3]={0};for(int a=0;a<3;a++){x[i][a]=a<d?fv_wrap(m->cell[i].q[a],m->lo[a],m->L[a]):0;if(a<d){c[a]=(int)floor((x[i][a]-m->lo[a])/cw[a]);if(c[a]>=nc[a])c[a]=nc[a]-1;}}
            int b=(c[2]*nc[1]+c[1])*nc[0]+c[0];next[i]=head[b];head[b]=i;Wmax=fmax(Wmax,m->cell[i].W);
        }
        int maximum=0,certified=0;
        double *boxw=fv_localw_on()?fv_boxw_build(m,nc,head,next):NULL;fv_boxw=boxw;fv_boxw_total=total;
#pragma omp parallel if(n>1024) reduction(max:bad,maximum) reduction(+:certified)
        {
            NativeWork w={0};
            if(d==2)w.corner=fv_memory(NULL,FV_VERTEX_CAP*sizeof(*w.corner));
            else{w.vertex=fv_memory(NULL,FV_VERTEX_CAP*sizeof(*w.vertex));w.polygon=fv_memory(NULL,FV_VERTEX_CAP*sizeof(*w.polygon));w.work=fv_memory(NULL,FV_VERTEX_CAP*sizeof(int));}
#pragma omp for schedule(dynamic,32)
            for(int i=0;i<n;i++){
                if(d==2 && !export && certified_previous_faces(m,i,nc,cw,head,next,x,Wmax)){certified++;continue;}
                if(fv_native_cell(m,i,&w,nc,cw,head,next,x,Wmax,&maximum,export))bad=1;
            }
            free(w.p2);free(w.s2);free(w.corner);free(w.p3);free(w.s3);free(w.polygon);free(w.vertex);free(w.parent);free(w.mirror);free(w.work);free(w.rel);free(w.used);free(w.ball);
        }
        fv_boxw=NULL;free(boxw);
        if(getenv("LAG_FACE_COUNTS"))fprintf(stderr,"[previous faces] certified=%d native=%d\n",certified,n-certified);
        if(maximum>m->maximum_candidates)m->maximum_candidates=maximum;
        free(head);free(next);free(x);
    }
    if(!bad){
        long double volume=0;double box=1;for(int a=0;a<d;a++)box*=m->L[a];
        if(d==1){
            double left=m->lo[0],right=m->lo[0]+m->L[0];
            if(gfs_fv_boundary_type(m->bc[0],0)==GFS_FV_MOVING_TRANSMIT)left=1.5*m->cell[0].q[0]-.5*m->cell[1].q[0];
            if(gfs_fv_boundary_type(m->bc[0],1)==GFS_FV_MOVING_TRANSMIT)right=1.5*m->cell[n-1].q[0]-.5*m->cell[n-2].q[0];
            box=right-left;
        }
        for(int i=0;i<n;i++)volume+=m->geometry[i].V;
        double error=fabs((double)volume/box-1);m->maximum_volume_closure=fmax(m->maximum_volume_closure,error);if(error>5e-10)bad=1;
    }
    m->geometry_seconds+=omp_get_wtime()-start;return bad;
}
static void lf_ragged_native_geometry_free(GfsFvMesh *m){
    if(m->geometry)for(int i=0;i<m->n;i++){free(m->geometry[i].face);free(m->geometry[i].point);}free(m->geometry);m->geometry=NULL;
}


int polygons_ragged(int n,const double*s,int**offset,double**xy,int**owner){
 if(!offset||!xy||!owner)return 0;*offset=NULL;*xy=NULL;*owner=NULL;if(n<2)return 0;
 GfsFvMesh m={0};m.n=n;m.dim=2;m.L[0]=m.L[1]=1;m.cell=calloc(n,sizeof(*m.cell));
 PolygonExport out={0};out.xy=calloc(n,sizeof(*out.xy));out.count=calloc(n,sizeof(int));out.owner=calloc(n,sizeof(*out.owner));int ok=0;
 if(!m.cell||!out.xy||!out.count||!out.owner)goto cleanup;
 for(int i=0;i<n;i++){m.cell[i].q[0]=s[13*i];m.cell[i].q[1]=s[13*i+1];m.cell[i].W=s[13*i+9];if(!(m.cell[i].q[0]>=0&&m.cell[i].q[0]<1&&m.cell[i].q[1]>=0&&m.cell[i].q[1]<1))goto cleanup;}
 if(geometry_export(&m,&out))goto cleanup;
 size_t total=0;for(int i=0;i<n;i++){total+=out.count[i];if(total>INT_MAX)goto cleanup;}
 *offset=malloc(((size_t)n+1)*sizeof(int));*xy=malloc(2*total*sizeof(double));*owner=malloc(total*sizeof(int));if(!*offset||!*xy||!*owner)goto cleanup;
 (*offset)[0]=0;for(int i=0;i<n;i++){int start=(*offset)[i];memcpy(*xy+2*start,out.xy[i],2*(size_t)out.count[i]*sizeof(double));memcpy(*owner+start,out.owner[i],(size_t)out.count[i]*sizeof(int));(*offset)[i+1]=start+out.count[i];}ok=1;
 cleanup:if(out.xy)for(int i=0;i<n;i++)free(out.xy[i]);if(out.owner)for(int i=0;i<n;i++)free(out.owner[i]);free(out.xy);free(out.owner);free(out.count);lf_ragged_native_geometry_free(&m);free(m.cell);if(!ok){free(*offset);free(*xy);free(*owner);*offset=NULL;*xy=NULL;*owner=NULL;}return ok;
}
void polygons_ragged_free(int*offset,double*xy,int*owner){free(offset);free(xy);free(owner);}
