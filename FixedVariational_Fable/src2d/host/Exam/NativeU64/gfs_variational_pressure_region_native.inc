/* Patch of the mesh evaluated on its own (2026-11-28, block steps with an active set; user decision "3").
 * A patch = seed cells + `rings` rings of face neighbours as material slots, then 2 more rings as prescribed samples
 * (the surrounding cells with their current state). Built from the adjacency of the last whole-mesh geometry by
 * walking the faces, so every slot has the position of the image that is the actual neighbour (periodic boxes); a
 * patch cell met again through another image becomes an alias slot. The patch operator is the same library operator
 * (exterior-sample mode without the solid body), so the rates of the cells well inside the patch equal those of the
 * whole-mesh evaluation up to what the m-sweep weight closure carries across `rings` rings. */
extern int gfs_var_pressure_region(GfsVarPressureWorkspace*,int,const GfsVarPressureState*,const int*,double);
extern int gfs_var_neighbors(const GfsVarPressureWorkspace*,int,int,int*,double(*)[2]);
extern int gfs_var_cell_bounds_set(const GfsVarPressureWorkspace*,const double*);
extern void gfs_var_face_horizon(GfsVarPressureWorkspace*,double);
extern void gfs_var_pressure_region_solid(GfsVarPressureWorkspace*,int);
/* 2026-12-04 (GFS_VAR_BLOCK_SOLID=1): the whole mesh has the solid body and the patch may touch it. A wall face has no
 * neighbour to walk to; the patch operator clips its cells by the solid as the whole-mesh operator does. Exterior
 * slots of the whole mesh (inflow / outflow samples) still forbid a patch. */
static int gfs_vp_region_solid=0;
/* 2026-12-05 (block evaluation for MPI): =1 while a region is built makes its operator carry the GFS_MATERIAL_REYNOLDS
 * physics (viscosity, conduction, dye); the dye of the cells is taken from gfs_vp_region_dye (global cell order) at
 * every evaluation. The patches of the local ticks stay inviscid (0). */
static int gfs_vp_region_re=0;static const double*gfs_vp_region_dye=NULL;
extern int gfs_var_pressure_get_dye(GfsVarPressureWorkspace*,double*);
typedef struct {
 int re;
 int nr,nt,cap;                       /* material slots, all slots */
 int *cell;                           /* global cell of each slot */
 int *depth;                          /* rings from the seeds (material slots) */
 int *alias;                          /* library alias array: -1 prescribed, >=0 image of that material slot */
 double (*off)[2];                    /* slot position - global position of its cell (a lattice vector of the box) */
 int *slot;                           /* global cell -> material slot or -1 (size n) */
 GfsVarPressureState *sites,*s;       /* all slots / material slots */
 GfsVarPressureRate *r;
 GfsVarPressureWorkspace *w;
 GfsVarPressureAudit audit;
 double h;
} GfsVpRegion;
static void gfs_vp_region_free(GfsVpRegion*R){
 if(!R)return;
 free(R->cell);free(R->depth);free(R->alias);free(R->off);free(R->slot);free(R->sites);free(R->s);free(R->r);
 if(R->w)gfs_var_pressure_destroy(R->w);
 memset(R,0,sizeof(*R));
}
static int gfs_vp_region_push(GfsVpRegion*R,int cell,int depth,int alias,double ox,double oy){
 if(R->nt==R->cap){
  int cap=R->cap?2*R->cap:1024;
  int *c=realloc(R->cell,(size_t)cap*sizeof(int));if(!c)return -1;R->cell=c;
  int *d=realloc(R->depth,(size_t)cap*sizeof(int));if(!d)return -1;R->depth=d;
  int *a=realloc(R->alias,(size_t)cap*sizeof(int));if(!a)return -1;R->alias=a;
  double (*o)[2]=realloc(R->off,(size_t)cap*sizeof(*o));if(!o)return -1;R->off=o;
  R->cap=cap;
 }
 R->cell[R->nt]=cell;R->depth[R->nt]=depth;R->alias[R->nt]=alias;R->off[R->nt][0]=ox;R->off[R->nt][1]=oy;
 return R->nt++;
}
/* number of cells within `rings` face rings of the seeds (seed[i] != 0), -1 if a wall or an exterior slot of the
 * whole mesh is met (no patch there); depth and queue are work arrays of n ints */
static long gfs_vp_region_count_serial(const GfsVarPressureWorkspace*wg,int n,const unsigned char*seed,int rings,int*depth,int*queue,const unsigned char*skip){
 /* the walk goes 2 rings further (the samples of the patch) to find walls; the count is the evaluated cells */
 int fj[64];double fr[64][2];long nq=0,nm=0;
 for(int i=0;i<n;i++){depth[i]=seed[i]?0:-1;if(seed[i])queue[nq++]=i;}
 for(long q=0;q<nq;q++){
  const int i=queue[q];if(skip&&skip[i])return -1;      /* a prescribed cell: no patch there (as a wall) */
  if(depth[i]<=rings)nm++;if(depth[i]>=rings+2)continue;
  const int nf=gfs_var_neighbors(wg,i,64,fj,fr);if(nf<0||nf>64)return -1;
  for(int k=0;k<nf;k++){const int j=fj[k];if(j<0&&gfs_vp_region_solid)continue;if(j<0||j>=n)return -1;if(depth[j]<0){depth[j]=depth[i]+1;queue[nq++]=j;}}
 }
 return nm;
}
/* 2026-12-02: the same count from the graph distance, ring by ring in parallel (same integer result as the queue walk:
 * cells within `rings` of a seed; -1 if a prescribed cell lies within rings+2, or a wall / exterior face or more than 64
 * faces within rings+1). GFS_VAR_SERIAL_REGION=1 uses the queue walk. */
static long gfs_vp_region_count(const GfsVarPressureWorkspace*wg,int n,const unsigned char*seed,int rings,int*depth,int*queue,const unsigned char*skip){
 {static int sr=-1;if(sr<0){const char*e=getenv("GFS_VAR_SERIAL_REGION");sr=e&&!strcmp(e,"1");}
  if(sr||n<=4096)return gfs_vp_region_count_serial(wg,n,seed,rings,depth,queue,skip);}
 int*next=queue;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++)depth[i]=seed[i]?0:-1;
 memcpy(next,depth,(size_t)n*sizeof(int));
 for(int d=0;d<rings+2;d++){   /* forward expansion over each cell's own face list, as the queue walk */
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++){
   if(depth[i]!=d)continue;
   int fj[64];double fr[64][2];const int nf=gfs_var_neighbors(wg,i,64,fj,fr);
   for(int k=0;k<nf&&k<64;k++){const int j=fj[k];if(j>=0&&j<n&&depth[j]<0){
    #pragma omp atomic write
    next[j]=d+1;}}
  }
  memcpy(depth,next,(size_t)n*sizeof(int));
 }
 long nm=0;int bad=0;
 #pragma omp parallel for schedule(static) reduction(+:nm) reduction(|:bad)
 for(int i=0;i<n;i++){
  const int v=depth[i];if(v<0)continue;
  if(skip&&skip[i]){bad=1;continue;}
  if(v<=rings)nm++;
  if(v<=rings+1){int fj[64];double fr[64][2];const int nf=gfs_var_neighbors(wg,i,64,fj,fr);
   if(nf<0||nf>64){bad=1;continue;}
   for(int k=0;k<nf;k++)if(fj[k]>=n||(fj[k]<0&&!gfs_vp_region_solid)){bad=1;break;}}
 }
 return bad?-1:nm;
}
static int gfs_vp_region_why=0;      /* where the last patch build failed (diagnostic) */
/* slots are listed: allocate the states and create the operator of the region */
static int gfs_vp_region_finish(GfsVpRegion*R,const GfsVarPressureConfig*c,double h){
 R->sites=malloc((size_t)R->nt*sizeof(*R->sites));R->s=malloc((size_t)R->nr*sizeof(*R->s));R->r=malloc((size_t)R->nr*sizeof(*R->r));
 if(!R->sites||!R->s||!R->r||R->nr<2||R->nt<=R->nr){gfs_vp_region_why=12;return 0;}
 GfsVarPressureConfig cr=*c;cr.n=R->nr;cr.bc[0]=cr.bc[1]=2;cr.gravity[0]=cr.gravity[1]=0;
 cr.L[0]=cr.L[1]=h*sqrt((double)R->nr);
 R->re=gfs_vp_region_re;
 {extern int gfs_var_pressure_create_inviscid;gfs_var_pressure_create_inviscid=R->re?2:1;R->w=gfs_var_pressure_create(&cr);gfs_var_pressure_create_inviscid=0;}
 if(!R->w)gfs_vp_region_why=99;
 /* FIX 2026-11-30: the patch workspace takes the energy variable of the whole-mesh workspace (the runner sets it from
  * LAG_VAR_EXTENSIVE_ENERGY after the creation). Without this a patch evaluation computed the pressure from the
  * entropy of the last whole-mesh evaluation instead of the thermal energy handed to it, so the heating of the ticks
  * between two whole evaluations (shocks, slip) did not reach the pressure until the macro step ended. */
 {extern int gfs_var_set_extensive(GfsVarPressureWorkspace*,int);const char*coord=getenv("LAG_VAR_EXTENSIVE_ENERGY");
  static int nofix=-1;if(nofix<0){const char*e=getenv("GFS_VAR_REGION_ENTROPY_BUG");nofix=e&&!strcmp(e,"1");}      /* =1 reproduces the runs before the fix */
  if(R->w&&!nofix&&!gfs_var_set_extensive(R->w,coord&&!strcmp(coord,"1"))){gfs_vp_region_why=97;return 0;}}
 return R->w!=NULL;
}
/* GEOMETRIC BLOCK (2026-12-05, MPI stage 1c): the slots of a block chosen by position only, without the adjacency of a
 * whole-mesh geometry (which a rank does not have). Own cells (seeds) = cells in the rectangle [lo,hi) of the periodic
 * box; material = cells whose nearest image lies within dm of the rectangle (maximum norm); exterior slots = every
 * other image within ds of the bounding box of the material positions: images of material cells are alias slots, the
 * rest prescribed samples. gfs_vp_block_depth certifies afterwards, on the geometry the block operator built, how
 * many rings separate the own cells from the nearest cell with a face to a prescribed sample. */
static int gfs_vp_block_build_geom(GfsVpRegion*R,const GfsVarPressureConfig*c,int n,const GfsVarPressureState*x,const unsigned char*seed,
 const double lo[2],const double hi[2],double dm,double ds,double h){      /* seed != NULL: the own cells are the marked ones (every cell owned once) */
 memset(R,0,sizeof(*R));R->h=h;
 R->slot=malloc((size_t)n*sizeof(int));signed char*sh=malloc((size_t)2*n);
 if(!R->slot||!sh){free(sh);gfs_vp_region_why=1;return 0;}
 double bmin[2]={HUGE_VAL,HUGE_VAL},bmax[2]={-HUGE_VAL,-HUGE_VAL};
 for(int pass=0;pass<2;pass++)for(int i=0;i<n;i++){      /* pass 0: own cells, pass 1: the material band */
  if(pass==0)R->slot[i]=-1;else if(R->slot[i]>=0)continue;
  double best=HUGE_VAL;int bs[2]={0,0};
  if(pass==0&&seed){if(!seed[i])continue;best=-1;}else
  for(int sx=-1;sx<=1;sx++)for(int sy=-1;sy<=1;sy++){
   const double px=x[i].x[0]+sx*c->L[0],py=x[i].x[1]+sy*c->L[1];
   const double dx=fmax(fmax(lo[0]-px,px-hi[0]),0),dy=fmax(fmax(lo[1]-py,py-hi[1]),0),d=(px>=lo[0]&&px<hi[0]&&py>=lo[1]&&py<hi[1])?-1:fmax(dx,dy);
   if(d<best){best=d;bs[0]=sx;bs[1]=sy;}
  }
  if(pass==0?best>=0:best>dm)continue;
  R->slot[i]=gfs_vp_region_push(R,i,pass,-1,bs[0]*c->L[0],bs[1]*c->L[1]);if(R->slot[i]<0){free(sh);gfs_vp_region_why=2;return 0;}
  sh[2*i]=(signed char)bs[0];sh[2*i+1]=(signed char)bs[1];
  for(int d=0;d<2;d++){const double p=x[i].x[d]+bs[d]*c->L[d];bmin[d]=fmin(bmin[d],p);bmax[d]=fmax(bmax[d],p);}
 }
 R->nr=R->nt;
 if(R->nr<2){free(sh);gfs_vp_region_why=3;return 0;}
 for(int i=0;i<n;i++)for(int sx=-1;sx<=1;sx++)for(int sy=-1;sy<=1;sy++){
  if(R->slot[i]>=0&&sh[2*i]==sx&&sh[2*i+1]==sy)continue;
  const double px=x[i].x[0]+sx*c->L[0],py=x[i].x[1]+sy*c->L[1];
  if(px<bmin[0]-ds||px>bmax[0]+ds||py<bmin[1]-ds||py>bmax[1]+ds)continue;
  if(gfs_vp_region_push(R,i,2,R->slot[i],sx*c->L[0],sy*c->L[1])<0){free(sh);gfs_vp_region_why=11;return 0;}
 }
 free(sh);
 return gfs_vp_region_finish(R,c,h);
}
/* rings between the own cells (depth 0) of an evaluated block and the nearest material cell that has a face to a
 * prescribed sample (or a wall); -1 on failure. Uses the geometry of the block operator. */
static int gfs_vp_block_depth(const GfsVpRegion*R){
 const int nr=R->nr;int*de=malloc((size_t)nr*sizeof(int)),*queue=malloc((size_t)nr*sizeof(int));if(!de||!queue){free(de);free(queue);return -1;}
 int fj[64];double fr[64][2];long nq=0;
 for(int q=0;q<nr;q++){de[q]=-1;const int nf=gfs_var_neighbors(R->w,q,64,fj,fr);if(nf<0||nf>64){free(de);free(queue);return -1;}
  for(int k=0;k<nf;k++){const int j=fj[k];if(j<0||(j>=nr&&R->alias[j]<0)){de[q]=0;queue[nq++]=q;break;}}}
 for(long t=0;t<nq;t++){const int q=queue[t];const int nf=gfs_var_neighbors(R->w,q,64,fj,fr);
  for(int k=0;k<nf&&k<64;k++){int j=fj[k];if(j>=nr)j=R->alias[j];if(j>=0&&j<nr&&de[j]<0){de[j]=de[q]+1;queue[nq++]=j;}}}
 int best=INT_MAX;for(int q=0;q<nr;q++)if(R->depth[q]==0)best=de[q]<0?best:(de[q]<best?de[q]:best);
 free(de);free(queue);return best;
}
/* seed[i]!=0 marks the seed cells; x = positions of the state the geometry of wg was built for */
static int gfs_vp_region_build(GfsVpRegion*R,const GfsVarPressureWorkspace*wg,const GfsVarPressureConfig*c,int n,
 const GfsVarPressureState*x,const unsigned char*seed,int rings,double h){
 memset(R,0,sizeof(*R));R->h=h;
 R->slot=malloc((size_t)n*sizeof(int));if(!R->slot){gfs_vp_region_why=1;return 0;}
 for(int i=0;i<n;i++)R->slot[i]=-1;
 for(int i=0;i<n;i++)if(seed[i]){R->slot[i]=gfs_vp_region_push(R,i,0,-1,0,0);if(R->slot[i]<0){gfs_vp_region_why=2;return 0;}}
 if(R->nt<1){gfs_vp_region_why=3;return 0;}
 int fj[64];double fr[64][2];
 /* material slots, ring by ring (the list is its own queue) */
 for(int q=0;q<R->nt;q++){
  if(R->depth[q]>=rings)continue;
  const int i=R->cell[q];const int nf=gfs_var_neighbors(wg,i,64,fj,fr);if(nf<0||nf>64){gfs_vp_region_why=4;return 0;}
  for(int k=0;k<nf;k++){
   const int j=fj[k];if(j<0&&gfs_vp_region_solid)continue;if(j<0||j>=n){gfs_vp_region_why=5;return 0;}        /* walls / exterior slots of the whole mesh: not supported in a patch */
   if(R->slot[j]>=0)continue;
   const double ox=x[i].x[0]+R->off[q][0]+fr[k][0]-x[j].x[0],oy=x[i].x[1]+R->off[q][1]+fr[k][1]-x[j].x[1];
   R->slot[j]=gfs_vp_region_push(R,j,R->depth[q]+1,-1,c->L[0]*round(ox/c->L[0]),c->L[1]*round(oy/c->L[1]));
   if(R->slot[j]<0){gfs_vp_region_why=6;return 0;}
  }
 }
 R->nr=R->nt;
 /* exterior slots: two rings around the material slots; each (cell, image) once */
 int *first=malloc((size_t)n*sizeof(int)),*next=NULL,ncap=0;if(!first){gfs_vp_region_why=7;return 0;}
 for(int i=0;i<n;i++)first[i]=-1;
 #define REGION_NEXT_GROW(Q) do{if((Q)>=ncap){int nc2=ncap?2*ncap:4096;while(nc2<=(Q))nc2*=2;int*t=realloc(next,(size_t)nc2*sizeof(int));if(!t){free(first);free(next);{gfs_vp_region_why=8;return 0;}}next=t;ncap=nc2;}}while(0)
 for(int q=0;q<R->nt;q++){
  const int dq=q<R->nr?rings:R->depth[q];
  if(q>=R->nr&&(R->alias[q]>=0||dq>=rings+2))continue;
  const int i=R->cell[q];const int nf=gfs_var_neighbors(wg,i,64,fj,fr);if(nf<0||nf>64){free(first);free(next);{gfs_vp_region_why=9;return 0;}}
  for(int k=0;k<nf;k++){
   const int j=fj[k];if(j<0&&gfs_vp_region_solid)continue;if(j<0||j>=n){free(first);free(next);{gfs_vp_region_why=10;return 0;}}
   double ox=x[i].x[0]+R->off[q][0]+fr[k][0]-x[j].x[0],oy=x[i].x[1]+R->off[q][1]+fr[k][1]-x[j].x[1];
   ox=c->L[0]*round(ox/c->L[0]);oy=c->L[1]*round(oy/c->L[1]);
   const int sj=R->slot[j];
   if(sj>=0&&fabs(R->off[sj][0]-ox)<.5*c->L[0]&&fabs(R->off[sj][1]-oy)<.5*c->L[1])continue;   /* the material slot itself */
   int found=0;
   for(int e=first[j];e>=0&&!found;e=next[e])found=fabs(R->off[e][0]-ox)<.5*c->L[0]&&fabs(R->off[e][1]-oy)<.5*c->L[1];
   if(found)continue;
   const int e=gfs_vp_region_push(R,j,q<R->nr?rings+1:dq+1,sj>=0?sj:-1,ox,oy);if(e<0){free(first);free(next);{gfs_vp_region_why=11;return 0;}}
   REGION_NEXT_GROW(e);next[e]=first[j];first[j]=e;
  }
 }
 #undef REGION_NEXT_GROW
 free(first);free(next);
 /* the clip by the solid works on absolute positions: no slot that is a periodic image may belong to a cell at the solid */
 if(gfs_vp_region_solid)for(int q=0;q<R->nt;q++)if((R->off[q][0]!=0||R->off[q][1]!=0)&&fabs(x[R->cell[q]].x[0]-2.5)<1&&fabs(x[R->cell[q]].x[1]-2.)<1){gfs_vp_region_why=13;return 0;}
 return gfs_vp_region_finish(R,c,h);
}
/* evaluate the patch for the global state cur (positions wrapped in the box); rates of the material slots in R->r */
/* GFS_VAR_GEN_DRIFT=1 (TEST 2026-12-07): generator velocity correction G_i (x_i - c_i) of the last evaluation of each cell */
extern int gfs_var_generator_drift(const GfsVarPressureWorkspace*,int,double(*)[2]);
static double (*gfs_vp_gd)[2]=NULL;static int gfs_vp_gd_n=0;
static int gfs_vp_gd_on(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_GEN_DRIFT"),*q=getenv("GFS_VAR_SITE_NORM");v=(e&&!strcmp(e,"1"))||(q&&!strcmp(q,"1"));}return v;}
static void gfs_vp_gd_size(int n){if(n>gfs_vp_gd_n){gfs_vp_gd=realloc(gfs_vp_gd,(size_t)n*sizeof(*gfs_vp_gd));if(!gfs_vp_gd){gfs_vp_gd_n=0;return;}for(int i=gfs_vp_gd_n;i<n;i++)gfs_vp_gd[i][0]=gfs_vp_gd[i][1]=0;gfs_vp_gd_n=n;}}
static int gfs_vp_region_evaluate(GfsVpRegion*R,const GfsVarPressureConfig*c,GfsVarPressureState*cur,double horizon){
 for(int q=0;q<R->nt;q++){
  const int i=R->cell[q];GfsVarPressureState t=cur[i];
  for(int d=0;d<2;d++){
   double p=t.x[d]+R->off[q][d];
   t.x[d]=p;
  }
  R->sites[q]=t;
 }
 for(int q=0;q<R->nr;q++)R->s[q]=R->sites[q];
 if(!gfs_var_pressure_region(R->w,R->nt,R->sites,R->alias,R->h)){gfs_vp_region_why=21;return 0;}
 gfs_var_pressure_region_solid(R->w,gfs_vp_region_solid);
 gfs_var_face_horizon(R->w,horizon);
 if(R->re){double*dd=gfs_vp_region_dye?malloc((size_t)R->nr*sizeof(double)):NULL;if(!dd)return 0;
  for(int q=0;q<R->nr;q++)dd[q]=gfs_vp_region_dye[R->cell[q]];
  const int okd=gfs_var_pressure_set_dye(R->w,dd);free(dd);if(!okd){gfs_vp_region_why=22;return 0;}}
 const int ok=gfs_var_pressure_evaluate(R->w,R->s,R->r,&R->audit);
 if(ok)for(int q=0;q<R->nr;q++){const int i=R->cell[q];const double x0=cur[i].x[0],x1=cur[i].x[1];cur[i]=R->s[q];cur[i].x[0]=x0;cur[i].x[1]=x1;}
 if(ok&&gfs_vp_gd_on()){double(*t)[2]=malloc((size_t)(R->nr+1)*sizeof(*t));
  if(t){const int m=gfs_var_generator_drift(R->w,R->nr,t);for(int q=0;q<R->nr&&q<m;q++){const int i=R->cell[q];if(i>=0&&i<gfs_vp_gd_n){gfs_vp_gd[i][0]=t[q][0];gfs_vp_gd[i][1]=t[q][1];}}free(t);}}
 (void)c;
 return ok;
}
/* a generator wrapped by the box since the patch was built: keep its slot continuous */
static void gfs_vp_region_wrapped(GfsVpRegion*R,const GfsVarPressureConfig*c,int cell,int d,double jump){
 for(int q=0;q<R->nt;q++)if(R->cell[q]==cell)R->off[q][d]-=jump;
 (void)c;
}
/* GFS_VAR_REGION_TEST=<rings>: DIAGNOSTIC. A patch around the cell with the smallest step bound (seeds = that cell and
 * its neighbours to 3 rings) against the whole-mesh evaluation r0 of the same state. */
static void gfs_vp_region_test(const GfsVarPressureWorkspace*wg,const GfsVarPressureConfig*c,int n,const GfsVarPressureState*b,const GfsVarPressureRate*r0,const double*bound){
 const char*e=getenv("GFS_VAR_REGION_TEST");if(!e)return;
 static long calls=0;if(calls++%50)return;
 const int rings=atoi(e)>0?atoi(e):4;
 int at=0;for(int i=1;i<n;i++)if(bound[i]<bound[at])at=i;
 unsigned char*seed=calloc((size_t)n,1);int *dep=malloc((size_t)n*sizeof(int));if(!seed||!dep){free(seed);free(dep);return;}
 for(int i=0;i<n;i++)dep[i]=-1;
 int fj[64];double fr[64][2];int *queue=malloc((size_t)n*sizeof(int)),qh=0,qt=0;
 dep[at]=0;queue[qt++]=at;
 while(qh<qt){const int i=queue[qh++];seed[i]=1;if(dep[i]>=3)continue;const int nf=gfs_var_neighbors(wg,i,64,fj,fr);for(int k=0;k<nf&&k<64;k++){const int j=fj[k];if(j>=0&&j<n&&dep[j]<0){dep[j]=dep[i]+1;queue[qt++]=j;}}}
 free(queue);free(dep);
 GfsVpRegion R;const double h=sqrt(c->L[0]*c->L[1]/n);
 GfsVarPressureState*cur=malloc((size_t)n*sizeof(*cur));
 /* GFS_VAR_REGION_RE=1: the region carries the GFS_MATERIAL_REYNOLDS physics (block evaluation); the dye rates are compared too */
 double*dye=NULL,*dr0=NULL,*dr1=NULL;
 {const char*re=getenv("GFS_VAR_REGION_RE");
  if(re&&!strcmp(re,"1")){dye=malloc((size_t)n*sizeof(double));dr0=malloc((size_t)n*sizeof(double));dr1=malloc((size_t)n*sizeof(double));
   if(dye&&dr0&&dr1&&gfs_var_pressure_get_dye((GfsVarPressureWorkspace*)wg,dye)&&gfs_var_pressure_get_dye_rate((GfsVarPressureWorkspace*)wg,dr0)){gfs_vp_region_re=1;gfs_vp_region_dye=dye;}}}
 const int built=cur&&gfs_vp_region_build(&R,wg,c,n,b,seed,rings,h);gfs_vp_region_re=0;
 if(built){
  memcpy(cur,b,(size_t)n*sizeof(*cur));
  const double t0=omp_get_wtime();
  const int ok=gfs_vp_region_evaluate(&R,c,cur,0);
  const double t1=omp_get_wtime();
  fprintf(stderr,"[REGION_TEST] seed cell %d bound %.4g rings %d material %d slots %d ok %d failure %d seconds %.4g\n",at,bound[at],rings,R.nr,R.nt,ok,R.audit.failure,t1-t0);
  if(ok){
   double fs=0,ws=0;for(int i=0;i<n;i++){fs=fmax(fs,hypot(r0[i].force[0],r0[i].force[1]));ws=fmax(ws,fabs(r0[i].Wdot));}
   for(int dq=0;dq<=rings;dq++){
    double df=0,dw=0,dv=0,dk=0,vs=0,ks=0,dd=0,ds=0,dh=0,hs=0;int cnt=0;
    if(R.re&&gfs_var_pressure_get_dye_rate(R.w,dr1))for(int q=0;q<R.nr;q++)if(R.depth[q]==dq){const int i=R.cell[q];dd=fmax(dd,fabs(dr1[q]-dr0[i]));ds=fmax(ds,fabs(dr0[i]));
     dh=fmax(dh,fabs(R.r[q].heat-r0[i].heat));hs=fmax(hs,fabs(r0[i].heat));}
    if(R.re)fprintf(stderr,"[REGION_TEST]  ring %d |d dye rate|/max(ring) %.3e |d heat|/max(ring) %.3e\n",dq,ds>0?dd/ds:0,hs>0?dh/hs:0);
    for(int q=0;q<R.nr;q++)if(R.depth[q]==dq){const int i=R.cell[q];cnt++;
     df=fmax(df,hypot(R.r[q].force[0]-r0[i].force[0],R.r[q].force[1]-r0[i].force[1]));dw=fmax(dw,fabs(R.r[q].Wdot-r0[i].Wdot));
     dv=fmax(dv,fabs(R.r[q].Vdot-r0[i].Vdot));dk=fmax(dk,fabs(R.r[q].Kdot-r0[i].Kdot));vs=fmax(vs,fabs(r0[i].Vdot));ks=fmax(ks,fabs(r0[i].Kdot));}
    fprintf(stderr,"[REGION_TEST]  ring %d cells %d max |dF|/Fmax %.3e |dWdot|/Wdotmax %.3e |dVdot|/Vdotmax(ring) %.3e |dKdot|/Kdotmax(ring) %.3e\n",dq,cnt,df/fs,dw/ws,vs>0?dv/vs:0,ks>0?dk/ks:0);
   }
  }
 }
 gfs_vp_region_dye=NULL;free(dye);free(dr0);free(dr1);
 gfs_vp_region_free(&R);free(cur);free(seed);
}

/* GFS_VAR_BLOCK_TEST=<bx>x<by> (DIAGNOSTIC, 2026-12-05, MPI stage 1b): the whole mesh evaluated as bx*by blocks. A block
 * = the cells of one rectangle of the box (seeds) + GFS_VAR_BLOCK_TEST_RINGS (12) rings of material + 2 sample rings,
 * with the GFS_MATERIAL_REYNOLDS physics. The rates of the seeds are compared with the whole-mesh evaluation r0 of the
 * same state; the times show the cost of the halo. This is what one MPI rank would evaluate. */
static void gfs_vp_block_test(const GfsVarPressureWorkspace*wg,const GfsVarPressureConfig*c,int n,const GfsVarPressureState*b,const GfsVarPressureRate*r0){
 const char*e=getenv("GFS_VAR_BLOCK_TEST");if(!e)return;
 static long calls=0;if(calls++%50)return;
 int bx=1,by=1;if(sscanf(e,"%dx%d",&bx,&by)<2){bx=1;by=atoi(e);}if(bx<1||by<1||bx*by<2)return;
 const char*er=getenv("GFS_VAR_BLOCK_TEST_RINGS");const int rings=er&&atoi(er)>0?atoi(er):12;
 const char*eg=getenv("GFS_VAR_BLOCK_TEST_GEOM");const double gf=eg?atof(eg):0;      /* >0: blocks by position, band = gf * rings * mean spacing */
 unsigned char*seed=malloc((size_t)n);GfsVarPressureState*cur=malloc((size_t)n*sizeof(*cur));
 double*dye=malloc((size_t)n*sizeof(double)),*dr0=malloc((size_t)n*sizeof(double)),*dr1=malloc((size_t)n*sizeof(double));
 if(!seed||!cur||!dye||!dr0||!dr1){free(seed);free(cur);free(dye);free(dr0);free(dr1);return;}
 const int re=gfs_var_pressure_get_dye((GfsVarPressureWorkspace*)wg,dye)&&gfs_var_pressure_get_dye_rate((GfsVarPressureWorkspace*)wg,dr0);
 double fs=0,ws=0,vs=0,ks=0,hs=0,ds=0;
 for(int i=0;i<n;i++){fs=fmax(fs,hypot(r0[i].force[0],r0[i].force[1]));ws=fmax(ws,fabs(r0[i].Wdot));vs=fmax(vs,fabs(r0[i].Vdot));ks=fmax(ks,fabs(r0[i].Kdot));hs=fmax(hs,fabs(r0[i].heat));if(re)ds=fmax(ds,fabs(dr0[i]));}
 const double h=sqrt(c->L[0]*c->L[1]/n);double tb=0,te=0,DF=0,DW=0,DV=0,DK=0,DH=0,DD=0;long slots=0,mats=0;int fails=0;
 for(int k=0;k<bx*by;k++){
  int own=0;
  for(int i=0;i<n;i++){int ix=(int)floor(b[i].x[0]/c->L[0]*bx),iy=(int)floor(b[i].x[1]/c->L[1]*by);ix=ix<0?0:ix>=bx?bx-1:ix;iy=iy<0?0:iy>=by?by-1:iy;seed[i]=(unsigned char)(ix+bx*iy==k);own+=seed[i];}
  GfsVpRegion R;const double t0=omp_get_wtime();
  const double lo[2]={(k%bx)*c->L[0]/bx,(k/bx)*c->L[1]/by},hi[2]={(k%bx+1)*c->L[0]/bx,(k/bx+1)*c->L[1]/by};
  gfs_vp_region_re=re;gfs_vp_region_dye=dye;
  const int built=gf>0?gfs_vp_block_build_geom(&R,c,n,b,seed,lo,hi,gf*rings*h,gf*3*h,h):gfs_vp_region_build(&R,wg,c,n,b,seed,rings,h);gfs_vp_region_re=0;
  const double t1=omp_get_wtime();
  if(!built){fprintf(stderr,"[BLOCK_TEST] block %d own %d: build failed (why %d)\n",k,own,gfs_vp_region_why);gfs_vp_region_free(&R);fails++;continue;}
  memcpy(cur,b,(size_t)n*sizeof(*cur));
  const int ok=gfs_vp_region_evaluate(&R,c,cur,0);
  const double t2=omp_get_wtime();
  double df=0,dw=0,dv=0,dk=0,dh=0,dd=0;
  if(ok){const int rd=re&&gfs_var_pressure_get_dye_rate(R.w,dr1);
   for(int q=0;q<R.nr;q++)if(R.depth[q]==0){const int i=R.cell[q];
    df=fmax(df,hypot(R.r[q].force[0]-r0[i].force[0],R.r[q].force[1]-r0[i].force[1]));dw=fmax(dw,fabs(R.r[q].Wdot-r0[i].Wdot));
    dv=fmax(dv,fabs(R.r[q].Vdot-r0[i].Vdot));dk=fmax(dk,fabs(R.r[q].Kdot-r0[i].Kdot));dh=fmax(dh,fabs(R.r[q].heat-r0[i].heat));
    if(rd)dd=fmax(dd,fabs(dr1[q]-dr0[i]));}}
  else fails++;
  if(gf>0)fprintf(stderr,"[BLOCK_TEST] block %d rings from the own cells to the open edge: %d\n",k,ok?gfs_vp_block_depth(&R):-1);
  fprintf(stderr,"[BLOCK_TEST] block %d own %d material %d slots %d build %.4g s evaluate %.4g s ok %d failure %d | dF %.2e dWdot %.2e dVdot %.2e dKdot %.2e dheat %.2e ddye %.2e (of the whole-mesh maxima)\n",
   k,own,R.nr,R.nt,t1-t0,t2-t1,ok,R.audit.failure,fs>0?df/fs:0,ws>0?dw/ws:0,vs>0?dv/vs:0,ks>0?dk/ks:0,hs>0?dh/hs:0,ds>0?dd/ds:0);
  tb+=t1-t0;te+=t2-t1;slots+=R.nt;mats+=R.nr;DF=fmax(DF,df);DW=fmax(DW,dw);DV=fmax(DV,dv);DK=fmax(DK,dk);DH=fmax(DH,dh);DD=fmax(DD,dd);
  gfs_vp_region_free(&R);
 }
 fprintf(stderr,"[BLOCK_TEST] %dx%d blocks rings %d cells %d: material %ld (%.3f n) slots %ld (%.3f n) build %.4g s evaluate %.4g s fails %d | max dF %.2e dWdot %.2e dVdot %.2e dKdot %.2e dheat %.2e ddye %.2e\n",
  bx,by,rings,n,mats,(double)mats/n,slots,(double)slots/n,tb,te,fails,fs>0?DF/fs:0,ws>0?DW/ws:0,vs>0?DV/vs:0,ks>0?DK/ks:0,hs>0?DH/hs:0,ds>0?DD/ds:0);
 gfs_vp_region_dye=NULL;free(seed);free(cur);free(dye);free(dr0);free(dr1);
}
