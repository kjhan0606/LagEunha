/* Boundary adapter only: original Voro2D_FindVCPowerStrict and original
 * stationary-cylinder polygon subtraction, with the existing native stream.
 * No Riemann operator and no independently moving wall/image generators. */
#include "gfs_fixed_cylinder_contact.h"
int gfs_var_pressure_cylinder(GfsVarPressureWorkspace*w,int nt,
 const GfsVarPressureState*sites,const int*alias,double h){
 if(!w||nt<=w->c.n||!sites||!alias||!(h>0)||w->c.gravity[0]!=0||w->c.gravity[1]!=0)return 0;
 {int sbad=0;
  #pragma omp parallel for schedule(static) reduction(|:sbad) if(nt>4096)
  for(int j=0;j<nt;j++)if(alias[j]>=w->c.n||!isfinite(sites[j].x[0])||!isfinite(sites[j].x[1])||
    !(sites[j].m>0)||!(sites[j].V>0)||!(sites[j].P>0))sbad=1;
  if(sbad)return 0;}
 /* Only prescribed geometry/alias changes invalidate geometry caches.
  * The owned x/W equality checks remain in vp_geometry and vp_closure.
  * Boundary pressure and velocity are always recopied and reevaluated. */
 int changed=!w->cylinder||w->nt!=nt||w->h!=h,weight_changed=changed;
 if(!changed)for(int j=w->c.n;j<nt;j++){
  if(alias[j]!=w->alias[j]){changed=1;break;}
  int a=alias[j];
  for(int d=0;d<2;d++){
   double old=a<0?w->sites[j].x[d]:w->sites[j].x[d]-w->sites[a].x[d];
   double now=a<0?sites[j].x[d]:sites[j].x[d]-sites[a].x[d];
   if(old!=now)changed=1;
  }
  if(a<0&&sites[j].W!=w->sites[j].W)weight_changed=1;
 }
 if(w->nt!=nt){w->sites=fv_memory(w->sites,nt*sizeof(*sites));w->alias=fv_memory(w->alias,nt*sizeof(int));}
 if(nt>4096){
  #pragma omp parallel for schedule(static)
  for(int j=0;j<nt;j++){memcpy(w->sites+j,sites+j,sizeof(*sites));w->alias[j]=alias[j];}
 }else{memcpy(w->sites,sites,nt*sizeof(*sites));memcpy(w->alias,alias,nt*sizeof(int));}
 w->nt=nt;w->h=h;w->cylinder=1;
 if(changed)w->geometry_valid=w->nearest_valid=0;
 else if(weight_changed)w->geometry_valid=0;
 return 1;
}
/* Region mode (2026-11-28, block steps with an active set): the same exterior-sample machinery without the solid
 * body. Slots [0,n) are the cells of a patch of a larger mesh, later slots are images of patch cells (alias>=0) or
 * prescribed samples = the cells around the patch with their current state. */
int gfs_var_pressure_region(GfsVarPressureWorkspace*w,int nt,const GfsVarPressureState*sites,const int*alias,double h){
 if(!gfs_var_pressure_cylinder(w,nt,sites,alias,h))return 0;
 w->noclip=1;return 1;
}
/* 2026-12-04: a patch of a mesh that has the solid body. The slots keep the absolute positions of their cells, so the
 * same clip gives the patch cells the wall faces they have in the whole mesh; the patch stays an open system. */
void gfs_var_pressure_region_solid(GfsVarPressureWorkspace*w,int on){if(w)w->region_solid=on!=0;}
/* faces of cell i of the last geometry: neighbour index (<0 wall, >=n exterior slot) and separation vector */
int gfs_var_neighbors(const GfsVarPressureWorkspace*w,int i,int cap,int*j,double(*r)[2]){
 if(w&&w->adj_off&&i>=0&&i<w->c.n){      /* imported face lists (vp_import.inc) */
  const long o=w->adj_off[i];const int nf=(int)(w->adj_off[i+1]-o);
  for(int k=0;k<nf&&k<cap;k++){j[k]=w->adj_j[o+k];r[k][0]=w->adj_r[o+k][0];r[k][1]=w->adj_r[o+k][1];}
  return nf;
 }
 if(!w||!w->mesh.geometry||i<0||i>=w->c.n)return -1;
 const GfsFvGeometry*g=w->mesh.geometry+i;
 for(int k=0;k<g->faces&&k<cap;k++){j[k]=g->face[k].mirror&&g->face[k].j==i?-1:g->face[k].j;r[k][0]=g->face[k].r[0];r[k][1]=g->face[k].r[1];}
 int nf=g->faces;
 if(w->hid_n&&i<w->hid_cap)for(int q=0;q<w->hid_n[i];q++){if(nf<cap){j[nf]=w->hid_j[i][q];r[nf][0]=w->hid_r[i][q][0];r[nf][1]=w->hid_r[i][q][1];}nf++;}
 return nf;
}
void gfs_var_pressure_boundary_audit(const GfsVarPressureWorkspace*w,GfsVarPressureBoundaryAudit*a){if(w&&a)*a=w->boundary;}
/* diagnostic of a failed clip: 1 measure, 2 zero-length edge, 3 generator not on the fluid side of a wall
 * facet (value = twice its signed distance), 4 volume mismatch (value) */
static _Thread_local int vp_clip_reason=0;static _Thread_local double vp_clip_value=0;
static int vp_patch_hidden(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_PATCH_HIDDEN");v=e&&!strcmp(e,"1");}return v;}
static int vp_cylinder_clip(GfsVarPressureWorkspace*w,int i){
 GfsFvGeometry*g=w->mesh.geometry+i;
 double x=w->mesh.cell[i].q[0],y=w->mesh.cell[i].q[1],radius=0;
 for(int k=0;k<g->faces;k++)radius=fmax(radius,hypot(g->face[k].centroid[0],g->face[k].centroid[1])+.5*g->face[k].area);
 if(x+radius<2||x-radius>3||y+radius<1.5||y-radius>2.5)return 0;
 int np=g->faces,ok=0;GfsFvNativeFace*old=malloc(np*sizeof(*old));
 double*mem=malloc(5*(size_t)np*sizeof(double));int*tag=malloc(np*sizeof(int));
 if(!old||!mem||!tag)goto done;
 memcpy(old,g->face,np*sizeof(*old));
 double*px=mem,*py=px+np,*nx=py+np,*ny=nx+np,*plane=ny+np;
 double sx[GFS_FIXED_CYLINDER_N],sy[GFS_FIXED_CYLINDER_N];
 for(int k=0;k<GFS_FIXED_CYLINDER_N;k++){sx[k]=gfs_fixed_cylinder_x[k]-x;sy[k]=gfs_fixed_cylinder_y[k]-y;}
 for(int k=0;k<np;k++){
  GfsFvNativeFace*f=old+k;tag[k]=k;
  px[k]=f->centroid[0]+.5*f->area*f->normal[1];py[k]=f->centroid[1]-.5*f->area*f->normal[0];
  nx[k]=f->r[0];ny[k]=f->r[1];
  if(vp_box_face(f)){
   nx[k]=f->normal[0];ny[k]=f->normal[1];plane[k]=2.5*w->h;
  }else{
   /* prescribed samples always carry their own weight: the zero-weight nearest pre-build of the 2026-11-20
    * library (the only place that set nearest_valid) does not exist in this operator */
   int j=f->j;double Wj=j<w->c.n?w->mesh.cell[j].W:w->sites[j].W;
   plane[k]=.5*(f->distance*f->distance+w->mesh.cell[i].W-Wj);
  }
 }
 GfsSolidSupports2D support={nx,ny,plane};GfsSolidMeasure2D measure;
 if(!gfs_solid_measure_supports(np,px,py,tag,GFS_FIXED_CYLINDER_N,sx,sy,&measure,&support)){vp_clip_reason=1;goto done;}
 g->faces=g->points=0;GfsSolidIterator2D it={0};GfsSolidSegment2D edge;
 const double node[3]={-sqrt(.6),0,sqrt(.6)},weight[3]={5./9,8./9,5./9};
 while(gfs_solid_next_supports(np,px,py,tag,GFS_FIXED_CYLINDER_N,sx,sy,&it,&edge,&support)){
  double dx=edge.bx-edge.ax,dy=edge.by-edge.ay,A=hypot(dx,dy);
  if(!(A>0)){vp_clip_reason=2;goto done;}GfsFvNativeFace*f=fv_face(g);int wall_sign=1;
  if(edge.neighbor>=0){GfsFvNativeFace*src=old+edge.neighbor;f->j=src->j;f->mirror=src->mirror;memcpy(f->r,src->r,sizeof(f->r));}
  else{
   f->j=edge.neighbor;
   /* Wall r is used ONLY for the original mirrored-AV CFL/normal. It is
    * deliberately excluded from the geometric B and J derivatives. */
   double mx=.5*(edge.ax+edge.bx),my=.5*(edge.ay+edge.by),distance=2*(mx*dy-my*dx)/A;
   /* A flattened wall cell can reach facets whose line passes on the fluid side of its generator
    * (signed distance < 0; the generator is still outside the convex solid). The mirror image across that
    * line is the same construction with a signed distance; only the outward normal must not follow the
    * sign (restored after fv_finish_face). */
   if(distance==0||!isfinite(distance)){vp_clip_reason=3;vp_clip_value=distance;goto done;}
   f->r[0]=distance*dy/A;f->r[1]=-distance*dx/A;wall_sign=distance<0?-1:1;
  }
  for(int q=0;q<3;q++){
   double p[3]={.5*((1-node[q])*edge.ax+(1+node[q])*edge.bx),.5*((1-node[q])*edge.ay+(1+node[q])*edge.by),0};
   fv_point(g,f,p,.5*A*weight[q]);
  }
  fv_finish_face(g,f,2);
  if(wall_sign<0){f->normal[0]=-f->normal[0];f->normal[1]=-f->normal[1];}
 }
 if(fv_cell_moments(g,2)||fabs(g->V/measure.volume-1)>1e-10){vp_clip_reason=4;vp_clip_value=g->V/measure.volume-1;goto done;}
 g->V=measure.volume;g->centroid[0]=measure.cx;g->centroid[1]=measure.cy;ok=1;
 /* GFS_VAR_PATCH_HIDDEN=1 (v256, default off): the neighbours of the unclipped cell whose faces were removed by the clip
  * (they lie inside the solid) still bound the cell where its unclipped polygon passes through the solid. A patch of the
  * local ticks builds its cells unclipped from its own slots and clips them afterwards; without these neighbours a wall
  * cell of a patch can extend through the solid and keep fluid area that the whole mesh gives to other cells (traced
  * 2026-12-08: patch volume 36x the whole-mesh volume of the same state). They are recorded here, in the whole mesh,
  * and gfs_var_neighbors lists them, so the patch takes them as cells or samples. */
 if(vp_patch_hidden()&&!w->noclip&&w->hid_n&&i<w->hid_cap){int c=0;
  for(int k=0;k<np;k++){const int j=old[k].j;if(j<0||j>=w->c.n||old[k].mirror)continue;
   int kept=0;for(int q=0;q<g->faces;q++)if(g->face[q].j==j){kept=1;break;}
   if(!kept&&c<16){w->hid_j[i][c]=j;w->hid_r[i][c][0]=old[k].r[0];w->hid_r[i][c][1]=old[k].r[1];c++;}}
  w->hid_n[i]=c;}
 done:free(old);free(mem);free(tag);return !ok;
}
static void vp_cylinder_grid_free(VpCylinderGrid*g){
 free(g->mesh.cell);free(g->head);free(g->next);free(g->x);
 for(int t=0;t<g->work_count;t++){
  NativeWork*w=g->work+t;free(w->p2);free(w->s2);free(w->corner);
  free(w->parent);free(w->mirror);free(w->rel);free(w->used);
 }
 free(g->work);memset(g,0,sizeof(*g));
}
/* Positions, bin membership and per-thread geometry scratch are immutable
 * during the weight Newton solve. Reuse them only at exactly equal x/h. */
static void vp_cylinder_grid_prepare(GfsVarPressureWorkspace*w,const GfsVarPressureState*s){
 VpCylinderGrid*g=&w->cylinder_grid;int n=w->c.n,nt=w->nt;
 if(g->nt!=nt){
  g->mesh.cell=fv_memory(g->mesh.cell,(size_t)nt*sizeof(*g->mesh.cell));
  memset(g->mesh.cell,0,(size_t)nt*sizeof(*g->mesh.cell));
  g->x=fv_memory(g->x,(size_t)nt*sizeof(*g->x));memset(g->x,0,(size_t)nt*sizeof(*g->x));
  g->next=fv_memory(g->next,nt*sizeof(int));g->nt=nt;g->valid=0;
 }
 int same=g->valid&&g->h==w->h;
 for(int j=0;j<nt&&same;j++){
  int a=j<n?j:w->alias[j];
  for(int d=0;d<2;d++){
   double x=j<n?s[j].x[d]:(a>=0?s[a].x[d]+(w->sites[j].x[d]-w->sites[a].x[d]):w->sites[j].x[d]);
   if(g->x[j][d]!=x)same=0;
  }
 }
 if(!same){
  double lo[2]={HUGE_VAL,HUGE_VAL},hi[2]={-HUGE_VAL,-HUGE_VAL};
  for(int j=0;j<nt;j++){
   int a=j<n?j:w->alias[j];
   for(int d=0;d<2;d++){
    double x=j<n?s[j].x[d]:(a>=0?s[a].x[d]+(w->sites[j].x[d]-w->sites[a].x[d]):w->sites[j].x[d]);
    g->mesh.cell[j].q[d]=g->x[j][d]=x;lo[d]=fmin(lo[d],x);hi[d]=fmax(hi[d],x);
   }
  }
  int total=1;g->nc[2]=1;g->cw[2]=1;
  for(int d=0;d<2;d++){
   g->mesh.lo[d]=lo[d]-8*w->h;g->mesh.L[d]=hi[d]-lo[d]+16*w->h;
   g->nc[d]=(int)floor(g->mesh.L[d]/(2*w->h));if(g->nc[d]<1)g->nc[d]=1;
   g->cw[d]=g->mesh.L[d]/g->nc[d];total*=g->nc[d];
  }
  if(total!=g->total){g->head=fv_memory(g->head,total*sizeof(int));g->total=total;}
  for(int k=0;k<total;k++)g->head[k]=-1;
  for(int j=0;j<nt;j++){
   int c[2];for(int d=0;d<2;d++)c[d]=(int)floor((g->x[j][d]-g->mesh.lo[d])/g->cw[d]);
   int at=c[0]+g->nc[0]*c[1];g->next[j]=g->head[at];g->head[at]=j;
  }
  g->h=w->h;g->valid=1;
 }
 int threads=omp_get_max_threads();
 if(threads>g->work_count){
  g->work=fv_memory(g->work,threads*sizeof(*g->work));
  memset(g->work+g->work_count,0,(threads-g->work_count)*sizeof(*g->work));
  for(int t=g->work_count;t<threads;t++)g->work[t].corner=fv_memory(NULL,FV_VERTEX_CAP*sizeof(*g->work[t].corner));
  g->work_count=threads;
 }
 g->mesh.n=nt;g->mesh.dim=2;g->mesh.bc[0]=g->mesh.bc[1]=GFS_FV_REFLECT;
}
/* v217 (2026-12-06): for a patch of the local ticks (few cells in a box grid that spans all its slots) the weight bound
 * of fv_boxw_build is filled only for the boxes that the cell construction reads (the box of each cell 0..nq-1, as
 * fv_native_cell computes it): the largest weight in the (2k+1)^2 window of boxes, clipped or wrapped like the separable
 * passes of fv_boxw_build, which is the same number (a maximum). Other entries are not read. */
static double*vp_boxw_build_cells(const GfsFvMesh*m,const int nc[3],const int*head,const int*next,int nq,const double(*x)[3],const double*cw){
 const long total=(long)nc[0]*nc[1]*nc[2];
 double*out=fv_memory(NULL,3*(size_t)total*sizeof(double));
 for(int i=0;i<nq;i++){
  int ci[2];for(int a=0;a<2;a++){ci[a]=(int)floor((x[i][a]-m->lo[a])/cw[a]);if(ci[a]>=nc[a])ci[a]=nc[a]-1;if(ci[a]<0)ci[a]=0;}
  const long box=(long)ci[1]*nc[0]+ci[0];
  for(int k=1;k<=3;k++){
   double mx=-HUGE_VAL;
   for(int db=-k;db<=k;db++){
    int jb=ci[1]+db;if(m->bc[1]==GFS_FV_PERIODIC)jb=((jb%nc[1])+nc[1])%nc[1];else if(jb<0||jb>=nc[1])continue;
    for(int da=-k;da<=k;da++){
     int ja=ci[0]+da;if(m->bc[0]==GFS_FV_PERIODIC)ja=((ja%nc[0])+nc[0])%nc[0];else if(ja<0||ja>=nc[0])continue;
     for(int j=head[(long)jb*nc[0]+ja];j>=0;j=next[j])if(m->cell[j].W>mx)mx=m->cell[j].W;
    }
   }
   out[(k-1)*total+box]=mx;
  }
 }
 return out;
}
static int vp_cylinder_geometry(GfsVarPressureWorkspace*w,const GfsVarPressureState*s,const double*W){
 int n=w->c.n,nt=w->nt,bad=0,maximum=0;double Wmax=-HUGE_VAL;
 vp_cylinder_grid_prepare(w,s);VpCylinderGrid*grid=&w->cylinder_grid;
 GfsFvMesh m=grid->mesh;int*nc=grid->nc,*head=grid->head,*next=grid->next;
 double*cw=grid->cw;double(*x)[3]=grid->x;
 for(int j=0;j<nt;j++){
  int a=j<n?j:w->alias[j];
  m.cell[j].W=a>=0?W[a]:w->sites[j].W;Wmax=fmax(Wmax,m.cell[j].W);
 }
 if(!w->mesh.geometry)w->mesh.geometry=calloc(n,sizeof(*w->mesh.geometry));m.geometry=w->mesh.geometry;
 if(vp_patch_hidden()&&!w->noclip){if(w->hid_cap<n){free(w->hid_n);free(w->hid_j);free(w->hid_r);w->hid_n=malloc((size_t)n*sizeof(int));w->hid_j=malloc((size_t)n*sizeof(*w->hid_j));w->hid_r=malloc((size_t)n*sizeof(*w->hid_r));w->hid_cap=w->hid_n&&w->hid_j&&w->hid_r?n:0;}
  if(w->hid_n)memset(w->hid_n,0,(size_t)w->hid_cap*sizeof(int));}
 double*boxw=!fv_localw_on()?NULL:((long)n*64<(long)grid->total?vp_boxw_build_cells(&m,nc,head,next,n,(const double(*)[3])x,cw):fv_boxw_build(&m,nc,head,next));
 fv_boxw=boxw;fv_boxw_total=grid->total;   /* distance-resolved weight bound */
/* 2026-12-06 (v213): a patch of the local ticks (n <= 1024) is built in parallel too, one cell per chunk; the cells are
  * independent and the reductions are maxima, so the geometry is bit-identical with the serial build */
 const int vp_geo_chunk=n>1024?32:1;
#pragma omp parallel if(n>16) reduction(max:bad,maximum)
 {
  NativeWork*work=grid->work+omp_get_thread_num();
#pragma omp for schedule(dynamic,vp_geo_chunk)
  for(int i=0;i<n;i++){
   if(fv_native_cell(&m,i,work,nc,cw,head,next,x,Wmax,&maximum,NULL)){
    #pragma omp critical
    fprintf(stderr,"[cylinder geometry] native cell %d at (%.9g,%.9g) failed\n",i,m.cell[i].q[0],m.cell[i].q[1]);
    bad=1;continue;}
   GfsFvGeometry*g=m.geometry+i;double nearest=HUGE_VAL;int at=-1,premirror=0;
   for(int k=0;k<g->faces;k++){
    GfsFvNativeFace*f=g->face+k;int j=f->j;
    if(f->mirror){
     /* 2026-12-04: a wall cell of a PATCH has no neighbours across the solid, so its unclipped cell runs through the
      * solid to the reflecting box of the patch. Those faces lie inside the solid and are removed by the clip; the
      * cell is accepted if no reflected face is left afterwards. */
     if(w->region_solid){premirror=1;continue;}
     if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4 geom] %s cell %d of %d at (%.6g,%.6g) noclip %d solid %d\n","mirror face",i,n,m.cell[i].q[0],m.cell[i].q[1],w->noclip,w->region_solid);bad=1;continue;}
    if(j>=n&&w->alias[j]>=0)f->j=w->alias[j];
    if(f->distance<nearest){nearest=f->distance;at=k;}
   }
   /* On the zero-owned-W nearest build, use the UNCLIPPED native cell.
    * External W must also be zero for a true nearest-neighbour ceiling. */
   if(!w->nearest_valid){
    if(at<0){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4 geom] %s cell %d of %d at (%.6g,%.6g) noclip %d solid %d\n","no face",i,n,m.cell[i].q[0],m.cell[i].q[1],w->noclip,w->region_solid);bad=1;continue;}GfsFvNativeFace*f=g->face+at;
    if(w->motion_neighbors && !motion_cache_nearest(w,i,g,nearest)){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4 geom] %s cell %d of %d at (%.6g,%.6g) noclip %d solid %d\n","motion cache",i,n,m.cell[i].q[0],m.cell[i].q[1],w->noclip,w->region_solid);bad=1;continue;}
    w->cap[i]=w->c.pair_limit*nearest*nearest;w->near[i]=f->j;w->mirror[i]=0;
    for(int d=0;d<2;d++)w->cx[i][d]=2*w->c.pair_limit*f->r[d];
   }
   if((!w->noclip||w->region_solid)&&vp_cylinder_clip(w,i)){
    #pragma omp critical
    fprintf(stderr,"[cylinder geometry] clip of cell %d at (%.9g,%.9g) failed: reason %d value %.6g\n",i,m.cell[i].q[0],m.cell[i].q[1],vp_clip_reason,vp_clip_value);
    bad=1;continue;}
   if(premirror){int left=0;for(int k=0;k<g->faces;k++)if(g->face[k].mirror)left=1;
    if(left){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4 geom] reflected face left after the clip, cell %d of %d at (%.6g,%.6g)\n",i,n,m.cell[i].q[0],m.cell[i].q[1]);bad=1;continue;}}
   /* Inspect the actual fluid polygon, not the part hidden inside the solid.
    * Keep the original bitwise path when the cap has no physical support. */
   if(vp_box_needed(w,i)){
    if(fv_native_cell(&m,i,work,nc,cw,head,next,x,Wmax,&maximum,NULL)){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4 geom] %s cell %d of %d at (%.6g,%.6g) noclip %d solid %d\n","box native",i,n,m.cell[i].q[0],m.cell[i].q[1],w->noclip,w->region_solid);bad=1;continue;}
    for(int k=0;k<g->faces;k++){
     GfsFvNativeFace*f=g->face+k;int j=f->j;
     if(f->mirror){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4 geom] %s cell %d of %d at (%.6g,%.6g) noclip %d solid %d\n","box mirror",i,n,m.cell[i].q[0],m.cell[i].q[1],w->noclip,w->region_solid);bad=1;}
     if(j>=n&&w->alias[j]>=0)f->j=w->alias[j];
    }
    if(vp_box_clip(w,i)||((!w->noclip||w->region_solid)&&vp_cylinder_clip(w,i))){if(getenv("GFS_VAR_FAIL4_DIAG"))fprintf(stderr,"[FAIL4 geom] %s cell %d of %d at (%.6g,%.6g) noclip %d solid %d\n","box clip",i,n,m.cell[i].q[0],m.cell[i].q[1],w->noclip,w->region_solid);bad=1;}
   }
  }
 }
 fv_boxw=NULL;free(boxw);
 return bad;
}
