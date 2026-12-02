/* Use the exact tangent of the nearest-distance ceiling. At an equal
 * distance the earliest approaching neighbor controls the directional
 * derivative. Equal slopes share its adjoint without an ordering bias. */
static int motion_cache_nearest(GfsVarPressureWorkspace *w,int i,const GfsFvGeometry *g,double dist){
 MotionNeighbors *row=w->motion_neighbors+i;int count=0;
 for(int k=0;k<g->faces;k++)if(!interval_open(w,g->face+k) && fabs(g->face[k].distance-dist)<=16*DBL_EPSILON*dist)count++;
 row->count=count;
 if(count<=1)return count==1;
 if(count>row->capacity){
  MotionNeighbor *p=realloc(row->edges,(size_t)count*sizeof(*p));if(!p)return 0;
  row->edges=p;row->capacity=count;
 }
 int j=0;
 for(int k=0;k<g->faces;k++){
  const GfsFvNativeFace*f=g->face+k;if(interval_open(w,f) || fabs(f->distance-dist)>16*DBL_EPSILON*dist)continue;
  row->edges[j].owner=f->j;row->edges[j].mirror=f->mirror;
  for(int d=0;d<2;d++)row->edges[j].grad[d]=2*w->c.pair_limit*f->r[d];
  j++;
 }
 return 1;
}
