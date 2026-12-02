/* A translating 5h square. This is a bounded-volume variational candidate,
 * not a claim that these supports solve a free gas-vacuum boundary PDE. */
static int vp_box_face(const GfsFvNativeFace*f){return f->j<=-1001&&f->j>=-1004;}
static int vp_box_needed(GfsVarPressureWorkspace*w,int i){
 if(!w->box_limit)return 0;GfsFvGeometry*g=w->mesh.geometry+i;double H=2.5*w->h;
 for(int k=0;k<g->faces;k++){
  GfsFvNativeFace*f=g->face+k;
  for(int sign=-1;sign<=1;sign+=2){
   if(fabs(f->centroid[0]+sign*.5*f->area*f->normal[1])>H||
      fabs(f->centroid[1]-sign*.5*f->area*f->normal[0])>H)return 1;
  }
 }
 return 0;
}
static int vp_box_clip(GfsVarPressureWorkspace*w,int i){
 if(!w->box_limit)return 0;
 GfsFvGeometry*g=w->mesh.geometry+i;double H=2.5*w->h;
 int cut=0,np=g->faces;
 for(int k=0;k<np;k++){
  GfsFvNativeFace*f=g->face+k;
  for(int sign=-1;sign<=1;sign+=2){
   double x=f->centroid[0]+sign*.5*f->area*f->normal[1];
   double y=f->centroid[1]-sign*.5*f->area*f->normal[0];
   if(fabs(x)>H||fabs(y)>H)cut=1;
  }
 }
 if(!cut)return 0;
 int cap=np+12,count=4,ok=0;
 GfsFvNativeFace*old=malloc(np*sizeof(*old));
 double(*p)[2]=malloc(cap*sizeof(*p)),(*q)[2]=malloc(cap*sizeof(*q));
 if(!old||!p||!q)goto done;
 memcpy(old,g->face,np*sizeof(*old));
 p[0][0]=-H;p[0][1]=-H;p[1][0]=H;p[1][1]=-H;
 p[2][0]=H;p[2][1]=H;p[3][0]=-H;p[3][1]=H;
 for(int k=0;k<np;k++){
  GfsFvNativeFace*f=old+k;double nx=f->normal[0],ny=f->normal[1];
  double c=nx*f->centroid[0]+ny*f->centroid[1];int out=0;
  for(int a=0;a<count;a++){
   int b=(a+1)%count;double da=nx*p[a][0]+ny*p[a][1]-c,db=nx*p[b][0]+ny*p[b][1]-c;
   if(da<=0){if(out>=cap)goto done;q[out][0]=p[a][0];q[out++][1]=p[a][1];}
   if((da<0&&db>0)||(da>0&&db<0)){
    if(out>=cap)goto done;double t=da/(da-db);
    q[out][0]=p[a][0]+t*(p[b][0]-p[a][0]);q[out++][1]=p[a][1]+t*(p[b][1]-p[a][1]);
   }
  }
  if(out<3)goto done;double(*swap)[2]=p;p=q;q=swap;count=out;
 }
 g->faces=g->points=0;
 const double node[3]={-sqrt(.6),0,sqrt(.6)},weight[3]={5./9,8./9,5./9};
 for(int k=0;k<count;k++){
  int b=(k+1)%count;double dx=p[b][0]-p[k][0],dy=p[b][1]-p[k][1],A=hypot(dx,dy);
  if(!(A>0))continue;
  double mx=.5*(p[b][0]+p[k][0]),my=.5*(p[b][1]+p[k][1]),best=HUGE_VAL;
  int owner=-1,boxid=-1;
  for(int j=0;j<np;j++){
   GfsFvNativeFace*f=old+j;
   double e=fabs(f->normal[0]*(mx-f->centroid[0])+f->normal[1]*(my-f->centroid[1]));
   if(e<best){best=e;owner=j;}
  }
  double d[4]={fabs(mx-H),fabs(my-H),fabs(mx+H),fabs(my+H)};
  for(int j=0;j<4;j++)if(d[j]<best){best=d[j];boxid=j;}
  if(best>1e-10*H)goto done;
  GfsFvNativeFace*f=fv_face(g);
  if(boxid>=0){
   static const double nx[4]={1,0,-1,0},ny[4]={0,1,0,-1};
   f->j=-1001-boxid;f->r[0]=2*H*nx[boxid];f->r[1]=2*H*ny[boxid];
  }else{f->j=old[owner].j;f->mirror=old[owner].mirror;memcpy(f->r,old[owner].r,sizeof(f->r));}
  for(int t=0;t<3;t++){
   double v[3]={.5*((1-node[t])*p[k][0]+(1+node[t])*p[b][0]),
                .5*((1-node[t])*p[k][1]+(1+node[t])*p[b][1]),0};
   fv_point(g,f,v,.5*A*weight[t]);
  }
  fv_finish_face(g,f,2);
 }
 ok=!fv_cell_moments(g,2);
 done:free(old);free(p);free(q);return !ok;
}
/* Shared contact length, not the unilateral geometric-support length. */
static double vp_box_contact_geometry(GfsVarPressureWorkspace*w,const GfsFvNativeFace*f,double center[2]){
 if(center){center[0]=f->centroid[0];center[1]=f->centroid[1];}
 if(!w->box_active||f->j<0||f->j>=w->c.n)return f->area;
 double a[2]={f->centroid[0]+.5*f->area*f->normal[1],f->centroid[1]-.5*f->area*f->normal[0]};
 double delta[2]={-f->area*f->normal[1],f->area*f->normal[0]},lo=0,hi=1,H=2.5*w->h;
 for(int k=0;k<2;k++){
  if(fabs(delta[k])<1e-30){if(a[k]<f->r[k]-H||a[k]>f->r[k]+H)return 0;}
  else{
   double x=(f->r[k]-H-a[k])/delta[k],y=(f->r[k]+H-a[k])/delta[k];
   lo=fmax(lo,fmin(x,y));hi=fmin(hi,fmax(x,y));
  }
 }
 if(hi<=lo)return 0;
 if(center)for(int d=0;d<2;d++)center[d]=a[d]+.5*(hi+lo)*delta[d];
 return f->area*(hi-lo);
}

static double vp_box_contact_area(GfsVarPressureWorkspace*w,const GfsFvNativeFace*f){
 return vp_box_contact_geometry(w,f,NULL);
}
