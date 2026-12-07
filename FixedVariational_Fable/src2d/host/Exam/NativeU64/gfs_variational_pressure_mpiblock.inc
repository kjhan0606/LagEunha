/* MPI BLOCK EVALUATION OF THE WHOLE MESH (2026-12-05, MPI stage 1c). GFS_VAR_MPI_BLOCKS=<px>x<py> with px*py = number of
 * ranks. The runner stays on rank 0 (replicated view of gfs_material_mpi.inc: every rank holds all particles in the
 * same order). A whole-mesh evaluation is done by all ranks: rank 0 broadcasts the state (and the dye), rank k
 * evaluates the block of rectangle k of the box (gfs_vp_block_build_geom: own cells + material band + samples, with
 * the GFS_MATERIAL_REYNOLDS physics) and returns, for its own cells, the state fields the evaluation writes, the
 * rates, the step and signal bounds, the dye rate and the face lists. Rank 0 puts these where the runner reads them
 * (vp_import.inc). The patch evaluations of the local ticks stay on rank 0. Band: GFS_VAR_MPI_HALO (1.3) x 12 mean
 * spacings of material, x 3 of samples. The step bound of the evaluation is the minimum over the ranks: the bounds of
 * the hyperbolic part are taken over the own cells only (bound mask); the viscous, conduction and dye bounds of a
 * block are sums over the faces a cell has in the block, never above the whole-mesh value of an own cell. */
extern int gfs_var_pressure_set_dye_rate(GfsVarPressureWorkspace*,const double*);
extern int gfs_var_cell_arrays_import(const GfsVarPressureWorkspace*,const double*,const double*);
extern void gfs_var_slow_bound_set(double);
extern double gfs_var_slow_bound(void);
extern double gfs_var_face_horizon_get(const GfsVarPressureWorkspace*);
extern int gfs_var_adjacency_import(GfsVarPressureWorkspace*,const long*,const int*,const double(*)[2]);
extern int gfs_var_cell_signal(const GfsVarPressureWorkspace*,double*);
static int gfs_vp_mb_px=0,gfs_vp_mb_py=0;static double gfs_vp_mb_f=1.3;
static const GfsVarPressureConfig*gfs_vp_mb_c=NULL;static int gfs_vp_mb_n=0,gfs_vp_mb_scalar=0;      /* context of the step (set by the runner on every rank) */
static int gfs_vp_mb_on(void){
 static int v=-1;
 if(v<0){v=0;const char*e=getenv("GFS_VAR_MPI_BLOCKS");
  if(e&&gfs_material_mpi_rank()>=0){int px=0,py=0;
   if(sscanf(e,"%dx%d",&px,&py)==2&&px>0&&py>0&&px*py==gfs_material_mpi_ranks()){gfs_vp_mb_px=px;gfs_vp_mb_py=py;v=1;}
   else{fprintf(stderr,"[MPI_BLOCKS] GFS_VAR_MPI_BLOCKS=%s does not match %d ranks\n",e,gfs_material_mpi_ranks());MPI_Abort(MPI_COMM_WORLD,99);}
   e=getenv("GFS_VAR_MPI_HALO");if(e&&atof(e)>0)gfs_vp_mb_f=atof(e);
   if(gfs_material_mpi_rank()==0)fprintf(stderr,"[MPI_BLOCKS] whole-mesh evaluations by %dx%d blocks, band factor %.3g\n",px,py,gfs_vp_mb_f);}}
 return v;
}
typedef struct{int own,nface,ok,failure,depth,nr,nt,pad;double dt,slow,t_build,t_eval;}GfsVpMbHead;
/* the block of this rank: results of its own cells packed in *buf (cell, state, rate, bound, signal, dye rate, face count; then the faces) */
static void gfs_vp_mb_local(const GfsVarPressureState*st,const double*dye,double horizon,GfsVpMbHead*hd,unsigned char**buf,size_t*bytes){
 const GfsVarPressureConfig*c=gfs_vp_mb_c;const int n=gfs_vp_mb_n,rank=gfs_material_mpi_rank(),bx=gfs_vp_mb_px,by=gfs_vp_mb_py;
 memset(hd,0,sizeof(*hd));hd->dt=HUGE_VAL;hd->slow=HUGE_VAL;*buf=NULL;*bytes=0;
 unsigned char*seed=malloc((size_t)n);GfsVarPressureState*cur=malloc((size_t)n*sizeof(*cur));
 if(!seed||!cur){free(seed);free(cur);hd->failure=901;return;}
 int own=0;
 for(int i=0;i<n;i++){int ix=(int)floor(st[i].x[0]/c->L[0]*bx),iy=(int)floor(st[i].x[1]/c->L[1]*by);ix=ix<0?0:ix>=bx?bx-1:ix;iy=iy<0?0:iy>=by?by-1:iy;seed[i]=(unsigned char)(ix+bx*iy==rank);own+=seed[i];}
 hd->own=own;
 if(own<1){free(seed);free(cur);hd->ok=1;return;}      /* an empty rectangle: nothing to evaluate */
 const double h=sqrt(c->L[0]*c->L[1]/n),lo[2]={(rank%bx)*c->L[0]/bx,(rank/bx)*c->L[1]/by},hi[2]={(rank%bx+1)*c->L[0]/bx,(rank/bx+1)*c->L[1]/by};
 GfsVpRegion R;const double t0=omp_get_wtime();
 gfs_vp_region_re=dye!=NULL;gfs_vp_region_dye=dye;
 const int built=gfs_vp_block_build_geom(&R,c,n,st,seed,lo,hi,gfs_vp_mb_f*12*h,gfs_vp_mb_f*3*h,h);gfs_vp_region_re=0;
 const double t1=omp_get_wtime();hd->t_build=t1-t0;
 if(!built){hd->failure=910+gfs_vp_region_why;gfs_vp_region_free(&R);gfs_vp_region_dye=NULL;free(seed);free(cur);return;}
 hd->nr=R.nr;hd->nt=R.nt;
 unsigned char*skip=malloc((size_t)R.nr);double*bd=malloc((size_t)R.nr*sizeof(double)),*sg=malloc((size_t)R.nr*sizeof(double)),*dr=calloc((size_t)R.nr,sizeof(double));
 if(!skip||!bd||!sg||!dr){hd->failure=902;goto done;}
 for(int q=0;q<R.nr;q++)skip[q]=(unsigned char)(R.depth[q]!=0);
 memcpy(cur,st,(size_t)n*sizeof(*cur));
 /* a state that was never evaluated has no pressure yet (first evaluation of a run): the prescribed samples of the
  * block then take P = (gamma-1) U / V of their stored volume, as they take the pressure of the last evaluation later */
 for(int i=0;i<n;i++)if(!(cur[i].P>0))cur[i].P=(c->gamma-1)*cur[i].U/cur[i].V;
 gfs_var_slow_bound_set(HUGE_VAL);
 gfs_var_bound_mask(skip);gfs_vp_region_why=0;
 const int ok=gfs_vp_region_evaluate(&R,c,cur,horizon);
 gfs_var_bound_mask(gfs_vp_stage_skip);
 hd->t_eval=omp_get_wtime()-t1;hd->failure=R.audit.failure;
 if(!ok){fprintf(stderr,"[MPI_BLOCKS] rank %d: block evaluation failed (audit failure %d, where %d, material %d slots %d)\n",rank,R.audit.failure,gfs_vp_region_why,R.nr,R.nt);if(!hd->failure)hd->failure=903;goto done;}
 if(!gfs_var_cell_bounds(R.w,bd)||!gfs_var_cell_signal(R.w,sg)||(dye&&!gfs_var_pressure_get_dye_rate(R.w,dr))){hd->failure=904;goto done;}
 hd->dt=R.audit.dt;hd->slow=gfs_var_slow_bound();hd->depth=gfs_vp_block_depth(&R);
 {int fj[64];double fr[64][2];long nface=0;
  for(int q=0;q<R.nr;q++)if(R.depth[q]==0){const int nf=gfs_var_neighbors(R.w,q,64,fj,fr);if(nf<0||nf>64){hd->failure=905;goto done;}nface+=nf;}
  const size_t rec=sizeof(int)+sizeof(GfsVarPressureState)+sizeof(GfsVarPressureRate)+3*sizeof(double)+sizeof(int),frec=sizeof(int)+2*sizeof(double);
  const size_t nb=(size_t)own*rec+(size_t)nface*frec;unsigned char*o=malloc(nb?nb:1),*pf;if(!o){hd->failure=906;goto done;}
  unsigned char*pc=o;pf=o+(size_t)own*rec;
  for(int q=0;q<R.nr;q++)if(R.depth[q]==0){const int i=R.cell[q];const int nf=gfs_var_neighbors(R.w,q,64,fj,fr);
   memcpy(pc,&i,sizeof(int));pc+=sizeof(int);memcpy(pc,cur+i,sizeof(*cur));pc+=sizeof(*cur);memcpy(pc,R.r+q,sizeof(*R.r));pc+=sizeof(*R.r);
   memcpy(pc,bd+q,sizeof(double));pc+=sizeof(double);memcpy(pc,sg+q,sizeof(double));pc+=sizeof(double);memcpy(pc,dr+q,sizeof(double));pc+=sizeof(double);
   memcpy(pc,&nf,sizeof(int));pc+=sizeof(int);
   for(int k=0;k<nf;k++){const int j=fj[k]<0?-1:R.cell[fj[k]];memcpy(pf,&j,sizeof(int));pf+=sizeof(int);memcpy(pf,fr[k],2*sizeof(double));pf+=2*sizeof(double);}}
  hd->nface=(int)nface;hd->ok=1;*buf=o;*bytes=nb;}
 done:
 free(skip);free(bd);free(sg);free(dr);gfs_vp_region_free(&R);gfs_vp_region_dye=NULL;free(seed);free(cur);
}
/* rank 0: one whole-mesh evaluation by all ranks; the same contract as gfs_var_pressure_evaluate for what the runner reads */
static int gfs_vp_mb_evaluate(GfsVarPressureWorkspace*w,GfsVarPressureState*st,GfsVarPressureRate*r,GfsVarPressureAudit*a){
 const int n=gfs_vp_mb_n,ranks=gfs_material_mpi_ranks();const MPI_Comm comm=MPI_Comm_f2c(gfs_material_mpi_fcomm());
 static long calls=0;static double tsum[4]={0};const double t0=omp_get_wtime();
 double*dye=NULL;int ok=0;memset(a,0,sizeof(*a));a->failure=900;
 if(gfs_vp_mb_scalar){dye=malloc((size_t)n*sizeof(double));if(!dye||!gfs_var_pressure_get_dye(w,dye)){free(dye);return 0;}}
 int cmd=1;MPI_Bcast(&cmd,1,MPI_INT,0,comm);
 double hz=gfs_var_face_horizon_get(w);MPI_Bcast(&hz,1,MPI_DOUBLE,0,comm);
 gfs_material_mpi_bcast(st,(size_t)n*sizeof(*st));if(dye)gfs_material_mpi_bcast(dye,(size_t)n*sizeof(double));
 const double t1=omp_get_wtime();
 GfsVpMbHead hd,*all=malloc((size_t)ranks*sizeof(*all));unsigned char*buf=NULL,*gb=NULL;size_t bytes=0;
 int*cnt=malloc((size_t)ranks*sizeof(int)),*off=malloc((size_t)ranks*sizeof(int));
 double*bd=malloc((size_t)n*sizeof(double)),*sg=malloc((size_t)n*sizeof(double)),*dr=malloc((size_t)n*sizeof(double));
 long*ao=calloc((size_t)n+2,sizeof(long));int*aj=NULL;double(*ar)[2]=NULL;unsigned char*seen=calloc((size_t)n,1);
 if(!all||!cnt||!off||!bd||!sg||!dr||!ao||!seen)MPI_Abort(comm,99);
 gfs_vp_mb_local(st,dye,hz,&hd,&buf,&bytes);
 const double t2=omp_get_wtime();
 MPI_Gather(&hd,(int)sizeof(hd),MPI_BYTE,all,(int)sizeof(hd),MPI_BYTE,0,comm);
 const size_t rec=sizeof(int)+sizeof(GfsVarPressureState)+sizeof(GfsVarPressureRate)+3*sizeof(double)+sizeof(int),frec=sizeof(int)+2*sizeof(double);
 size_t total=0;long nface=0;int fail=0,owned=0,depth=INT_MAX;double dt=HUGE_VAL,slow=HUGE_VAL,tb=0,te=0;long slots=0;
 for(int k=0;k<ranks;k++){const size_t nb=all[k].ok?(size_t)all[k].own*rec+(size_t)all[k].nface*frec:0;if(total+nb>INT_MAX)MPI_Abort(comm,99);
  cnt[k]=(int)nb;off[k]=(int)total;total+=nb;nface+=all[k].nface;owned+=all[k].own;slots+=all[k].nt;
  if(!all[k].ok){if(!fail)a->failure=all[k].failure;fail=1;}
  else if(all[k].own>0){dt=fmin(dt,all[k].dt);slow=fmin(slow,all[k].slow);if(all[k].depth<depth)depth=all[k].depth;}
  tb=fmax(tb,all[k].t_build);te=fmax(te,all[k].t_eval);}
 gb=malloc(total?total:1);if(!gb)MPI_Abort(comm,99);
 MPI_Gatherv(buf?buf:gb,(int)bytes,MPI_BYTE,gb,cnt,off,MPI_BYTE,0,comm);
 const double t3=omp_get_wtime();
 if(!fail&&owned==n){
  aj=malloc((size_t)(nface>0?nface:1)*sizeof(int));ar=malloc((size_t)(nface>0?nface:1)*sizeof(*ar));if(!aj||!ar)MPI_Abort(comm,99);
  int bad=0;
  for(int k=0;k<ranks;k++){const unsigned char*pc=gb+off[k];      /* face counts first */
   for(int q=0;q<all[k].own;q++){int i,nf;memcpy(&i,pc,sizeof(int));memcpy(&nf,pc+rec-sizeof(int),sizeof(int));pc+=rec;if(i<0||i>=n||seen[i]){bad=1;break;}seen[i]=1;ao[i+1]=nf;}}
  if(!bad){for(int i=0;i<n;i++)ao[i+1]+=ao[i];
   for(int k=0;k<ranks;k++){const unsigned char*pc=gb+off[k],*pf=pc+(size_t)all[k].own*rec;
    for(int q=0;q<all[k].own;q++){int i,nf;memcpy(&i,pc,sizeof(int));pc+=sizeof(int);
     memcpy(st+i,pc,sizeof(*st));pc+=sizeof(*st);memcpy(r+i,pc,sizeof(*r));pc+=sizeof(*r);
     memcpy(bd+i,pc,sizeof(double));pc+=sizeof(double);memcpy(sg+i,pc,sizeof(double));pc+=sizeof(double);memcpy(dr+i,pc,sizeof(double));pc+=sizeof(double);
     memcpy(&nf,pc,sizeof(int));pc+=sizeof(int);
     for(int f=0;f<nf;f++){memcpy(aj+ao[i]+f,pf,sizeof(int));pf+=sizeof(int);memcpy(ar[ao[i]+f],pf,2*sizeof(double));pf+=2*sizeof(double);}}}
   ok=gfs_var_cell_arrays_import(w,bd,sg)&&gfs_var_adjacency_import(w,ao,aj,(const double(*)[2])ar)&&(!dye||gfs_var_pressure_set_dye_rate(w,dr));
   if(ok){long double en=0;for(int i=0;i<n;i++)en+=st[i].U+.5L*st[i].m*(st[i].v[0]*st[i].v[0]+st[i].v[1]*st[i].v[1]);
    a->energy=(double)en;a->dt=dt;a->failure=0;gfs_var_slow_bound_set(slow);}
   else a->failure=907;
  }else a->failure=908;
 }else if(!fail)a->failure=909;
 const double t4=omp_get_wtime();
 tsum[0]+=t1-t0;tsum[1]+=t2-t1;tsum[2]+=t3-t2;tsum[3]+=t4-t3;
 if(calls++%20==0||!ok)fprintf(stderr,"[MPI_BLOCKS] evaluation %ld ok %d failure %d: slots %ld (%.3f n) rings to the open edge >= %d | this call: send %.4f s, block of rank 0 %.4f s, wait+gather %.4f s, unpack %.4f s; slowest block build %.4f s evaluate %.4f s | sums %.2f %.2f %.2f %.2f s\n",
  calls,ok,a->failure,slots,(double)slots/n,depth==INT_MAX?-1:depth,t1-t0,t2-t1,t3-t2,t4-t3,tb,te,tsum[0],tsum[1],tsum[2],tsum[3]);
 free(dye);free(all);free(buf);free(gb);free(cnt);free(off);free(bd);free(sg);free(dr);free(ao);free(aj);free(ar);free(seen);
 return ok;
}
/* ranks > 0: serve the evaluations of rank 0 until it ends the step */
static void gfs_vp_mb_serve(void){
 const int n=gfs_vp_mb_n;const MPI_Comm comm=MPI_Comm_f2c(gfs_material_mpi_fcomm());
 GfsVarPressureState*st=malloc((size_t)n*sizeof(*st));double*dye=gfs_vp_mb_scalar?malloc((size_t)n*sizeof(double)):NULL;
 if(!st||(gfs_vp_mb_scalar&&!dye))MPI_Abort(comm,99);
 for(;;){int cmd=0;MPI_Bcast(&cmd,1,MPI_INT,0,comm);if(cmd!=1)break;
  double hz=0;MPI_Bcast(&hz,1,MPI_DOUBLE,0,comm);
  gfs_material_mpi_bcast(st,(size_t)n*sizeof(*st));if(dye)gfs_material_mpi_bcast(dye,(size_t)n*sizeof(double));
  GfsVpMbHead hd;unsigned char*buf=NULL,dummy=0;size_t bytes=0;
  gfs_vp_mb_local(st,dye,hz,&hd,&buf,&bytes);
  MPI_Gather(&hd,(int)sizeof(hd),MPI_BYTE,NULL,0,MPI_BYTE,0,comm);
  MPI_Gatherv(buf?buf:&dummy,(int)bytes,MPI_BYTE,NULL,NULL,NULL,MPI_BYTE,0,comm);
  free(buf);
 }
 free(st);free(dye);
}
static void gfs_vp_mb_end(void){int cmd=0;MPI_Bcast(&cmd,1,MPI_INT,0,MPI_Comm_f2c(gfs_material_mpi_fcomm()));}
/* whole-mesh evaluation of the runner (distributed runner: gfs_variational_pressure_dist.inc) */
static SimParameters*gfs_vp_dist_sim;
static int gfs_vp_dist_evaluate(GfsVarPressureWorkspace*,GfsVarPressureState*,GfsVarPressureRate*,GfsVarPressureAudit*);
static int gfs_vp_whole_evaluate(GfsVarPressureWorkspace*w,GfsVarPressureState*st,GfsVarPressureRate*r,GfsVarPressureAudit*a){
 if(gfs_vp_dist_sim)return gfs_vp_dist_evaluate(w,st,r,a);
 const int ok=gfs_vp_mb_on()?gfs_vp_mb_evaluate(w,st,r,a):gfs_var_pressure_evaluate(w,st,r,a);
 if(ok&&gfs_vp_gd_on()){double probe[1][2];const int m=gfs_var_generator_drift(w,0,probe);if(m>0){gfs_vp_gd_size(m);if(gfs_vp_gd_n>=m)gfs_var_generator_drift(w,m,gfs_vp_gd);}}
 return ok;
}
