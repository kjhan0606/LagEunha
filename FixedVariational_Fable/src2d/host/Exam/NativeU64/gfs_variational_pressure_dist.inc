/* DISTRIBUTED BLOCK EVALUATION (2026-12-05). The user: no rank may hold all particles; the k-section halo exchange
 * ppadding() of the original code supplies the neighbours; a local-step patch that straddles a rank boundary is
 * computed by one rank, which sends the result. This file holds the pieces of that design.
 *
 * gfs_vp_dist_block_build: the block of one rank from ITS OWN particles (k-section owner) and the ppadding() halo
 * (copies of the other particles at the positions of their periodic images, within w of the own box). Own particles =
 * material slots of depth 0. A halo copy of an own particle is an alias slot of it. Of the copies of one other particle,
 * the copy nearest to the own box is a material slot (depth 1) when it lies within dm of the box (maximum norm) and its
 * other copies are alias slots of it; a particle with no copy within dm gives prescribed samples. */
extern void*gfs_material_mpi_original(void);
/* K-SECTION COMMUNICATION (v263, 2026-12-09, user: "통신도 k-section으로 바꿔"). Every exchange of the distributed
 * runner (halo states, closure iterates of the sweeps, dye, patch plans, id requests) was an MPI_Alltoallv over all
 * ranks. gfs_ks_alltoallv moves the same segments (one per source-destination pair, the same counts and displacements)
 * along the recursive multi-section hierarchy of the run, as adv_justppadding() of the original code (RkS/mpirks.c)
 * moves the padding particles: at level l (DoDeInfo l, nsubgroup groups of subgroupsize ranks) a rank makes the rounds
 * igroup = 1 .. nsubgroup-1 with MPI_Sendrecv to myid + subgroupsize*igroup and from myid - subgroupsize*igroup in the
 * communicator of the level, and hands over every held segment whose destination lies in subgroup
 * (subgroupid + igroup) mod nsubgroup of that level; after the last level every held segment is addressed to the rank
 * itself and is placed at the displacement of its source. Only point-to-point messages between the partners of the
 * hierarchy; the placement equals that of MPI_Alltoallv, so the results are bitwise the same.
 * v266 (user, 2026-12-09: "K-section 통신으로 고정해"): the only communication of the runner; the MPI_Alltoallv
 * fallback (GFS_VAR_DIST_KSECTION=0) is removed. */
static SimParameters*gfs_vp_dist_sim;
typedef struct{int dst,src;long long nb;}GfsKsHdr;
typedef struct{GfsKsHdr*h;char*d;long nh,caph;long long nd,capd;}GfsKsSet;
static void gfs_ks_push(GfsKsSet*S,GfsKsHdr h,const char*data,MPI_Comm comm){
 if(S->nh==S->caph){S->caph=S->caph?2*S->caph:16;S->h=realloc(S->h,(size_t)S->caph*sizeof(*S->h));if(!S->h)MPI_Abort(comm,99);}
 if(S->nd+h.nb>S->capd){long long c=S->capd?2*S->capd:4096;while(c<S->nd+h.nb)c*=2;S->d=realloc(S->d,(size_t)c);if(!S->d)MPI_Abort(comm,99);S->capd=c;}
 S->h[S->nh++]=h;if(h.nb)memcpy(S->d+S->nd,data,(size_t)h.nb);S->nd+=h.nb;
}
/* the routing core: every held segment of H travels along the hierarchy; on return every segment of H is addressed
 * to this rank */
static void gfs_ks_route(SimParameters*s,GfsKsSet*H,MPI_Comm comm){
 int me=0,ranks=1;MPI_Comm_rank(comm,&me);MPI_Comm_size(comm,&ranks);
 const int nd=NDDINFO(s);const DoDeInfo*dd=TVORORK4_DDINFO(s);
 static int*sub=NULL;static int sub_r=0,sub_nd=0;
 if(!sub||sub_r!=ranks||sub_nd!=nd){free(sub);sub=malloc((size_t)ranks*nd*sizeof(int));int*mine=malloc((size_t)nd*sizeof(int));
  if(!sub||!mine)MPI_Abort(comm,99);for(int l=0;l<nd;l++)mine[l]=dd[l].subgroupid;
  MPI_Allgather(mine,nd,MPI_INT,sub,nd,MPI_INT,comm);free(mine);sub_r=ranks;sub_nd=nd;}
 GfsKsSet K={0};
 for(int l=0;l<nd;l++){
  const int ns=dd[l].nsubgroup,sz=dd[l].subgroupsize,sg=dd[l].subgroupid,lid=dd[l].myid,ln=dd[l].nid;const MPI_Comm lc=dd[l].com;
  if(ns<=1)continue;
  for(int ig=1;ig<ns;ig++){
   const int dest=(lid+sz*ig+ln)%ln,src=(lid-sz*ig+ln)%ln,tg=(sg+ig)%ns;
   K.nh=0;K.nd=0;long ns_=0;long long nbs=0;
   for(long q=0;q<H->nh;q++)if(sub[(size_t)H->h[q].dst*nd+l]==tg){ns_++;nbs+=H->h[q].nb;}
   char*out=malloc((size_t)(ns_*sizeof(GfsKsHdr)+nbs)+8);if(!out)MPI_Abort(comm,99);
   {char*ph=out,*pd=out+ns_*sizeof(GfsKsHdr);long long off=0;
    for(long q=0;q<H->nh;q++){const GfsKsHdr h=H->h[q];const char*d=H->d+off;off+=h.nb;
     if(sub[(size_t)h.dst*nd+l]==tg){memcpy(ph,&h,sizeof h);ph+=sizeof h;memcpy(pd,d,(size_t)h.nb);pd+=h.nb;}
     else gfs_ks_push(&K,h,d,comm);}}
   long long sizes[2]={ns_,nbs},rsz[2]={0,0};MPI_Status stt;
   MPI_Sendrecv(sizes,2,MPI_LONG_LONG,dest,71,rsz,2,MPI_LONG_LONG,src,71,lc,&stt);
   const long long ob=ns_*(long long)sizeof(GfsKsHdr)+nbs,ib=rsz[0]*(long long)sizeof(GfsKsHdr)+rsz[1];
   if(ob>INT_MAX||ib>INT_MAX)MPI_Abort(comm,99);
   char*in=malloc((size_t)ib+8);if(!in)MPI_Abort(comm,99);
   MPI_Sendrecv(out,(int)ob,MPI_BYTE,dest,72,in,(int)ib,MPI_BYTE,src,72,lc,&stt);
   free(out);
   {GfsKsSet T=*H;*H=K;K=T;}      /* kept segments become the held set; the received ones are appended */
   {const char*ph=in,*pd=in+rsz[0]*sizeof(GfsKsHdr);for(long q=0;q<rsz[0];q++){GfsKsHdr h;memcpy(&h,ph,sizeof h);ph+=sizeof h;gfs_ks_push(H,h,pd,comm);pd+=h.nb;}}
   free(in);
  }
 }
 free(K.h);free(K.d);
 for(long q=0;q<H->nh;q++)if(H->h[q].dst!=me){fprintf(stderr,"[KSECTION] rank %d: segment %d -> %d not delivered\n",me,H->h[q].src,H->h[q].dst);MPI_Abort(comm,99);}
}
static void gfs_ks_check_comm(SimParameters*s,MPI_Comm comm){
 int same=MPI_UNEQUAL;if(s)MPI_Comm_compare(comm,MPI_COMM(s),&same);
 if(!s||(same!=MPI_IDENT&&same!=MPI_CONGRUENT)||NDDINFO(s)<1){fprintf(stderr,"[KSECTION] exchange outside the run's multi-section\n");MPI_Abort(comm,99);}
}
static int gfs_ks_alltoallv(const void*sb,const int*scnt,const int*sdsp,MPI_Datatype st,void*rb,const int*rcnt,const int*rdsp,MPI_Datatype rt,MPI_Comm comm){
 SimParameters*s=gfs_vp_dist_sim;gfs_ks_check_comm(s,comm);
 int me=0,ranks=1;MPI_Comm_rank(comm,&me);MPI_Comm_size(comm,&ranks);
 int ts=0,tr=0;MPI_Type_size(st,&ts);MPI_Type_size(rt,&tr);
 GfsKsSet H={0};
 for(int r=0;r<ranks;r++){const long long nb=(long long)scnt[r]*ts;
  if(r==me){if(nb!=(long long)rcnt[me]*tr)MPI_Abort(comm,99);if(nb)memcpy((char*)rb+(size_t)rdsp[me]*tr,(const char*)sb+(size_t)sdsp[me]*ts,(size_t)nb);}
  else if(nb>0)gfs_ks_push(&H,(GfsKsHdr){r,me,nb},(const char*)sb+(size_t)sdsp[r]*ts,comm);}
 gfs_ks_route(s,&H,comm);
 {long long off=0;
  for(long q=0;q<H.nh;q++){const GfsKsHdr h=H.h[q];
   if(h.src<0||h.src>=ranks||h.nb!=(long long)rcnt[h.src]*tr){fprintf(stderr,"[KSECTION] rank %d: segment %d -> %d (%lld bytes) does not match the receive count\n",me,h.src,h.dst,h.nb);MPI_Abort(comm,99);}
   memcpy((char*)rb+(size_t)rdsp[h.src]*tr,H.d+off,(size_t)h.nb);off+=h.nb;}}
 free(H.h);free(H.d);
 return MPI_SUCCESS;
}
/* records of unknown receive counts (dye records at a migration): one segment per destination, the received payloads
 * are concatenated in the order of their source rank; *out (malloc) and *outbytes */
static void gfs_ks_send_dynamic(SimParameters*s,MPI_Comm comm,const char*sb,const long long*sbytes,const long long*soff,char**out,long long*outbytes){
 gfs_ks_check_comm(s,comm);
 int me=0,ranks=1;MPI_Comm_rank(comm,&me);MPI_Comm_size(comm,&ranks);
 GfsKsSet H={0};
 for(int r=0;r<ranks;r++)if(sbytes[r]>0)gfs_ks_push(&H,(GfsKsHdr){r,me,sbytes[r]},sb+soff[r],comm);
 gfs_ks_route(s,&H,comm);
 /* order by source: index of the segments sorted by src (stable) */
 long*ix=malloc((size_t)(H.nh>0?H.nh:1)*sizeof(long));long long*at=malloc((size_t)(H.nh>0?H.nh:1)*sizeof(long long));if(!ix||!at)MPI_Abort(comm,99);
 {long long off=0;for(long q=0;q<H.nh;q++){ix[q]=q;at[q]=off;off+=H.h[q].nb;}}
 for(long a=1;a<H.nh;a++){long v=ix[a],b=a-1;while(b>=0&&H.h[ix[b]].src>H.h[v].src){ix[b+1]=ix[b];b--;}ix[b+1]=v;}
 *outbytes=H.nd;*out=malloc((size_t)H.nd+8);if(!*out)MPI_Abort(comm,99);
 {long long o=0;for(long a=0;a<H.nh;a++){const long q=ix[a];memcpy(*out+o,H.d+at[q],(size_t)H.h[q].nb);o+=H.h[q].nb;}}
 free(ix);free(at);free(H.h);free(H.d);
}
typedef struct{long long id;int k;}GfsVpDistKey;
static int gfs_vp_dist_key_order(const void*a,const void*b){
 const GfsVpDistKey*x=a,*y=b;if(x->id!=y->id)return (x->id>y->id)-(x->id<y->id);return (x->k>y->k)-(x->k<y->k);
}
static int gfs_vp_dist_id_only(const void*a,const void*b){const GfsVpDistKey*x=a,*y=b;return (x->id>y->id)-(x->id<y->id);}
static int gfs_vp_dist_ll_order(const void*a,const void*b){const long long x=*(const long long*)a,y=*(const long long*)b;return (x>y)-(x<y);}
extern int gfs_var_set_extensive(GfsVarPressureWorkspace*,int);
static GfsVarPressureState gfs_vp_dist_state(const treevorostressrk4particletype*q,double gamma){
 GfsVarPressureState t={{q->x,q->y},{q->vx,q->vy},q->mass,0,q->weight.W,q->weight_thermal.V,q->weight_thermal.U,0};
 t.K=(gamma-1)*t.U*pow(t.V,gamma-1)/pow(t.m,gamma);
 return t;
}
static double gfs_vp_dist_boxdist(const double lo[2],const double hi[2],const double x[2]){
 const double dx=fmax(fmax(lo[0]-x[0],x[0]-hi[0]),0),dy=fmax(fmax(lo[1]-x[1],x[1]-hi[1]),0);return fmax(dx,dy);
}
/* The box of every level of the recursive multi-section from its pivots. pmigrate() gives subgroup k of a level the
 * particles with pivot[k-1] <= coordinate < pivot[k] along the cut direction; ppadding() selects and deletes by the boxes
 * lgroup.xyz. The static slabs of buildSimpleRMS set both alike, but after mpirks() (count-balanced pivots, called by the
 * replicated view) the boxes keep their old values: RkS ExtractLocalDomainVolume, which would set them, reads the pivot
 * coordinates as float and is not called. Found 2026-12-05: own cells within 4 spacings of a moved cut had neighbours
 * missing from the halo. Fills dd[0..nd) (a copy of the run's DoDeInfo) for this rank. */
static void gfs_vp_dist_boxes(DoDeInfo*dd,int nd,SimBoxRange box){
 double lo[2]={box.x.min,box.y.min},hi[2]={box.x.max,box.y.max};
 for(int i=0;i<nd;i++){
  const int dir=dd[i].xyzchip=='x'?0:1,sg=dd[i].subgroupid,ns=dd[i].nsubgroup;
  const size_t off=dir==0?dd[i].memoffset.xyz.x:dd[i].memoffset.xyz.y;
  if(ns>1&&dd[i].pivot){
   if(sg>0)lo[dir]=*(const PosType*)(dd[i].pivot+(size_t)(sg-1)*dd[i].n_size+off);
   if(sg<ns-1)hi[dir]=*(const PosType*)(dd[i].pivot+(size_t)sg*dd[i].n_size+off);
  }
  dd[i].lgroup.xyz.xmin=lo[0];dd[i].lgroup.xyz.ymin=lo[1];dd[i].lgroup.xyz.xmax=hi[0];dd[i].lgroup.xyz.ymax=hi[1];
 }
}
/* GFS_VAR_DIST_BALANCE=1 (v262, 2026-12-09, user: "일의 양 기준으로 분할하시오"): WORK-WEIGHTED DECOMPOSITION.
 * The static multi-section gives every rank the same number of cells, but the local ticks gather in a few places (the
 * KH shear layer), so at 16 ranks the evaluation time of the ranks ranged from 26 to 45 s and the slowest rank set the
 * pace (runs/rankscale261). Each own cell accumulates its work 2^level (ticks of its level) at every macro step; at a
 * migration the ranks gather (x, y, work) of all cells and every rank recomputes the pivots of its path of the
 * recursive multi-section so that each subgroup carries an equal share of the work (integer sums: the same pivots on
 * every rank and for any thread count), with a box at least 12 mean spacings wide (the halo is 10 deep). The boxes
 * follow from the pivots (gfs_vp_dist_boxes), the host migration then moves the particles to their new owners. Only the
 * ownership changes; the results of different decompositions agree to round-off (1 vs 4 ranks, 2026-12-08). */
static int gfs_vp_dist_balance_on(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_DIST_BALANCE");v=e&&!strcmp(e,"1");}return v;}
static long long*gfs_vp_cost=NULL;static int gfs_vp_cost_n=0;
static void gfs_vp_cost_add(int n,const int*lev){
 if(!gfs_vp_dist_balance_on())return;
 if(gfs_vp_cost_n!=n){free(gfs_vp_cost);gfs_vp_cost=calloc((size_t)(n>0?n:1),sizeof(long long));gfs_vp_cost_n=gfs_vp_cost?n:0;if(!gfs_vp_cost)return;}
 #pragma omp parallel for schedule(static) if(n>4096)
 for(int i=0;i<n;i++)gfs_vp_cost[i]+=1LL<<(lev[i]<20?lev[i]:20);
}
/* v265 (2026-12-09): the local box of the host (Xmin/Xmax/Ymin/Ymax_HydroExam, set once from the static slabs at the
 * start) is used by host routines that bin the own particles, e.g. kh_makemap (a cell grid over the local box: a
 * particle outside it is written out of bounds - the heap corruption at the final output of v262 / v264 with moved
 * pivots). When the pivots move, the local box takes the box of the last level of the multi-section. */
static void gfs_vp_dist_local_box(SimParameters*s){
 const int nd=NDDINFO(s)>0?NDDINFO(s):1;const BoxMinMax b=TVORORK4_DDINFO(s)[nd-1].lgroup.xyz;
 Xmin_HydroExam(s)=b.xmin;Xmax_HydroExam(s)=b.xmax;Ymin_HydroExam(s)=b.ymin;Ymax_HydroExam(s)=b.ymax;
}
/* DYE RECORDS FOLLOW THEIR PARTICLES (v268, 2026-12-09, user: "염료 표 수정하시오"). In the distributed runner the dye
 * table of a rank holds the records of its own particles only (gfs_material_dye_set_local, rank-local runtime
 * gfs_material_dye_runtime_local.c). At a migration the records of the particles that leave are sent to the owner of
 * their position (the box of the last level that holds it) along the k-section hierarchy (gfs_ks_send_dynamic); the
 * table becomes the kept records plus the received ones and must equal the new own particles. Before v268 every rank
 * held the records of all particles (MPI_Allgatherv at the start and of the dye rates at every step). */
extern void gfs_material_dye_set_local(int);extern int gfs_material_dye_count(void);
extern const GfsMaterialDyeRecord*gfs_material_dye_records(void);extern int gfs_material_dye_replace(int,const GfsMaterialDyeRecord*);
extern int gfs_material_dye_holds(int,const int64_t*);
extern void gfs_material_dye_sums(long double*,long double*,double*,double*,double*);
typedef struct{GfsMaterialDyeRecord r;double x,y;}GfsVpDyeSnap;
static GfsVpDyeSnap*gfs_vp_dye_snap=NULL;static int gfs_vp_dye_nsnap=-1;
static int gfs_vp_dye_snap_order(const void*a,const void*b){int64_t i=((const GfsVpDyeSnap*)a)->r.id,j=((const GfsVpDyeSnap*)b)->r.id;return(i>j)-(i<j);}
static int gfs_vp_dye_id_order(const void*a,const void*b){int64_t i=*(const int64_t*)a,j=*(const int64_t*)b;return(i>j)-(i<j);}
static void gfs_vp_dist_dye_before(SimParameters*s){
 gfs_vp_dye_nsnap=-1;
 int on=gfs_material_diff_enabled()&&gfs_material_dye_count()>0;MPI_Allreduce(MPI_IN_PLACE,&on,1,MPI_INT,MPI_MAX,MPI_COMM(s));
 if(!on)return;
 const int n=(int)VORO_NP(s);const treevorostressrk4particletype*p=(const void*)VORORK4_TBP(s);
 GfsVpDyeSnap*q=malloc((size_t)(n>0?n:1)*sizeof(*q));int64_t*ids=malloc((size_t)(n>0?n:1)*sizeof(int64_t));if(!q||!ids)MPI_Abort(MPI_COMM(s),99);
 #pragma omp parallel for schedule(static) if(n>4096)
 for(int i=0;i<n;i++){q[i].r.id=(int64_t)PINDX(p+i);q[i].x=p[i].x;q[i].y=p[i].y;ids[i]=q[i].r.id;}
 if(!gfs_material_dye_holds(n,ids)){fprintf(stderr,"[DIST_DYE] rank %d: the dye table does not hold the own particles before the migration\n",MYID(s));MPI_Abort(MPI_COMM(s),99);}
 free(ids);
 qsort(q,n,sizeof(*q),gfs_vp_dye_snap_order);
 const GfsMaterialDyeRecord*r=gfs_material_dye_records();
 for(int i=0;i<n;i++)q[i].r=r[i];      /* both sorted by id, the same ids */
 free(gfs_vp_dye_snap);gfs_vp_dye_snap=q;gfs_vp_dye_nsnap=n;
}
static void gfs_vp_dist_dye_after(SimParameters*s){
 if(gfs_vp_dye_nsnap<0)return;
 const MPI_Comm comm=MPI_COMM(s);int me=0,ranks=1;MPI_Comm_rank(comm,&me);MPI_Comm_size(comm,&ranks);
 const int n=(int)VORO_NP(s),m=gfs_vp_dye_nsnap;const treevorostressrk4particletype*p=(const void*)VORORK4_TBP(s);
 int64_t*ids=malloc((size_t)(n>0?n:1)*sizeof(int64_t));if(!ids)MPI_Abort(comm,99);
 for(int i=0;i<n;i++)ids[i]=(int64_t)PINDX(p+i);
 qsort(ids,n,sizeof(int64_t),gfs_vp_dye_id_order);
 /* boxes of all ranks (4 doubles each) */
 const int nd=NDDINFO(s)>0?NDDINFO(s):1;const BoxMinMax bx=TVORORK4_DDINFO(s)[nd-1].lgroup.xyz;
 double mine[4]={bx.xmin,bx.ymin,bx.xmax,bx.ymax},*boxes=malloc((size_t)4*ranks*sizeof(double));if(!boxes)MPI_Abort(comm,99);
 MPI_Allgather(mine,4,MPI_DOUBLE,boxes,4,MPI_DOUBLE,comm);
 int*dest=malloc((size_t)(m>0?m:1)*sizeof(int));long long*sb=calloc((size_t)ranks,sizeof(long long)),*so=calloc((size_t)ranks+1,sizeof(long long));
 if(!dest||!sb||!so)MPI_Abort(comm,99);
 int kept=0,bad=0;
 for(int k=0;k<m;k++){
  const GfsVpDyeSnap*q=gfs_vp_dye_snap+k;
  if(bsearch(&q->r.id,ids,n,sizeof(int64_t),gfs_vp_dye_id_order)){dest[k]=me;kept++;continue;}
  int o=-1;for(int r=0;r<ranks&&o<0;r++){const double*b=boxes+4*r;if(q->x>=b[0]&&q->x<b[2]&&q->y>=b[1]&&q->y<b[3])o=r;}
  if(o<0||o==me){bad=1;o=me;}dest[k]=o;if(o!=me)sb[o]+=(long long)sizeof(GfsMaterialDyeRecord);
 }
 if(bad){fprintf(stderr,"[DIST_DYE] rank %d: a departing particle has no new owner\n",me);MPI_Abort(comm,99);}
 for(int r=0;r<ranks;r++)so[r+1]=so[r]+sb[r];
 char*buf=malloc((size_t)so[ranks]+8);long long*fill=calloc((size_t)ranks,sizeof(long long));if(!buf||!fill)MPI_Abort(comm,99);
 for(int k=0;k<m;k++){const int o=dest[k];if(o==me)continue;memcpy(buf+so[o]+fill[o],&gfs_vp_dye_snap[k].r,sizeof(GfsMaterialDyeRecord));fill[o]+=sizeof(GfsMaterialDyeRecord);}
 char*in=NULL;long long inb=0;gfs_ks_send_dynamic(s,comm,buf,sb,so,&in,&inb);
 const int nin=(int)(inb/(long long)sizeof(GfsMaterialDyeRecord));
 GfsMaterialDyeRecord*all=malloc((size_t)(kept+nin>0?kept+nin:1)*sizeof(*all));if(!all)MPI_Abort(comm,99);
 {int j=0;for(int k=0;k<m;k++)if(dest[k]==me)all[j++]=gfs_vp_dye_snap[k].r;memcpy(all+j,in,(size_t)nin*sizeof(*all));}
 if(kept+nin!=n||!gfs_material_dye_replace(n,all)||!gfs_material_dye_holds(n,ids)){
  fprintf(stderr,"[DIST_DYE] rank %d: records after the migration %d (kept %d + received %d) for %d own particles\n",me,kept+nin,kept,nin,n);MPI_Abort(comm,99);}
 static long calls=0;calls++;
 if(me==0&&(calls<=3||calls%100==0))fprintf(stderr,"[DIST_DYE] migration %ld: rank 0 kept %d, sent %lld, received %d records\n",calls,kept,so[ranks]/(long long)sizeof(GfsMaterialDyeRecord),nin);
 free(all);free(in);free(buf);free(fill);free(dest);free(sb);free(so);free(boxes);free(ids);
 free(gfs_vp_dye_snap);gfs_vp_dye_snap=NULL;gfs_vp_dye_nsnap=-1;
}
static void gfs_vp_dist_rebalance(SimParameters*s){
 if(!gfs_vp_dist_balance_on()||NID(s)<2)return;
 const MPI_Comm comm=MPI_COMM(s);const int n=(int)VORO_NP(s),ranks=NID(s);
 int have=gfs_vp_cost_n==n&&gfs_vp_cost!=NULL;MPI_Allreduce(MPI_IN_PLACE,&have,1,MPI_INT,MPI_MIN,comm);
 if(!have){free(gfs_vp_cost);gfs_vp_cost=NULL;gfs_vp_cost_n=0;return;}
 const double t0=MPI_Wtime();
 int*cnt=malloc((size_t)ranks*sizeof(int)),*off=malloc((size_t)ranks*sizeof(int));if(!cnt||!off)MPI_Abort(comm,99);
 MPI_Allgather(&n,1,MPI_INT,cnt,1,MPI_INT,comm);long tot=0;for(int r=0;r<ranks;r++){off[r]=(int)tot;tot+=cnt[r];}
 double*xy=malloc((size_t)2*n*sizeof(double)+16),*XY=malloc((size_t)2*tot*sizeof(double)+16);long long*C=malloc((size_t)tot*sizeof(long long)+16);
 int*cnt2=malloc((size_t)ranks*sizeof(int)),*off2=malloc((size_t)ranks*sizeof(int));
 if(!xy||!XY||!C||!cnt2||!off2)MPI_Abort(comm,99);
 const treevorostressrk4particletype*p=(const void*)VORORK4_TBP(s);
 #pragma omp parallel for schedule(static) if(n>4096)
 for(int i=0;i<n;i++){xy[2*i]=p[i].x;xy[2*i+1]=p[i].y;}
 for(int r=0;r<ranks;r++){cnt2[r]=2*cnt[r];off2[r]=2*off[r];}
 MPI_Allgatherv(xy,2*n,MPI_DOUBLE,XY,cnt2,off2,MPI_DOUBLE,comm);
 MPI_Allgatherv(gfs_vp_cost,n,MPI_LONG_LONG,C,cnt,off,MPI_LONG_LONG,comm);
 const SimBoxRange box=SIMBOX(s);double lo[2]={box.x.min,box.y.min},hi[2]={box.x.max,box.y.max};
 const double h=sqrt((hi[0]-lo[0])*(hi[1]-lo[1])/(double)tot),minw=12*h;
 const int nd=NDDINFO(s)>0?NDDINFO(s):1;DoDeInfo*dt=TVORORK4_DDINFO(s),*dv=VORORK4_DDINFO(s);
 enum{NB=16384};long long*hist=malloc((size_t)NB*sizeof(long long));if(!hist)MPI_Abort(comm,99);
 int done=1;double spread[2]={0,0};
 for(int lv=0;lv<nd;lv++){
  const int ns=dt[lv].nsubgroup,sg=dt[lv].subgroupid,dir=dt[lv].xyzchip=='x'?0:1;
  if(ns<=1)continue;
  if(!dt[lv].pivot){done=0;break;}
  const size_t offp=dir==0?dt[lv].memoffset.xyz.x:dt[lv].memoffset.xyz.y;
  memset(hist,0,(size_t)NB*sizeof(long long));
  const double a=lo[dir],w=hi[dir]-lo[dir];
  #pragma omp parallel
  {long long*th=calloc(NB,sizeof(long long));
   #pragma omp for schedule(static)
   for(long k=0;k<tot;k++){const double x=XY[2*k],y=XY[2*k+1];
    if(th&&x>=lo[0]&&x<hi[0]&&y>=lo[1]&&y<hi[1]){int b=(int)((XY[2*k+dir]-a)/w*NB);if(b<0)b=0;if(b>=NB)b=NB-1;th[b]+=C[k];}}
   #pragma omp critical
   {if(th)for(int b=0;b<NB;b++)hist[b]+=th[b];}
   free(th);}
  long long all=0;for(int b=0;b<NB;b++)all+=hist[b];
  double piv[64];if(ns>65){done=0;break;}
  long long cum=0;int b=0;
  for(int k=1;k<ns;k++){const long long target=all/ns*k+(all%ns)*k/ns;
   while(b<NB&&cum+hist[b]<target){cum+=hist[b];b++;}
   double x=a+w*(double)(b+1)/NB;
   const double prev=k>1?piv[k-2]:a;if(x<prev+minw)x=prev+minw;if(x>hi[dir]-(ns-k)*minw)x=hi[dir]-(ns-k)*minw;
   piv[k-1]=x;}
  for(int k=0;k<ns-1;k++){*(PosType*)(dt[lv].pivot+(size_t)k*dt[lv].n_size+offp)=(PosType)piv[k];
   if(dv&&dv!=dt&&lv<NDDINFO(s)&&dv[lv].pivot&&dv[lv].pivot!=dt[lv].pivot)*(PosType*)(dv[lv].pivot+(size_t)k*dv[lv].n_size+offp)=(PosType)piv[k];}
  if(sg>0)lo[dir]=piv[sg-1];if(sg<ns-1)hi[dir]=piv[sg];
 }
 MPI_Allreduce(MPI_IN_PLACE,&done,1,MPI_INT,MPI_MIN,comm);
 if(done){gfs_vp_dist_boxes(dt,nd,SIMBOX(s));if(dv&&dv!=dt)gfs_vp_dist_boxes(dv,nd,SIMBOX(s));gfs_vp_dist_local_box(s);}
 {long long mine=0;for(int i=0;i<n;i++)mine+=gfs_vp_cost[i];double m[2]={(double)mine,-(double)mine};MPI_Allreduce(MPI_IN_PLACE,m,2,MPI_DOUBLE,MPI_MAX,comm);spread[0]=m[0];spread[1]=-m[1];}
 static long calls=0;calls++;
 if(MYID(s)==0&&(calls<=3||calls%50==0||!done))fprintf(stderr,"[DIST_BALANCE] migration %ld: %s; work of the ranks since the last migration max %.0f min %.0f (ratio %.3f); %.4f s\n",
  calls,done?"pivots set by work":"NO PIVOTS (static boxes kept)",spread[0],spread[1],spread[1]>0?spread[0]/spread[1]:0,MPI_Wtime()-t0);
 free(hist);free(xy);free(XY);free(C);free(cnt);free(off);free(cnt2);free(off2);
 memset(gfs_vp_cost,0,(size_t)n*sizeof(long long));
}
/* loc: states of the nq own particles followed by the npad halo copies; lid: their particle ids */
static int gfs_vp_dist_block_build(GfsVpRegion*R,const GfsVarPressureConfig*c,int nq,int npad,const GfsVarPressureState*loc,
 const long long*lid,const double lo[2],const double hi[2],double dm,double h,int count[3]){
 memset(R,0,sizeof(*R));R->h=h;count[0]=count[1]=count[2]=0;
 const int nl=nq+npad;
 GfsVpDistKey*own=malloc((size_t)(nq>0?nq:1)*sizeof(*own)),*hk=malloc((size_t)(npad>0?npad:1)*sizeof(*hk));
 int*role=malloc((size_t)nl*sizeof(int)),*slot=malloc((size_t)nl*sizeof(int));
 if(!own||!hk||!role||!slot){free(own);free(hk);free(role);free(slot);gfs_vp_region_why=31;return 0;}
 for(int i=0;i<nq;i++)own[i]=(GfsVpDistKey){lid[i],i};
 for(int k=0;k<npad;k++)hk[k]=(GfsVpDistKey){lid[nq+k],nq+k};
 qsort(own,nq,sizeof(*own),gfs_vp_dist_key_order);qsort(hk,npad,sizeof(*hk),gfs_vp_dist_key_order);
 for(int i=1;i<nq;i++)if(own[i].id==own[i-1].id){free(own);free(hk);free(role);free(slot);gfs_vp_region_why=32;return 0;}
 for(int k=0;k<nl;k++){role[k]=-1;slot[k]=-1;}      /* role: -1 sample, -2 material, >= 0 alias of that local index */
 for(int a=0;a<npad;){
  int b=a;while(b<npad&&hk[b].id==hk[a].id)b++;
  const GfsVpDistKey*o=bsearch(hk+a,own,nq,sizeof(*own),gfs_vp_dist_id_only);
  if(o)for(int e=a;e<b;e++)role[hk[e].k]=o->k;
  else{int best=-1;double bd=HUGE_VAL;
   for(int e=a;e<b;e++){const double d=gfs_vp_dist_boxdist(lo,hi,loc[hk[e].k].x);if(d<bd){bd=d;best=hk[e].k;}}
   if(bd<=dm){role[best]=-2;for(int e=a;e<b;e++)if(hk[e].k!=best)role[hk[e].k]=best;}}
  a=b;
 }
 free(own);free(hk);
 int ok=1;
 for(int i=0;i<nq&&ok;i++)ok=(slot[i]=gfs_vp_region_push(R,i,0,-1,0,0))>=0;
 for(int k=nq;k<nl&&ok;k++)if(role[k]==-2){ok=(slot[k]=gfs_vp_region_push(R,k,1,-1,0,0))>=0;count[0]++;}
 R->nr=R->nt;
 for(int k=nq;k<nl&&ok;k++)if(role[k]!=-2){
  if(role[k]>=0){ok=gfs_vp_region_push(R,k,2,slot[role[k]],0,0)>=0;count[1]++;}
  else{ok=gfs_vp_region_push(R,k,2,-1,0,0)>=0;count[2]++;}
 }
 free(role);free(slot);
 if(!ok){gfs_vp_region_why=33;return 0;}
 return gfs_vp_region_finish(R,c,h);
}
/* HALO EXCHANGE PLAN of a block (2026-12-05). Every halo material slot (depth 1) takes the value of its particle from the
 * owner, the rank whose box (from the pivots, gfs_vp_dist_boxes) holds the wrapped position; the owner resolves the
 * requested ids once to its own slots (own slot = own local index). One exchange (gfs_vp_halo_sync_cb) then moves one
 * double per halo material slot (k-section routing, gfs_ks_alltoallv). Installed in the library with gfs_var_halo_sync for the sweeps of
 * the local closure. */
extern void gfs_var_halo_sync(void(*)(void*,double*),void*);
extern void gfs_var_halo_reduce(void(*)(void*,long double*,int),const unsigned char*);
extern void gfs_var_halo_abort(int);extern int gfs_var_halo_aborted(void);
typedef struct{
 MPI_Comm comm;int ranks,nsend,nrecv;
 int*scnt,*sdsp,*rcnt,*rdsp,*sidx,*ridx;double*sbuf,*rbuf;
 long calls;double seconds;
}GfsVpHaloPlan;
static void gfs_vp_halo_plan_free(GfsVpHaloPlan*P){
 free(P->scnt);free(P->sdsp);free(P->rcnt);free(P->rdsp);free(P->sidx);free(P->ridx);free(P->sbuf);free(P->rbuf);memset(P,0,sizeof(*P));
}
/* FAILURE-SAFE PROTOCOL (2026-12-06): every collective of a block evaluation starts with the status of all ranks (MAX of
 * a failure flag). A rank whose evaluation failed takes part in exactly one status reduction, with the flag set; the
 * others meet it in their next status reduction (inside the evaluation, or the final one after it), stop exchanging
 * (gfs_var_halo_abort) and leave the evaluation with a failure too. So every rank sees the same outcome and the runner
 * can retry the step instead of ending the job. */
static int gfs_vp_halo_status(MPI_Comm comm,int failed){int f=failed?1:0;MPI_Allreduce(MPI_IN_PLACE,&f,1,MPI_INT,MPI_MAX,comm);return f;}
static void gfs_vp_halo_sync_cb(void*ctx,double*v){
 GfsVpHaloPlan*P=ctx;const double t0=MPI_Wtime();
 if(gfs_vp_halo_status(P->comm,0)){gfs_var_halo_abort(1);P->seconds+=MPI_Wtime()-t0;return;}
 for(int k=0;k<P->nsend;k++)P->sbuf[k]=v[P->sidx[k]];
 gfs_ks_alltoallv(P->sbuf,P->scnt,P->sdsp,MPI_DOUBLE,P->rbuf,P->rcnt,P->rdsp,MPI_DOUBLE,P->comm);
 for(int k=0;k<P->nrecv;k++)v[P->ridx[k]]=P->rbuf[k];
 P->calls++;P->seconds+=MPI_Wtime()-t0;
}
/* sums of the closure identities over the own cells of all ranks */
static void gfs_vp_halo_sum_cb(void*ctx,long double*v,int k){
 GfsVpHaloPlan*P=ctx;const double t0=MPI_Wtime();
 if(gfs_vp_halo_status(P->comm,0)){gfs_var_halo_abort(1);P->seconds+=MPI_Wtime()-t0;return;}
 MPI_Allreduce(MPI_IN_PLACE,v,k,MPI_LONG_DOUBLE,MPI_SUM,P->comm);
 P->seconds+=MPI_Wtime()-t0;
}
static double gfs_vp_dist_wrap(double x,double L){double y=x-L*floor(x/L);if(y>=L)y-=L;if(y<0)y=0;return y;}
/* returns the number of requests no owner could resolve (summed over the ranks), -1 on a memory failure */
static long gfs_vp_halo_plan_build(GfsVpHaloPlan*P,MPI_Comm comm,const GfsVpRegion*R,int nq,const long long*lid,
 const GfsVarPressureState*loc,const double L[2],const double mybox[4]){
 memset(P,0,sizeof(*P));P->comm=comm;MPI_Comm_size(comm,&P->ranks);int rank;MPI_Comm_rank(comm,&rank);const int nr=P->ranks;
 double*boxes=malloc((size_t)4*nr*sizeof(double));
 int nh=0;for(int q=0;q<R->nr;q++)if(R->depth[q]!=0)nh++;
 int*own=malloc((size_t)(nh>0?nh:1)*sizeof(int)),*sq=malloc((size_t)(nh>0?nh:1)*sizeof(int));long long*rq=malloc((size_t)(nh>0?nh:1)*sizeof(long long));
 P->rcnt=calloc((size_t)nr,sizeof(int));P->rdsp=calloc((size_t)nr,sizeof(int));P->scnt=calloc((size_t)nr,sizeof(int));P->sdsp=calloc((size_t)nr,sizeof(int));
 P->ridx=malloc((size_t)(nh>0?nh:1)*sizeof(int));long long*ids=malloc((size_t)(nh>0?nh:1)*sizeof(long long));
 if(!boxes||!own||!sq||!rq||!P->rcnt||!P->rdsp||!P->scnt||!P->sdsp||!P->ridx||!ids){free(boxes);free(own);free(sq);free(rq);free(ids);gfs_vp_halo_plan_free(P);return -1;}
 MPI_Allgather(mybox,4,MPI_DOUBLE,boxes,4,MPI_DOUBLE,comm);
 long bad=0;int m=0;
 for(int q=0;q<R->nr;q++)if(R->depth[q]!=0){const int i=R->cell[q];
  const double x=gfs_vp_dist_wrap(loc[i].x[0],L[0]),y=gfs_vp_dist_wrap(loc[i].x[1],L[1]);int o=-1;
  for(int r=0;r<nr&&o<0;r++)if(boxes[4*r]<=x&&x<boxes[4*r+2]&&boxes[4*r+1]<=y&&y<boxes[4*r+3])o=r;
  if(o<0||o==rank){bad++;o=rank==0?1:0;}
  own[m]=o;sq[m]=q;rq[m]=lid[i];m++;P->rcnt[o]++;}
 for(int r=1;r<nr;r++)P->rdsp[r]=P->rdsp[r-1]+P->rcnt[r-1];
 {int*at=malloc((size_t)nr*sizeof(int));if(!at)MPI_Abort(comm,99);memcpy(at,P->rdsp,(size_t)nr*sizeof(int));
  for(int k=0;k<m;k++){const int t=at[own[k]]++;P->ridx[t]=sq[k];ids[t]=rq[k];}free(at);}
 P->nrecv=m;
 MPI_Alltoall(P->rcnt,1,MPI_INT,P->scnt,1,MPI_INT,comm);
 for(int r=1;r<nr;r++)P->sdsp[r]=P->sdsp[r-1]+P->scnt[r-1];
 P->nsend=P->sdsp[nr-1]+P->scnt[nr-1];
 long long*sid=malloc((size_t)(P->nsend>0?P->nsend:1)*sizeof(long long));P->sidx=malloc((size_t)(P->nsend>0?P->nsend:1)*sizeof(int));
 P->sbuf=malloc((size_t)(P->nsend>0?P->nsend:1)*sizeof(double));P->rbuf=malloc((size_t)(P->nrecv>0?P->nrecv:1)*sizeof(double));
 GfsVpDistKey*ok=malloc((size_t)(nq>0?nq:1)*sizeof(*ok));
 if(!sid||!P->sidx||!P->sbuf||!P->rbuf||!ok)MPI_Abort(comm,99);
 gfs_ks_alltoallv(ids,P->rcnt,P->rdsp,MPI_LONG_LONG,sid,P->scnt,P->sdsp,MPI_LONG_LONG,comm);
 for(int i=0;i<nq;i++)ok[i]=(GfsVpDistKey){lid[i],i};qsort(ok,nq,sizeof(*ok),gfs_vp_dist_key_order);
 for(int k=0;k<P->nsend;k++){const GfsVpDistKey key={sid[k],0};const GfsVpDistKey*f=bsearch(&key,ok,nq,sizeof(*ok),gfs_vp_dist_id_only);
  if(f)P->sidx[k]=f->k;else{P->sidx[k]=0;bad++;}}
 free(boxes);free(own);free(sq);free(rq);free(ids);free(sid);free(ok);
 long tot=0;MPI_Allreduce(&bad,&tot,1,MPI_LONG,MPI_SUM,comm);
 return tot;
}
/* GFS_VAR_DIST_TEST=<w>,<ds>[/<w>,<ds>...] (DIAGNOSTIC, first call of the runner, >1 rank): for every pair, halo width w
 * and sample band ds in mean spacings. Every rank builds and evaluates its block from distributed data only (its own
 * particles and the ppadding() halo); rank 0 evaluates the whole mesh of the same state once with a fresh workspace and
 * compares the own cells of every rank by particle id (state written back, rates, per-cell step bounds, dye rate), also
 * by distance to the edge of the own box. GFS_VAR_DIST_SYNC=1: the sweeps of the local closure exchange their
 * increments between the ranks (halo plan above). The replicated view (p, dye) serves the reference and the dye lookup of
 * the test only. */
typedef struct{long long id;double v[18];}GfsVpDistRec;
#define GFS_VP_DIST_NQ 14
static void gfs_vp_dist_test(const GfsVarPressureConfig*c,int n,const treevorostressrk4particletype*p,int scalar,const double*dye_all){
 static int done=0;const char*e=getenv("GFS_VAR_DIST_TEST");
 if(done||!e||gfs_material_mpi_ranks()<2)return;
 done=1;
 SimParameters*so=gfs_material_mpi_original();const MPI_Comm comm=MPI_Comm_f2c(gfs_material_mpi_fcomm());
 int rank=0,ranks=1;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
 if(!so){if(rank==0)fprintf(stderr,"[DIST_TEST] no distributed simulation\n");return;}
 const char*es=getenv("GFS_VAR_DIST_SYNC");const int sync=es&&!strcmp(es,"1");
 const double h=sqrt(c->L[0]*c->L[1]/n);
 const treevorostressrk4particletype*q=(const void*)VORORK4_TBP(so);const int nq=(int)VORO_NP(so);
 const int nd=NDDINFO(so)>0?NDDINFO(so):1;DoDeInfo*dd=malloc((size_t)nd*sizeof(*dd));if(!dd)MPI_Abort(comm,99);
 memcpy(dd,TVORORK4_DDINFO(so),(size_t)nd*sizeof(*dd));
 static int keep=-1;if(keep<0){const char*k=getenv("GFS_VAR_DIST_RUN_BOXES");keep=k&&!strcmp(k,"1");}      /* =1: the boxes as the run has them */
 if(!keep)gfs_vp_dist_boxes(dd,NDDINFO(so),SIMBOX(so));
 const BoxMinMax box=dd[nd-1].lgroup.xyz;const double lo[2]={box.xmin,box.ymin},hi[2]={box.xmax,box.ymax},mybox[4]={box.xmin,box.ymin,box.xmax,box.ymax};
 long long*pid=malloc((size_t)n*sizeof(long long));if(!pid)MPI_Abort(comm,99);
 for(int i=0;i<n;i++)pid[i]=(long long)PINDX(p+i);      /* the view is sorted by id */
 /* the reference on rank 0 */
 GfsVarPressureState*b0=NULL;GfsVarPressureRate*r0=NULL;double*bd0=NULL,*dr0=NULL,sc[GFS_VP_DIST_NQ]={0},tref=0;GfsVarPressureAudit a0={0};int ok0=0;
 if(rank==0){
  b0=malloc((size_t)n*sizeof(*b0));r0=malloc((size_t)n*sizeof(*r0));bd0=malloc((size_t)n*sizeof(double));dr0=calloc((size_t)n,sizeof(double));
  if(!b0||!r0||!bd0||!dr0)MPI_Abort(comm,99);
  for(int i=0;i<n;i++)b0[i]=gfs_vp_dist_state(p+i,c->gamma);
  GfsVarPressureWorkspace*w0=gfs_var_pressure_create(c);const char*coord=getenv("LAG_VAR_EXTENSIVE_ENERGY");
  if(!w0||!gfs_var_set_extensive(w0,coord&&!strcmp(coord,"1")))MPI_Abort(comm,99);
  if(scalar&&!gfs_var_pressure_set_dye(w0,dye_all))MPI_Abort(comm,99);
  gfs_var_face_horizon(w0,0);gfs_var_bound_mask(gfs_vp_stage_skip);gfs_var_halo_sync(NULL,NULL);
  const double tr0=MPI_Wtime();ok0=gfs_var_pressure_evaluate(w0,b0,r0,&a0);tref=MPI_Wtime()-tr0;
  if(ok0){if(!gfs_var_cell_bounds(w0,bd0))for(int i=0;i<n;i++)bd0[i]=NAN;if(scalar)gfs_var_pressure_get_dye_rate(w0,dr0);}
  for(int i=0;i<n&&ok0;i++){const double v[GFS_VP_DIST_NQ]={b0[i].V,b0[i].P,b0[i].K,b0[i].U,b0[i].W,r0[i].force[0],r0[i].force[1],r0[i].Wdot,r0[i].Vdot,r0[i].Kdot,r0[i].heat,bd0[i],dr0[i],r0[i].fraction_rate};
   for(int k=0;k<GFS_VP_DIST_NQ;k++)if(isfinite(v[k]))sc[k]=fmax(sc[k],fabs(v[k]));}
  gfs_var_pressure_destroy(w0);
  fprintf(stderr,"[DIST_TEST] reference: whole mesh on rank 0, ok %d, %.4f s, step bound %.17g; halo exchange in the sweeps: %s\n",ok0,tref,a0.dt,sync?"ON":"off");
 }
 char*spec=strdup(e);char*save=NULL;
 for(char*tok=strtok_r(spec,"/",&save);tok;tok=strtok_r(NULL,"/",&save)){
  double wsp=atof(tok),dsp=4;{const char*cm=strchr(tok,',');if(cm)dsp=atof(cm+1);}
  if(!(wsp>0)||!(dsp>=0)||dsp>=wsp)continue;
  const double W=wsp*h,dm=(wsp-dsp)*h;
  MPI_Barrier(comm);const double t0=MPI_Wtime();
  void*pad=NULL;ptrdiff_t npad_=0;
  ppadding(VORORK4_TBP(so),VORO_NP(so),&pad,&npad_,dd,NDDINFO(so),SIMBOX(so),(postype)W,&GRIDINFO(so),2);
  const double t1=MPI_Wtime();
  const int npad=(int)npad_,nl=nq+npad;
  GfsVarPressureState*loc=malloc((size_t)nl*sizeof(*loc));long long*lid=malloc((size_t)nl*sizeof(long long));double*dl=malloc((size_t)nl*sizeof(double));
  if(!loc||!lid||!dl)MPI_Abort(comm,99);
  long badpos=0,missing=0;
  for(int k=0;k<nl;k++){
   const treevorostressrk4particletype*t=k<nq?q+k:(const treevorostressrk4particletype*)((const char*)pad+(size_t)(k-nq)*TVORORK4_DDINFO(so)[0].n_size);
   loc[k]=gfs_vp_dist_state(t,c->gamma);loc[k].P=(c->gamma-1)*loc[k].U/loc[k].V;lid[k]=(long long)PINDX(t);
   const long long*f=bsearch(lid+k,pid,n,sizeof(long long),gfs_vp_dist_ll_order);
   if(!f){missing++;dl[k]=0;continue;}
   const int r=(int)(f-pid);dl[k]=scalar?dye_all[r]:0;
   for(int d=0;d<2;d++){const double sh=(loc[k].x[d]-(d?p[r].y:p[r].x))/c->L[d];if(fabs(sh-round(sh))>1e-12)badpos++;}
   if(loc[k].m!=p[r].mass||loc[k].W!=p[r].weight.W||loc[k].v[0]!=p[r].vx)badpos++;
  }
  GfsVpRegion R;int count[3];
  gfs_vp_region_re=scalar;gfs_vp_region_dye=dl;
  const int built=gfs_vp_dist_block_build(&R,c,nq,npad,loc,lid,lo,hi,dm,h,count);gfs_vp_region_re=0;
  int allbuilt=0;MPI_Allreduce(&built,&allbuilt,1,MPI_INT,MPI_MIN,comm);
  GfsVpHaloPlan P;memset(&P,0,sizeof(P));long unresolved=0;
  if(allbuilt&&sync)unresolved=gfs_vp_halo_plan_build(&P,comm,&R,nq,lid,loc,c->L,mybox);
  const double t2=MPI_Wtime();
  int ok=0,depth=-1,failure=0;double adt=HUGE_VAL;
  unsigned char*skip=built?malloc((size_t)R.nr):NULL;double*bd=built?malloc((size_t)R.nr*sizeof(double)):NULL,*dr=built?calloc((size_t)R.nr,sizeof(double)):NULL;
  if(allbuilt&&skip&&bd&&dr&&unresolved==0){
   unsigned char*ownm=malloc((size_t)R.nr);if(!ownm)MPI_Abort(comm,99);
   for(int s=0;s<R.nr;s++){skip[s]=(unsigned char)(R.depth[s]!=0);ownm[s]=(unsigned char)(R.depth[s]==0);}
   gfs_var_slow_bound_set(HUGE_VAL);gfs_var_bound_mask(skip);
   if(sync){gfs_var_halo_sync(gfs_vp_halo_sync_cb,&P);gfs_var_halo_reduce(gfs_vp_halo_sum_cb,ownm);}
   ok=gfs_vp_region_evaluate(&R,c,loc,0);
   gfs_var_halo_sync(NULL,NULL);gfs_var_halo_reduce(NULL,NULL);gfs_var_bound_mask(gfs_vp_stage_skip);free(ownm);
   failure=R.audit.failure;
   if(ok){adt=R.audit.dt;depth=gfs_vp_block_depth(&R);
    if(!gfs_var_cell_bounds(R.w,bd))for(int s=0;s<R.nr;s++)bd[s]=NAN;
    if(scalar&&!gfs_var_pressure_get_dye_rate(R.w,dr))for(int s=0;s<R.nr;s++)dr[s]=NAN;}
  }else if(!built)failure=900+gfs_vp_region_why;
  const double t3=MPI_Wtime();
  if(!ok)fprintf(stderr,"[DIST_TEST] rank %d: block failed (built %d, failure %d, unresolved %ld)\n",rank,built,failure,unresolved);
  GfsVpDistRec*rec=malloc((size_t)(nq>0?nq:1)*sizeof(*rec));if(!rec)MPI_Abort(comm,99);
  int nrec=0;
  if(ok)for(int s=0;s<R.nr;s++)if(R.depth[s]==0){const int i=R.cell[s];const GfsVarPressureState*st=loc+i;const GfsVarPressureRate*rt=R.r+s;
   rec[nrec].id=lid[i];double*v=rec[nrec].v;
   v[0]=st->V;v[1]=st->P;v[2]=st->K;v[3]=st->U;v[4]=st->W;v[5]=rt->force[0];v[6]=rt->force[1];v[7]=rt->Wdot;v[8]=rt->Vdot;v[9]=rt->Kdot;v[10]=rt->heat;
   v[11]=bd[s];v[12]=dr[s];v[13]=rt->fraction_rate;v[14]=st->x[0];v[15]=st->x[1];
   v[16]=fmin(fmin(st->x[0]-lo[0],hi[0]-st->x[0]),fmin(st->x[1]-lo[1],hi[1]-st->x[1]))/h;v[17]=rank;nrec++;}
  double tl[6]={t1-t0,t2-t1,t3-t2,(double)R.nt,P.seconds,(double)P.calls},tm[6];MPI_Reduce(tl,tm,6,MPI_DOUBLE,MPI_MAX,0,comm);
  long long cnt[9]={nq,npad,count[0],count[1],count[2],badpos,missing,R.nt,P.nrecv},cs[9];MPI_Reduce(cnt,cs,9,MPI_LONG_LONG,MPI_SUM,0,comm);
  int im[2];{int a=ok?depth:INT_MAX,f=ok?0:1;MPI_Reduce(&a,im,1,MPI_INT,MPI_MIN,0,comm);MPI_Reduce(&f,im+1,1,MPI_INT,MPI_SUM,0,comm);}
  double amin;MPI_Reduce(&adt,&amin,1,MPI_DOUBLE,MPI_MIN,0,comm);
  int*rc=rank==0?malloc((size_t)ranks*sizeof(int)):NULL,*ro=rank==0?malloc((size_t)ranks*sizeof(int)):NULL;
  int bytes=nrec*(int)sizeof(*rec);MPI_Gather(&bytes,1,MPI_INT,rc,1,MPI_INT,0,comm);
  GfsVpDistRec*all=NULL;long tot=0;
  if(rank==0){for(int r=0;r<ranks;r++){ro[r]=(int)tot;tot+=rc[r];}all=malloc((size_t)(tot>0?tot:1));if(!all)MPI_Abort(comm,99);}
  MPI_Gatherv(rec,bytes,MPI_BYTE,all,rc,ro,MPI_BYTE,0,comm);
  if(rank==0&&ok0){
   static const char*name[GFS_VP_DIST_NQ]={"V","P","K","U","W","Fx","Fy","Wdot","Vdot","Kdot","heat","bound","dye rate","fraction rate"};
   double dev[GFS_VP_DIST_NQ][8];memset(dev,0,sizeof(dev));long hn[8]={0},dup=0,nfound=0,unknown=0;unsigned char*seen=calloc((size_t)n,1);if(!seen)MPI_Abort(comm,99);
   const long nr_all=tot/(long)sizeof(GfsVpDistRec);
   for(long t=0;t<nr_all;t++){const long long*f=bsearch(&all[t].id,pid,n,sizeof(long long),gfs_vp_dist_ll_order);
    if(!f){unknown++;continue;}const int i=(int)(f-pid);if(seen[i]){dup++;continue;}seen[i]=1;nfound++;
    const double dist=all[t].v[16];const int bin=dist<1?0:dist<2?1:dist<4?2:dist<8?3:dist<16?4:dist<32?5:dist<64?6:7;hn[bin]++;
    const double v[GFS_VP_DIST_NQ]={b0[i].V,b0[i].P,b0[i].K,b0[i].U,b0[i].W,r0[i].force[0],r0[i].force[1],r0[i].Wdot,r0[i].Vdot,r0[i].Kdot,r0[i].heat,bd0[i],dr0[i],r0[i].fraction_rate};
    for(int k=0;k<GFS_VP_DIST_NQ;k++){double d=fabs(all[t].v[k]-v[k]);if(!isfinite(d))d=(isfinite(v[k])||isfinite(all[t].v[k]))?INFINITY:0;dev[k][bin]=fmax(dev[k][bin],sc[k]>0?d/sc[k]:d);}}
   fprintf(stderr,"[DIST_TEST] === ranks %d, halo %.3g spacings (material band %.3g, samples %.3g), exchange in the sweeps %s ===\n",ranks,wsp,wsp-dsp,dsp,sync?"ON":"off");
   fprintf(stderr,"[DIST_TEST] own %lld (n %d), halo copies %lld = material %lld + alias %lld + samples %lld, slots %lld (%.3f n); wrong image/state %lld, unknown ids %lld; blocks failed %d; rings own->open edge >= %d\n",
    cs[0],n,cs[1],cs[2],cs[3],cs[4],cs[7],(double)cs[7]/n,cs[5],cs[6],im[1],im[0]==INT_MAX?-1:im[0]);
   fprintf(stderr,"[DIST_TEST] slowest rank: ppadding %.4f s, build (+plan) %.4f s, evaluate %.4f s (exchange %.4f s in %.0f calls, %lld values per exchange in all); whole mesh %.4f s\n",
    tm[0],tm[1],tm[2],tm[4],tm[5],cs[8],tref);
   fprintf(stderr,"[DIST_TEST] own cells compared %ld of %d (duplicates %ld, unknown %ld); step bound whole %.17g, min of the blocks %.17g\n",nfound,n,dup,unknown,a0.dt,amin);
   fprintf(stderr,"[DIST_TEST]   max |block - whole| / max|whole| by distance to the box edge: <1 <2 <4 <8 <16 <32 <64 >=64 spacings (cells %ld %ld %ld %ld %ld %ld %ld %ld)\n",hn[0],hn[1],hn[2],hn[3],hn[4],hn[5],hn[6],hn[7]);
   for(int k=0;k<GFS_VP_DIST_NQ;k++){if(k==3||k==4||k==13)continue;
    fprintf(stderr,"[DIST_TEST]   %-9s",name[k]);for(int b=0;b<8;b++)fprintf(stderr," %8.1e",dev[k][b]);fprintf(stderr,"\n");}
   free(seen);
  }
  free(rc);free(ro);free(all);free(rec);free(skip);free(bd);free(dr);
  gfs_vp_halo_plan_free(&P);gfs_vp_region_free(&R);gfs_vp_region_dye=NULL;free(loc);free(lid);free(dl);my_free(pad);
 }
 free(spec);free(pid);free(dd);free(b0);free(r0);free(bd0);free(dr0);
}
/* DISTRIBUTED RUNNER, stage 3a (2026-12-06). GFS_VAR_DIST=1 with more than one rank: the runner runs on every rank with
 * that rank's own particles (no replicated view). Every whole-mesh evaluation is the evaluation of the rank's block:
 * own particles + the ppadding() halo of the CURRENT state (the own states are written into a copy of the particle
 * structs, so a halo cell carries its owner's state bitwise, at the position of its image), with the increments of
 * the closure sweeps exchanged between the ranks. The step bound, the failure flags and the reported sums are reduced
 * over the ranks; after the step the host migrates the particles (pmigrate). This stage: periodic box, no solid body,
 * no local-tick patches, no passive scalar. A failure inside one rank's evaluation ends the job (MPI_Abort): the other
 * ranks would wait in the next exchange (a failure-safe protocol is a later stage). */
static SimParameters*gfs_vp_dist_sim=NULL;      /* set by the runner in this mode, NULL otherwise */
static int gfs_vp_dist_prefail=0;      /* stage 0 of 4.2: this rank failed before a collective whole evaluation */
/* GFS_VAR_DIST_FAIL_PATCH=r,k / GFS_VAR_DIST_FAIL_DYE=r,k (DIAGNOSTIC, distributed runner only): rank r reports a failure of its
 * k-th patch evaluation (kind 0: patch ticks and closing slow part) / dye stage (kind 1) of the run */
static int gfs_vp_dist_inject(int kind){
 if(!gfs_vp_dist_sim)return 0;
 static int rk[2]={-2,-2};static long at[2]={0,0},cnt[2]={0,0};
 if(rk[kind]==-2){const char*e=getenv(kind?"GFS_VAR_DIST_FAIL_DYE":"GFS_VAR_DIST_FAIL_PATCH");rk[kind]=-1;if(e)sscanf(e,"%d,%ld",&rk[kind],&at[kind]);}
 if(rk[kind]<0)return 0;
 int rank=0;MPI_Comm_rank(MPI_COMM(gfs_vp_dist_sim),&rank);if(rank!=rk[kind])return 0;
 if(++cnt[kind]!=at[kind])return 0;
 fprintf(stderr,"[DIST] rank %d: injected failure of %s %ld\n",rank,kind?"dye stage":"patch evaluation",cnt[kind]);return 1;
}
static int gfs_vp_dist_mode(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_DIST");v=e&&!strcmp(e,"1");}return v;}
static int gfs_vp_dist_and(int ok){if(!gfs_vp_dist_sim)return ok;int g=ok?1:0;MPI_Allreduce(MPI_IN_PLACE,&g,1,MPI_INT,MPI_MIN,MPI_COMM(gfs_vp_dist_sim));return g;}
static double gfs_vp_dist_min(double v){if(gfs_vp_dist_sim)MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_DOUBLE,MPI_MIN,MPI_COMM(gfs_vp_dist_sim));return v;}
static double gfs_vp_dist_max(double v){if(gfs_vp_dist_sim)MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_DOUBLE,MPI_MAX,MPI_COMM(gfs_vp_dist_sim));return v;}
static long double gfs_vp_dist_sum(long double v){if(gfs_vp_dist_sim)MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_COMM(gfs_vp_dist_sim));return v;}
/* The block of a step. ppadding() selects by the boxes and deletes copies inside the own box, so it needs every particle
 * inside its owner's box: true at the start of a step (after the migration), not after a drift. The block of a rank is
 * therefore built once per call of the runner, at its first evaluation, and kept for the step: every later evaluation
 * fetches the current states of its halo copies from their owners by id (the owner of a copy = the rank whose box held
 * it at the build), and every slot is placed at the image of its particle nearest to the position it had at the build
 * (continuous through the periodic wrap of the drift). */
typedef struct{
 int active,n,npad;double h;
 double*dye,*dye_own,*dsbuf,*drbuf,*drate;      /* passive scalar: per local entry, own values, fetch buffers, rates of the region */
 GfsVpRegion R;GfsVpHaloPlan sweep;
 long long*lid;double(*xb)[2];int*src;GfsVarPressureState*loc;      /* per local entry: id, build position, own particle it images (-1: fetched) */
 int*fscnt,*fsdsp,*frcnt,*frdsp,*fsidx,*fridx,fnsend,fnrecv;GfsVarPressureState*fsbuf,*frbuf;
 double tb[4];long builds;
 int evals;      /* evaluations of this block (the first one creates the region workspace) */
 /* v230, patches across ranks: block slot of every local entry; owner rank of every halo copy (-1: image of an own
  * particle); own particles sorted by id; neighbours of the own cells of the last evaluation as local entries (CSR) */
 int*eslot,*owner;GfsVpDistKey*okey;long*aoff;int*aent;
}GfsVpDistBlock;
static GfsVpDistBlock gfs_vp_db;
static void gfs_vp_dist_block_free(GfsVpDistBlock*B){
 gfs_vp_region_free(&B->R);gfs_vp_halo_plan_free(&B->sweep);free(B->lid);free(B->xb);free(B->src);free(B->loc);
 free(B->fscnt);free(B->fsdsp);free(B->frcnt);free(B->frdsp);free(B->fsidx);free(B->fridx);free(B->fsbuf);free(B->frbuf);
 free(B->dye);free(B->dye_own);free(B->dsbuf);free(B->drbuf);free(B->drate);
 free(B->eslot);free(B->owner);free(B->okey);free(B->aoff);free(B->aent);
 const long nb=B->builds;double tb[4];memcpy(tb,B->tb,sizeof(tb));memset(B,0,sizeof(*B));B->builds=nb;memcpy(B->tb,tb,sizeof(tb));
}
static double gfs_vp_dist_image(double x,double xb,double L){return x+L*round((xb-x)/L);}
/* THE BLOCK IS KEPT ACROSS STEPS (v228, 2026-12-06; user approval of the same day). Until now the host migrated the
 * particles after every step and the block (halo, region, exchange plans) was rebuilt at the first evaluation of the
 * next one; the start evaluation of a step could then not be taken over from the end of the last step (other order,
 * other workspace), and the distributed runner made two whole evaluations per macro step where one rank makes one.
 * Nothing in a block needs its particles inside the box of their owner after the build: a halo copy is fetched from
 * its owner by id and every slot is placed at the image nearest to its build position. So the block stays, and the
 * particles stay on their ranks, while no own particle of any rank has moved further from its build position than
 * GFS_VAR_DIST_KEEP mean spacings (default 1; the material halo is 7 spacings deep, so own cells keep at least 5
 * spacings of evaluated neighbours; 0 = migrate and rebuild after every step, as before). The decision is taken by
 * all ranks together after the step (gfs_vp_dist_keep_step, called by the host in place of the migration). */
static double gfs_vp_dist_keep_limit(void){static double v=-1;if(v<0){const char*e=getenv("GFS_VAR_DIST_KEEP");v=e?atof(e):1;if(!(v>=0))v=0;}return v;}
static int gfs_vp_dist_hold=0;                /* the last step ended without a migration: the block of the runner is valid */
static double gfs_vp_dist_disp=HUGE_VAL;      /* this rank: largest displacement of an own particle from its build position / spacing, after the step */
static int gfs_vp_dist_lazy=0;                /* the last step ended on its last tick (no closing evaluation) */
static int gfs_vp_dist_close=0;               /* the next step ends with a closing evaluation (a migration follows it) */
static int gfs_vp_dist_keep_step(SimParameters*s){
 /* A step that ended with a closing evaluation (a stop or output time, or a close requested below) is followed by the
  * migration: the host then sees every particle on the rank of its position (output, end of the run), and the next
  * step starts from a closed state. A step that ended on its last tick (the usual case) keeps the block while the
  * displacement is inside the limit; beyond the limit the block is kept for one more step, which is asked to close
  * (gfs_vp_dist_close), so that a migration never interrupts a pair of steps joined by their common tick. Beyond the
  * limit + 1 spacing the migration is made at once. */
 double v[2]={gfs_vp_dist_disp,gfs_vp_dist_lazy?0.:1.};gfs_vp_dist_disp=HUGE_VAL;
 MPI_Allreduce(MPI_IN_PLACE,v,2,MPI_DOUBLE,MPI_MAX,MPI_COMM(s));
 const double d=v[0],lim=gfs_vp_dist_keep_limit();const int closed=v[1]>0;
 int keep=lim>0&&!closed&&d<=lim+1;
 gfs_vp_dist_close=keep&&d>lim;
 static long kept=0,moved=0;if(keep)kept++;else moved++;
 if(MYID(s)==0&&(kept+moved)%20==1)fprintf(stderr,"[DIST] steps after which the block was kept %ld, migrated %ld; largest displacement since the build %.3g spacings (limit %.3g)\n",kept,moved,d,lim);
 gfs_vp_dist_hold=keep;
 if(!keep)gfs_vp_dist_block_free(&gfs_vp_db);
 return keep;
}
static void gfs_vp_dist_build(GfsVpDistBlock*B,const GfsVarPressureConfig*c,int n,const GfsVarPressureState*st,MPI_Comm comm){
 SimParameters*s=gfs_vp_dist_sim;int rank=0,ranks=1;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
 static double wsp=-1,dsp=3;
 if(wsp<0){const char*e=getenv("GFS_VAR_DIST_HALO");wsp=e?atof(e):10;const char*cm=e?strchr(e,','):NULL;if(cm)dsp=atof(cm+1);if(!(wsp>dsp)){wsp=10;dsp=3;}}
 gfs_vp_dist_block_free(B);
 long long nl0=n,ntot=0;MPI_Allreduce(&nl0,&ntot,1,MPI_LONG_LONG,MPI_SUM,comm);
 const double h=sqrt(c->L[0]*c->L[1]/(double)ntot),W=wsp*h,dm=(wsp-dsp)*h;B->h=h;
 const size_t ns=TVORORK4_DDINFO(s)[0].n_size;
 char*tmp=malloc((size_t)(n>0?n:1)*ns);if(!tmp)MPI_Abort(comm,99);
 memcpy(tmp,VORORK4_TBP(s),(size_t)n*ns);
 for(int i=0;i<n;i++){treevorostressrk4particletype*q=(treevorostressrk4particletype*)(tmp+(size_t)i*ns);
  q->x=st[i].x[0];q->y=st[i].x[1];q->vx=st[i].v[0];q->vy=st[i].v[1];q->mass=st[i].m;
  q->weight.W=st[i].W;q->weight_thermal.U=st[i].U;q->weight_thermal.V=st[i].V;q->stress.K=st[i].K;}
 /* the boxes of the run (static recursive multi-section: pivots and boxes agree); every own particle must be inside */
 const int nd=NDDINFO(s)>0?NDDINFO(s):1;const BoxMinMax box=TVORORK4_DDINFO(s)[nd-1].lgroup.xyz;
 const double lo[2]={box.xmin,box.ymin},hi[2]={box.xmax,box.ymax},mybox[4]={box.xmin,box.ymin,box.xmax,box.ymax};
 {long out=0;for(int i=0;i<n;i++)if(!(st[i].x[0]>=lo[0]&&st[i].x[0]<hi[0]&&st[i].x[1]>=lo[1]&&st[i].x[1]<hi[1]))out++;
  long tot=0;MPI_Allreduce(&out,&tot,1,MPI_LONG,MPI_SUM,comm);
  if(tot){if(rank==0)fprintf(stderr,"[DIST] %ld particles outside the box of their owner at the start of the step (migration missing?)\n",tot);MPI_Abort(comm,99);}}
 const double t0=MPI_Wtime();
 void*pad=NULL;ptrdiff_t npad_=0;
 ppadding(tmp,n,&pad,&npad_,TVORORK4_DDINFO(s),NDDINFO(s),SIMBOX(s),(postype)W,&GRIDINFO(s),2);
 const double t1=MPI_Wtime();
 const int npad=(int)npad_,nl=n+npad;B->n=n;B->npad=npad;
 B->lid=malloc((size_t)nl*sizeof(long long));B->xb=malloc((size_t)nl*sizeof(*B->xb));B->src=malloc((size_t)nl*sizeof(int));B->loc=malloc((size_t)nl*sizeof(*B->loc));
 if(!B->lid||!B->xb||!B->src||!B->loc)MPI_Abort(comm,99);
 for(int i=0;i<n;i++){B->loc[i]=st[i];B->lid[i]=(long long)PINDX((treevorostressrk4particletype*)(tmp+(size_t)i*ns));B->src[i]=i;}
 for(int k=0;k<npad;k++){const treevorostressrk4particletype*q=(const treevorostressrk4particletype*)((const char*)pad+(size_t)k*ns);
  GfsVarPressureState t={{q->x,q->y},{q->vx,q->vy},q->mass,q->stress.K,q->weight.W,q->weight_thermal.V,q->weight_thermal.U,0};
  t.fraction=t.W;t.fraction_valid=1;B->loc[n+k]=t;B->lid[n+k]=(long long)PINDX(q);B->src[n+k]=-1;}
 for(int k=0;k<nl;k++){B->xb[k][0]=B->loc[k].x[0];B->xb[k][1]=B->loc[k].x[1];if(!(B->loc[k].P>0))B->loc[k].P=(c->gamma-1)*B->loc[k].U/B->loc[k].V;}
 my_free(pad);free(tmp);
 {GfsVpDistKey*own=malloc((size_t)(n>0?n:1)*sizeof(*own));if(!own)MPI_Abort(comm,99);
  for(int i=0;i<n;i++)own[i]=(GfsVpDistKey){B->lid[i],i};qsort(own,n,sizeof(*own),gfs_vp_dist_key_order);
  for(int k=n;k<nl;k++){const GfsVpDistKey key={B->lid[k],0};const GfsVpDistKey*f=bsearch(&key,own,n,sizeof(*own),gfs_vp_dist_id_only);B->src[k]=f?f->k:-1;}
  free(own);}
 int count[3];gfs_vp_region_re=gfs_vp_mb_scalar;gfs_vp_region_dye=NULL;      /* passive scalar: the block carries the GFS_MATERIAL_REYNOLDS physics */
 const int built=gfs_vp_dist_block_build(&B->R,c,n,npad,B->loc,B->lid,lo,hi,dm,h,count);gfs_vp_region_re=0;
 if(!gfs_vp_dist_and(built)){fprintf(stderr,"[DIST] rank %d: block build %s (where %d)\n",rank,built?"ok, another rank failed":"failed",gfs_vp_region_why);MPI_Abort(comm,99);}
 for(int q=0;q<n;q++)if(B->R.cell[q]!=q||B->R.depth[q]!=0){fprintf(stderr,"[DIST] rank %d: own slot order\n",rank);MPI_Abort(comm,99);}
 if(gfs_vp_halo_plan_build(&B->sweep,comm,&B->R,n,B->lid,B->loc,c->L,mybox)){if(rank==0)fprintf(stderr,"[DIST] halo requests without an owner\n");MPI_Abort(comm,99);}
 /* fetch plan: every copy that is not an image of an own particle, from the rank whose box holds it */
 {double*boxes=malloc((size_t)4*ranks*sizeof(double));if(!boxes)MPI_Abort(comm,99);
  MPI_Allgather(mybox,4,MPI_DOUBLE,boxes,4,MPI_DOUBLE,comm);
  B->frcnt=calloc((size_t)ranks,sizeof(int));B->frdsp=calloc((size_t)ranks,sizeof(int));B->fscnt=calloc((size_t)ranks,sizeof(int));B->fsdsp=calloc((size_t)ranks,sizeof(int));
  int*ow=malloc((size_t)(npad>0?npad:1)*sizeof(int));B->fridx=malloc((size_t)(npad>0?npad:1)*sizeof(int));long long*ids=malloc((size_t)(npad>0?npad:1)*sizeof(long long));
  if(!B->frcnt||!B->frdsp||!B->fscnt||!B->fsdsp||!ow||!B->fridx||!ids)MPI_Abort(comm,99);
  long bad=0;int m=0;
  for(int k=n;k<nl;k++){if(B->src[k]>=0){ow[k-n]=-1;continue;}
   const double x=gfs_vp_dist_wrap(B->xb[k][0],c->L[0]),y=gfs_vp_dist_wrap(B->xb[k][1],c->L[1]);int o=-1;
   for(int r=0;r<ranks&&o<0;r++)if(boxes[4*r]<=x&&x<boxes[4*r+2]&&boxes[4*r+1]<=y&&y<boxes[4*r+3])o=r;
   if(o<0||o==rank){bad++;o=rank==0?1:0;}
   ow[k-n]=o;B->frcnt[o]++;m++;}
  for(int r=1;r<ranks;r++)B->frdsp[r]=B->frdsp[r-1]+B->frcnt[r-1];
  {int*at=malloc((size_t)ranks*sizeof(int));if(!at)MPI_Abort(comm,99);memcpy(at,B->frdsp,(size_t)ranks*sizeof(int));
   for(int k=n;k<nl;k++){const int o=ow[k-n];if(o<0)continue;const int t=at[o]++;B->fridx[t]=k;ids[t]=B->lid[k];}free(at);}
  B->fnrecv=m;
  B->owner=malloc((size_t)nl*sizeof(int));B->eslot=malloc((size_t)nl*sizeof(int));B->okey=malloc((size_t)(n>0?n:1)*sizeof(*B->okey));
  if(!B->owner||!B->eslot||!B->okey)MPI_Abort(comm,99);
  for(int k=0;k<nl;k++){B->owner[k]=k<n?rank:(ow[k-n]>=0?ow[k-n]:-1);B->eslot[k]=-1;}
  for(int q=0;q<B->R.nt;q++)B->eslot[B->R.cell[q]]=q;
  for(int i=0;i<n;i++)B->okey[i]=(GfsVpDistKey){B->lid[i],i};qsort(B->okey,n,sizeof(*B->okey),gfs_vp_dist_key_order);
  MPI_Alltoall(B->frcnt,1,MPI_INT,B->fscnt,1,MPI_INT,comm);
  for(int r=1;r<ranks;r++)B->fsdsp[r]=B->fsdsp[r-1]+B->fscnt[r-1];
  B->fnsend=B->fsdsp[ranks-1]+B->fscnt[ranks-1];
  long long*sid=malloc((size_t)(B->fnsend>0?B->fnsend:1)*sizeof(long long));B->fsidx=malloc((size_t)(B->fnsend>0?B->fnsend:1)*sizeof(int));
  B->fsbuf=malloc((size_t)(B->fnsend>0?B->fnsend:1)*sizeof(GfsVarPressureState));B->frbuf=malloc((size_t)(B->fnrecv>0?B->fnrecv:1)*sizeof(GfsVarPressureState));
  if(!sid||!B->fsidx||!B->fsbuf||!B->frbuf)MPI_Abort(comm,99);
  gfs_ks_alltoallv(ids,B->frcnt,B->frdsp,MPI_LONG_LONG,sid,B->fscnt,B->fsdsp,MPI_LONG_LONG,comm);
  GfsVpDistKey*own=malloc((size_t)(n>0?n:1)*sizeof(*own));if(!own)MPI_Abort(comm,99);
  for(int i=0;i<n;i++)own[i]=(GfsVpDistKey){B->lid[i],i};qsort(own,n,sizeof(*own),gfs_vp_dist_key_order);
  for(int k=0;k<B->fnsend;k++){const GfsVpDistKey key={sid[k],0};const GfsVpDistKey*f=bsearch(&key,own,n,sizeof(*own),gfs_vp_dist_id_only);
   if(f)B->fsidx[k]=f->k;else{B->fsidx[k]=0;bad++;}}
  long tot=0;MPI_Allreduce(&bad,&tot,1,MPI_LONG,MPI_SUM,comm);
  if(tot){if(rank==0)fprintf(stderr,"[DIST] %ld fetch requests without an owner\n",tot);MPI_Abort(comm,99);}
  /* the counts of the Alltoallv of states are in bytes */
  for(int r=0;r<ranks;r++){B->fscnt[r]*=(int)sizeof(GfsVarPressureState);B->fsdsp[r]*=(int)sizeof(GfsVarPressureState);B->frcnt[r]*=(int)sizeof(GfsVarPressureState);B->frdsp[r]*=(int)sizeof(GfsVarPressureState);}
  free(boxes);free(ow);free(ids);free(sid);free(own);}
 if(gfs_vp_mb_scalar){B->dye=calloc((size_t)nl,sizeof(double));B->dye_own=calloc((size_t)(n>0?n:1),sizeof(double));
  B->dsbuf=malloc((size_t)(B->fnsend>0?B->fnsend:1)*sizeof(double));B->drbuf=malloc((size_t)(B->fnrecv>0?B->fnrecv:1)*sizeof(double));B->drate=malloc((size_t)(B->R.nr>0?B->R.nr:1)*sizeof(double));
  if(!B->dye||!B->dye_own||!B->dsbuf||!B->drbuf||!B->drate)MPI_Abort(comm,99);}
 const double t2=MPI_Wtime();
 B->tb[0]+=t1-t0;B->tb[1]+=t2-t1;B->builds++;B->active=1;
 static long told=0;
 if(rank==0&&told++%20==0){long long cnt[5]={n,npad,count[0],count[1],count[2]},cs[5];MPI_Reduce(MPI_IN_PLACE,cnt,5,MPI_LONG_LONG,MPI_SUM,0,comm);memcpy(cs,cnt,sizeof(cs));
  fprintf(stderr,"[DIST] block of the step (build %ld): halo %.3g spacings (material %.3g); own %lld, halo copies %lld = material %lld + alias %lld + samples %lld; ppadding %.4f s, block + plans %.4f s\n",
   B->builds,wsp,wsp-dsp,cs[0],cs[1],cs[2],cs[3],cs[4],t1-t0,t2-t1);}
 else if(rank!=0&&(told++%20==0)){long long cnt[5]={n,npad,count[0],count[1],count[2]};MPI_Reduce(cnt,NULL,5,MPI_LONG_LONG,MPI_SUM,0,comm);}
}
static int gfs_vp_dist_evaluate(GfsVarPressureWorkspace*w,GfsVarPressureState*st,GfsVarPressureRate*r,GfsVarPressureAudit*a){
 SimParameters*s=gfs_vp_dist_sim;const GfsVarPressureConfig*c=gfs_vp_mb_c;const int n=gfs_vp_mb_n;const MPI_Comm comm=MPI_COMM(s);
 int rank=0;MPI_Comm_rank(comm,&rank);(void)s;
 GfsVpDistBlock*B=&gfs_vp_db;
 static long calls=0;static double tsum[4]={0};
 const double t0=MPI_Wtime();
 if(!B->active||B->n!=n)gfs_vp_dist_build(B,c,n,st,comm);
 memset(a,0,sizeof(*a));a->dt=HUGE_VAL;
 /* current states: own particles and their images directly, the other copies from their owners */
 for(int k=0;k<B->fnsend;k++)B->fsbuf[k]=st[B->fsidx[k]];
 gfs_ks_alltoallv(B->fsbuf,B->fscnt,B->fsdsp,MPI_BYTE,B->frbuf,B->frcnt,B->frdsp,MPI_BYTE,comm);
 const int nl=B->n+B->npad;
 for(int k=0;k<nl;k++)if(B->src[k]>=0)B->loc[k]=st[B->src[k]];
 for(int t=0;t<B->fnrecv;t++)B->loc[B->fridx[t]]=B->frbuf[t];
 for(int k=0;k<nl;k++){GfsVarPressureState*q=B->loc+k;
  for(int d=0;d<2;d++)q->x[d]=gfs_vp_dist_image(q->x[d],B->xb[k][d],c->L[d]);
  if(!(q->P>0))q->P=(c->gamma-1)*q->U/q->V;}
 if(gfs_vp_mb_scalar){      /* the tracer value the owner hands to its evaluation (start or predicted), for every copy */
  if(!gfs_var_pressure_get_dye(w,B->dye_own)){fprintf(stderr,"[DIST] rank %d: dye of the own cells\n",rank);MPI_Abort(comm,99);}
  const int ns=(int)sizeof(GfsVarPressureState),nr=gfs_material_mpi_ranks()>0?gfs_material_mpi_ranks():(int)NID(s);(void)nr;
  int ranks=1;MPI_Comm_size(comm,&ranks);
  int*sc=malloc((size_t)ranks*4*sizeof(int));if(!sc)MPI_Abort(comm,99);
  for(int r=0;r<ranks;r++){sc[r]=B->fscnt[r]/ns;sc[ranks+r]=B->fsdsp[r]/ns;sc[2*ranks+r]=B->frcnt[r]/ns;sc[3*ranks+r]=B->frdsp[r]/ns;}
  for(int k=0;k<B->fnsend;k++)B->dsbuf[k]=B->dye_own[B->fsidx[k]];
  gfs_ks_alltoallv(B->dsbuf,sc,sc+ranks,MPI_DOUBLE,B->drbuf,sc+2*ranks,sc+3*ranks,MPI_DOUBLE,comm);free(sc);
  for(int k=0;k<nl;k++)if(B->src[k]>=0)B->dye[k]=B->dye_own[B->src[k]];
  for(int t=0;t<B->fnrecv;t++)B->dye[B->fridx[t]]=B->drbuf[t];
  gfs_vp_region_dye=B->dye;}
 const double t1=MPI_Wtime();
 GfsVpRegion*R=&B->R;
 unsigned char*skip=malloc((size_t)R->nr),*ownm=malloc((size_t)R->nr);double*bd=malloc((size_t)R->nr*sizeof(double)),*sg=malloc((size_t)R->nr*sizeof(double));
 if(!skip||!ownm||!bd||!sg)MPI_Abort(comm,99);
 for(int q=0;q<R->nr;q++){skip[q]=(unsigned char)(R->depth[q]!=0);ownm[q]=(unsigned char)(R->depth[q]==0);}
 const double ex0=B->sweep.seconds;
 gfs_var_slow_bound_set(HUGE_VAL);gfs_var_bound_mask(skip);
 gfs_var_halo_sync(gfs_vp_halo_sync_cb,&B->sweep);gfs_var_halo_reduce(gfs_vp_halo_sum_cb,ownm);gfs_var_halo_abort(0);
 /* GFS_VAR_DIST_FAIL_TEST=<rank>,<evaluation> (DIAGNOSTIC): that rank reports a failure of that evaluation without evaluating */
 static long nev=0;nev++;int inject=0;{static int fr=-2;static long fe=0;if(fr==-2){const char*e=getenv("GFS_VAR_DIST_FAIL_TEST");fr=-1;if(e)sscanf(e,"%d,%ld",&fr,&fe);}inject=fr==rank&&nev==fe;}
 const int prefail=gfs_vp_dist_prefail;if(prefail){inject=1;gfs_vp_dist_prefail=0;}      /* stage 0: failed before this collective evaluation (dye stage) */
 int ok=inject?0:gfs_vp_region_evaluate(R,c,B->loc,gfs_var_face_horizon_get(w));
 const int aborted=gfs_var_halo_aborted();
 gfs_var_halo_sync(NULL,NULL);gfs_var_halo_reduce(NULL,NULL);gfs_var_bound_mask(gfs_vp_stage_skip);gfs_vp_region_dye=NULL;gfs_var_halo_abort(0);
 if(ok)ok=!gfs_vp_halo_status(comm,0);      /* the last status: did another rank fail after our last exchange? */
 else if(!aborted)gfs_vp_halo_status(comm,1);      /* our own failure: tell the others (they wait in a status reduction) */
 if(!ok){
  if(!aborted||inject)fprintf(stderr,"[DIST] rank %d: block evaluation %ld failed (failure %d%s); every rank retries the step\n",rank,nev,inject?-1:R->audit.failure,prefail?", dye stage failed before the evaluation":inject?", injected":"");
  free(skip);free(ownm);free(bd);free(sg);memset(a,0,sizeof(*a));a->failure=prefail?52:inject?50:(R->audit.failure?R->audit.failure:51);a->dt=HUGE_VAL;return 0;}
 if(gfs_vp_mb_scalar&&!(gfs_var_pressure_get_dye_rate(R->w,B->drate)&&gfs_var_pressure_set_dye_rate(w,B->drate))){fprintf(stderr,"[DIST] rank %d: dye rate\n",rank);MPI_Abort(comm,99);}
 const double t2=MPI_Wtime();
 {static double tf=0,tl=0;static long nf_=0,nl_=0;if(B->evals++==0){tf+=t2-t1;nf_++;}else{tl+=t2-t1;nl_++;}
  static long cc2=0;if(rank==0&&cc2++%20==0)fprintf(stderr,"[DIST] evaluation time of rank 0: first evaluation of a block %.4f s (mean of %ld), later evaluations %.4f s (mean of %ld)\n",nf_?tf/nf_:0,nf_,nl_?tl/nl_:0,nl_);}
 if(!gfs_var_cell_bounds(R->w,bd)||!gfs_var_cell_signal(R->w,sg)){fprintf(stderr,"[DIST] rank %d: cell bounds\n",rank);MPI_Abort(comm,99);}
 long double en=0;
 for(int i=0;i<n;i++){const double x0=st[i].x[0],x1=st[i].x[1];st[i]=B->loc[i];st[i].x[0]=x0;st[i].x[1]=x1;r[i]=R->r[i];
  en+=st[i].U+.5L*st[i].m*(st[i].v[0]*st[i].v[0]+st[i].v[1]*st[i].v[1]);}
 int imp=gfs_var_cell_arrays_import(w,bd,sg);
 /* face lists of the own cells for the patch construction of the runner: an own neighbour (or the image of one) by its
  * own index, a halo cell or a sample as an exterior slot (index n): a patch of this stage stays inside the rank */
 {long*off=malloc((size_t)(n+1)*sizeof(long));int fj[64];double fr[64][2];long nf=0;
  if(!off)MPI_Abort(comm,99);off[0]=0;
  for(int q=0;q<n;q++){const int k=gfs_var_neighbors(R->w,q,64,fj,fr);if(k<0||k>64){fprintf(stderr,"[DIST] rank %d: face list\n",rank);MPI_Abort(comm,99);}nf+=k;off[q+1]=nf;}
  int*jj=malloc((size_t)(nf>0?nf:1)*sizeof(int));double(*rr)[2]=malloc((size_t)(nf>0?nf:1)*sizeof(*rr));if(!jj||!rr)MPI_Abort(comm,99);
  for(int q=0;q<n;q++){const int k=gfs_var_neighbors(R->w,q,64,fj,fr);
   for(int e=0;e<k;e++){int j=fj[e];
    if(j>=0&&j>=R->nr)j=(R->alias[j]>=0&&R->alias[j]<n)?R->alias[j]:n;else if(j>=n)j=n;
    jj[off[q]+e]=j;rr[off[q]+e][0]=fr[e][0];rr[off[q]+e][1]=fr[e][1];}}
  imp=imp&&gfs_var_adjacency_import(w,off,jj,(const double(*)[2])rr);
  /* v230: the same lists with the local entry of every neighbour (an image copy counts as its material slot) */
  for(int q=0;q<n;q++){const int k=gfs_var_neighbors(R->w,q,64,fj,fr);
   for(int e=0;e<k;e++){int j=fj[e];if(j>=R->nr&&R->alias[j]>=0)j=R->alias[j];jj[off[q]+e]=j>=0?R->cell[j]:-1;}}
  free(B->aoff);free(B->aent);B->aoff=off;B->aent=jj;free(rr);}
 double v2[2]={R->audit.dt,gfs_var_slow_bound()};MPI_Allreduce(MPI_IN_PLACE,v2,2,MPI_DOUBLE,MPI_MIN,comm);
 gfs_var_slow_bound_set(v2[1]);
 a->dt=v2[0];a->energy=(double)gfs_vp_dist_sum(en);a->failure=0;
 const int all=gfs_vp_dist_and(imp);
 const double t3=MPI_Wtime();
 tsum[0]+=t1-t0;tsum[1]+=t2-t1;tsum[2]+=t3-t2;tsum[3]+=B->sweep.seconds-ex0;
 if(rank==0&&(calls++%20==0))fprintf(stderr,"[DIST] evaluation %ld (blocks built %ld): sums over the evaluations: build + fetch %.2f s (ppadding %.2f, block + plans %.2f), evaluate %.2f s (sweep exchange %.2f s), rest %.2f s\n",
  calls,B->builds,tsum[0],B->tb[0],B->tb[1],tsum[1],tsum[3],tsum[2]);
 {static double own_work=0,own_geom=0,own_lin=0;own_work+=(t2-t1)-(B->sweep.seconds-ex0);      /* evaluation time of this rank without the exchange (waits) */
  static GfsVarPressureWorkspace*pw=NULL;static GfsVarPressurePerformance pp;GfsVarPressurePerformance pf;gfs_var_pressure_performance(R->w,&pf);
  if(pw!=R->w){memset(&pp,0,sizeof(pp));pw=R->w;}
  own_geom+=pf.geometry_seconds-pp.geometry_seconds;own_lin+=pf.linear_seconds-pp.linear_seconds;pp=pf;
  static long cc=0;if(cc++%20==0){double v[10]={(double)n,(double)R->nr,(double)R->nt,own_work,own_geom,own_lin,-(double)n,-own_work,-own_geom,-own_lin},mx[10];
   MPI_Reduce(v,mx,10,MPI_DOUBLE,MPI_MAX,0,comm);
   if(rank==0)fprintf(stderr,"[DIST] balance over the ranks: own cells max %.0f min %.0f, material slots max %.0f, slots max %.0f; sums so far: evaluation without the exchange max %.2f min %.2f s, geometry max %.2f min %.2f s, linear max %.2f min %.2f s\n",
    mx[0],-mx[6],mx[1],mx[2],mx[3],-mx[7],mx[4],-mx[8],mx[5],-mx[9]);}}
 free(skip);free(ownm);free(bd);free(sg);
 if(!all)MPI_Abort(comm,99);
 return 1;
}
/* PATCHES OF THE LOCAL TICKS ACROSS RANKS (v230, 2026-12-06; the user's decision "B": every rank ticks its own cells
 * of the patch, and what lies across a rank boundary comes at every tick by the exchange of the whole evaluation).
 * Until now a patch that contained a halo cell of any rank was refused and the step fell back to the smallest bound
 * of the mesh (twice as many macro steps with four ranks and more in the KH test).
 *
 * 1. WHICH CELLS. One integer per cell, psi = max over the cells i that need finer ticks of (v_i + R - rings(i, cell)),
 *    R = K + 2 (K = GFS_VAR_BLOCK_REGION): seeds (the level field of one rank after its ring limit) psi > R, cells
 *    evaluated with the patch psi >= 3, its two rings of samples psi = 2, 1. A rank computes psi of its own cells
 *    from the neighbours of the last whole evaluation; the values of the halo copies come from their owners, and the
 *    two steps are repeated until no rank changes a value (gfs_vp_dist_psi). The cell sets are those of one rank.
 * 2. THE REGION OF A RANK: its own patch cells, the patch cells of the other ranks within GFS_VAR_DIST_PATCH_DEPTH (3)
 *    rings of them as material slots that follow their owners (states fetched, closure iterates exchanged, as the halo
 *    of the block), then two rings of samples. A rank without patch cells evaluates two of its own cells so that it
 *    takes part in the same exchanges; nothing is used from them. If a rank cannot build its region (the halo of its
 *    block is not deep enough) no rank uses a patch in this step.
 * 3. A TICK: every rank fetches the predicted states of its halo copies and evaluates its region; the sums of the
 *    closure run over the own patch cells of all ranks, with the exterior share of their outer faces (library v230).
 *    Depth 3 is the smallest that reproduces the run of one rank to round-off (KH 256x512, 4 ranks: velocities to
 *    1e-13 with 3, 4e-5 with 2); 3 + 2 rings fit the material halo of 7 spacings, 4 + 2 often do not.
 * GFS_VAR_DIST_PATCH=0: patches inside the ranks only, as before. */
static int gfs_vp_dist_pb_on(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_DIST_PATCH");v=!(e&&!strcmp(e,"0"));}return v;}
static int gfs_vp_dist_pb_depth(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_DIST_PATCH_DEPTH");v=e?atoi(e):3;if(v<1)v=1;}return v;}
typedef struct{GfsVpHaloPlan plan;unsigned char*ownm,*skipm;int dummy;long evals;double seconds;}GfsVpDistPatch;
static void gfs_vp_dist_patch_free(GfsVpDistPatch*Q){gfs_vp_halo_plan_free(&Q->plan);free(Q->ownm);free(Q->skipm);memset(Q,0,sizeof(*Q));}
/* one int per local entry: own values, copies of own particles, the other copies from their owners */
static void gfs_vp_dist_fetch_int(const GfsVpDistBlock*B,MPI_Comm comm,const int*own,int*ent){
 int ranks=1;MPI_Comm_size(comm,&ranks);const int ns=(int)sizeof(GfsVarPressureState),n=B->n,nl=B->n+B->npad;
 int*sc=malloc((size_t)ranks*4*sizeof(int)),*sb=malloc((size_t)(B->fnsend>0?B->fnsend:1)*sizeof(int)),*rb=malloc((size_t)(B->fnrecv>0?B->fnrecv:1)*sizeof(int));
 if(!sc||!sb||!rb)MPI_Abort(comm,99);
 for(int r=0;r<ranks;r++){sc[r]=B->fscnt[r]/ns;sc[ranks+r]=B->fsdsp[r]/ns;sc[2*ranks+r]=B->frcnt[r]/ns;sc[3*ranks+r]=B->frdsp[r]/ns;}
 for(int k=0;k<B->fnsend;k++)sb[k]=own[B->fsidx[k]];
 gfs_ks_alltoallv(sb,sc,sc+ranks,MPI_INT,rb,sc+2*ranks,sc+3*ranks,MPI_INT,comm);
 for(int e=0;e<n;e++)ent[e]=own[e];
 for(int e=n;e<nl;e++)ent[e]=B->src[e]>=0?own[B->src[e]]:0;
 for(int t=0;t<B->fnrecv;t++)ent[B->fridx[t]]=rb[t];
 free(sc);free(sb);free(rb);
}
/* psi of every local entry from the levels v0 of the own cells (> 0: the cell needs finer ticks). Collective. */
static void gfs_vp_dist_psi(const GfsVpDistBlock*B,MPI_Comm comm,const int*v0,int Rr,int*psi){
 const int n=B->n;
 int*own=malloc((size_t)(n>0?n:1)*sizeof(int)),*ord=malloc((size_t)(n>0?n:1)*sizeof(int)),*rq=malloc((size_t)(n>0?n:1)*sizeof(int));
 if(!own||!ord||!rq||!B->aoff||!B->aent)MPI_Abort(comm,99);
 for(int i=0;i<n;i++)own[i]=v0[i]>0?v0[i]+Rr:0;
 for(int round=0;round<1000;round++){
  gfs_vp_dist_fetch_int(B,comm,own,psi);
  int vmax=0;
  for(int i=0;i<n;i++){int v=psi[i];      /* what the halo neighbours bring */
   for(long a=B->aoff[i];a<B->aoff[i+1];a++){const int e=B->aent[a];if(e>=n&&psi[e]-1>v)v=psi[e]-1;}
   psi[i]=v;if(v>vmax)vmax=v;}
  /* among the own cells: from the largest value down, every cell lifts its own neighbours to its value - 1 */
  int*cnt=calloc((size_t)vmax+2,sizeof(int));if(!cnt)MPI_Abort(comm,99);
  for(int i=0;i<n;i++)if(psi[i]>=2)cnt[psi[i]]++;
  {int at=0;for(int v=vmax;v>=2;v--){const int c=cnt[v];cnt[v]=at;at+=c;}
   for(int i=0;i<n;i++)if(psi[i]>=2)ord[cnt[psi[i]]++]=i;
   const int no=at;int io=0,qh=0,qt=0;
   for(int v=vmax;v>=2;v--){
    for(;;){int i=-1;
     if(qh<qt&&psi[rq[qh]]==v)i=rq[qh++];
     else if(io<no&&psi[ord[io]]>=v){i=ord[io++];if(psi[i]!=v)continue;}      /* a cell lifted since the sort: it comes from the queue */
     else break;
     for(long a=B->aoff[i];a<B->aoff[i+1];a++){const int e=B->aent[a];if(e>=0&&e<n&&psi[e]<v-1){psi[e]=v-1;rq[qt++]=e;}}
    }
   }}
  free(cnt);
  int changed=0;for(int i=0;i<n;i++)if(psi[i]!=own[i]){own[i]=psi[i];changed=1;}
  MPI_Allreduce(MPI_IN_PLACE,&changed,1,MPI_INT,MPI_MAX,comm);
  if(!changed)break;
 }
 free(own);free(ord);free(rq);
}
static int gfs_vp_dist_canon(const GfsVpDistBlock*B,int j){const GfsVpRegion*R=&B->R;if(j>=R->nr&&R->alias[j]>=0)j=R->alias[j];return R->cell[j];}
/* the region of this rank for the patch given by psi (pm = smallest psi of an evaluated cell); slots address local entries */
static int gfs_vp_dist_patch_build(GfsVpRegion*R,GfsVpDistPatch*Q,const GfsVpDistBlock*B,const GfsVarPressureConfig*c,const int*psi_in,int pm,int Rr,int Kc){
 const int n=B->n,nl=B->n+B->npad;const GfsVpRegion*BR=&B->R;const GfsVarPressureState*x=B->loc;
 memset(R,0,sizeof(*R));R->h=B->h;memset(Q,0,sizeof(*Q));
 int*lv=NULL,lcap=0,*first=NULL,*next=NULL,*dps=NULL;const int*psi=psi_in;int ok=0;
 R->slot=malloc((size_t)nl*sizeof(int));first=malloc((size_t)nl*sizeof(int));
 if(!R->slot||!first){gfs_vp_region_why=40;goto out;}
 for(int e=0;e<nl;e++){R->slot[e]=-1;first[e]=-1;}
 long nown=0;for(int i=0;i<n;i++)if(psi[i]>=pm)nown++;
 if(!nown){      /* no patch cell on this rank: one own cell with own neighbours only, and those neighbours */
  dps=calloc((size_t)nl,sizeof(int));if(!dps){gfs_vp_region_why=40;goto out;}
  int i0=-1;
  for(int i=0;i<n&&i0<0;i++){int all=B->aoff[i+1]>B->aoff[i];for(long a=B->aoff[i];a<B->aoff[i+1]&&all;a++)all=B->aent[a]>=0&&B->aent[a]<n&&B->aent[a]!=i;if(all)i0=i;}
  if(i0<0){gfs_vp_region_why=45;goto out;}
  dps[i0]=pm;for(long a=B->aoff[i0];a<B->aoff[i0+1];a++)dps[B->aent[a]]=pm;
  psi=dps;Kc=0;Q->dummy=1;
 }
 #define DP_LV(E,V) do{if((E)>=lcap){int nc=lcap?2*lcap:4096;while(nc<=(E))nc*=2;int*t=realloc(lv,(size_t)nc*sizeof(int));if(!t){gfs_vp_region_why=40;goto out;}lv=t;lcap=nc;}lv[E]=(V);}while(0)
 #define DP_DEPTH(E) (psi[E]>Rr?0:Rr+1-psi[E])
 for(int i=0;i<n;i++)if(psi[i]>=pm){const int q=gfs_vp_region_push(R,i,DP_DEPTH(i),-1,0,0);if(q<0){gfs_vp_region_why=40;goto out;}R->slot[i]=q;DP_LV(q,0);}
 int fj[64];double fr[64][2];
 /* evaluated cells: the own ones, then ring by ring the patch cells of the other ranks within Kc rings of them */
 for(int q=0;q<R->nt;q++){
  if(lv[q]>=Kc)continue;
  const int i=R->cell[q],bs=B->eslot[i];if(bs<0||bs>=BR->nr){gfs_vp_region_why=41;goto out;}
  const int nf=gfs_var_neighbors(BR->w,bs,64,fj,fr);if(nf<0||nf>64){gfs_vp_region_why=42;goto out;}
  for(int k=0;k<nf;k++){
   const int j=fj[k];if(j<0){gfs_vp_region_why=42;goto out;}
   const int cj=gfs_vp_dist_canon(B,j);
   if(psi[cj]<pm)continue;
   if(j>=BR->nr&&BR->alias[j]<0){gfs_vp_region_why=43;goto out;}      /* a patch cell that this block holds only as a sample: the halo is not deep enough */
   if(R->slot[cj]>=0)continue;
   const double ox=x[i].x[0]+R->off[q][0]+fr[k][0]-x[cj].x[0],oy=x[i].x[1]+R->off[q][1]+fr[k][1]-x[cj].x[1];
   const int e=gfs_vp_region_push(R,cj,DP_DEPTH(cj),-1,c->L[0]*round(ox/c->L[0]),c->L[1]*round(oy/c->L[1]));
   if(e<0){gfs_vp_region_why=40;goto out;}
   R->slot[cj]=e;DP_LV(e,lv[q]+1);
  }
 }
 R->nr=R->nt;
 /* samples: two rings around the evaluated cells; each (cell, image) once (as gfs_vp_region_build) */
 for(int q=0;q<R->nt;q++){
  const int lq=q<R->nr?0:lv[q];
  if(q>=R->nr&&(R->alias[q]>=0||lq>=2))continue;
  const int i=R->cell[q],bs=B->eslot[i];if(bs<0||bs>=BR->nr){gfs_vp_region_why=44;goto out;}      /* a sample of the first ring whose neighbours this block does not know */
  const int nf=gfs_var_neighbors(BR->w,bs,64,fj,fr);if(nf<0||nf>64){gfs_vp_region_why=42;goto out;}
  for(int k=0;k<nf;k++){
   const int j=fj[k];if(j<0){gfs_vp_region_why=42;goto out;}
   const int cj=gfs_vp_dist_canon(B,j);
   double ox=x[i].x[0]+R->off[q][0]+fr[k][0]-x[cj].x[0],oy=x[i].x[1]+R->off[q][1]+fr[k][1]-x[cj].x[1];
   ox=c->L[0]*round(ox/c->L[0]);oy=c->L[1]*round(oy/c->L[1]);
   const int sj=R->slot[cj];
   if(sj>=0&&fabs(R->off[sj][0]-ox)<.5*c->L[0]&&fabs(R->off[sj][1]-oy)<.5*c->L[1])continue;
   int found=0;
   for(int e=first[cj];e>=0&&!found;e=next[e])found=fabs(R->off[e][0]-ox)<.5*c->L[0]&&fabs(R->off[e][1]-oy)<.5*c->L[1];
   if(found)continue;
   const int e=gfs_vp_region_push(R,cj,DP_DEPTH(cj),sj>=0?sj:-1,ox,oy);if(e<0){gfs_vp_region_why=40;goto out;}
   DP_LV(e,lq+1);
   {int*t=realloc(next,(size_t)lcap*sizeof(int));if(!t){gfs_vp_region_why=40;goto out;}next=t;}
   next[e]=first[cj];first[cj]=e;
  }
 }
 #undef DP_LV
 #undef DP_DEPTH
 Q->ownm=malloc((size_t)R->nr);Q->skipm=malloc((size_t)R->nr);if(!Q->ownm||!Q->skipm){gfs_vp_region_why=40;goto out;}
 for(int q=0;q<R->nr;q++){Q->ownm[q]=(unsigned char)(R->cell[q]<n&&!Q->dummy);Q->skipm[q]=(unsigned char)!Q->ownm[q];}
 gfs_vp_region_re=0;
 ok=gfs_vp_region_finish(R,c,B->h);
out:
 free(lv);free(first);free(next);free(dps);
 return ok;
}
/* exchange plan of the regions: an evaluated cell of another rank takes the closure iterate from its owner's region.
 * Collective; returns the number of requests no owner could resolve (summed over the ranks). */
static long gfs_vp_dist_patch_plan(GfsVpHaloPlan*P,MPI_Comm comm,const GfsVpRegion*R,const GfsVpDistBlock*B){
 memset(P,0,sizeof(*P));P->comm=comm;MPI_Comm_size(comm,&P->ranks);const int nr=P->ranks,n=B->n;
 int nh=0;for(int q=0;q<R->nr;q++)if(R->cell[q]>=n)nh++;
 int*sq=malloc((size_t)(nh>0?nh:1)*sizeof(int)),*ow=malloc((size_t)(nh>0?nh:1)*sizeof(int));long long*ids=malloc((size_t)(nh>0?nh:1)*sizeof(long long));
 P->rcnt=calloc((size_t)nr,sizeof(int));P->rdsp=calloc((size_t)nr,sizeof(int));P->scnt=calloc((size_t)nr,sizeof(int));P->sdsp=calloc((size_t)nr,sizeof(int));
 P->ridx=malloc((size_t)(nh>0?nh:1)*sizeof(int));
 if(!sq||!ow||!ids||!P->rcnt||!P->rdsp||!P->scnt||!P->sdsp||!P->ridx)MPI_Abort(comm,99);
 long bad=0;int m=0;
 for(int q=0;q<R->nr;q++)if(R->cell[q]>=n){int o=B->owner[R->cell[q]];if(o<0||o>=nr){bad++;o=0;}sq[m]=q;ow[m]=o;m++;P->rcnt[o]++;}
 for(int r=1;r<nr;r++)P->rdsp[r]=P->rdsp[r-1]+P->rcnt[r-1];
 {int*at=malloc((size_t)nr*sizeof(int));if(!at)MPI_Abort(comm,99);memcpy(at,P->rdsp,(size_t)nr*sizeof(int));
  for(int k=0;k<m;k++){const int t=at[ow[k]]++;P->ridx[t]=sq[k];ids[t]=B->lid[R->cell[sq[k]]];}free(at);}
 P->nrecv=m;
 MPI_Alltoall(P->rcnt,1,MPI_INT,P->scnt,1,MPI_INT,comm);
 for(int r=1;r<nr;r++)P->sdsp[r]=P->sdsp[r-1]+P->scnt[r-1];
 P->nsend=P->sdsp[nr-1]+P->scnt[nr-1];
 long long*sid=malloc((size_t)(P->nsend>0?P->nsend:1)*sizeof(long long));P->sidx=malloc((size_t)(P->nsend>0?P->nsend:1)*sizeof(int));
 P->sbuf=malloc((size_t)(P->nsend>0?P->nsend:1)*sizeof(double));P->rbuf=malloc((size_t)(P->nrecv>0?P->nrecv:1)*sizeof(double));
 if(!sid||!P->sidx||!P->sbuf||!P->rbuf)MPI_Abort(comm,99);
 gfs_ks_alltoallv(ids,P->rcnt,P->rdsp,MPI_LONG_LONG,sid,P->scnt,P->sdsp,MPI_LONG_LONG,comm);
 for(int k=0;k<P->nsend;k++){const GfsVpDistKey key={sid[k],0};const GfsVpDistKey*f=bsearch(&key,B->okey,n,sizeof(*B->okey),gfs_vp_dist_id_only);
  const int s=f?R->slot[f->k]:-1;
  if(s>=0&&s<R->nr)P->sidx[k]=s;else{P->sidx[k]=0;bad++;}}
 free(sq);free(ow);free(ids);free(sid);
 long tot=0;MPI_Allreduce(&bad,&tot,1,MPI_LONG,MPI_SUM,comm);
 return tot;
}
/* one evaluation of the patch by all ranks for the states st of the own cells (cur or out of the runner). The states of
 * the own evaluated cells are returned in st (as gfs_vp_region_evaluate does), the rates in R->r. Same on every rank. */
static int gfs_vp_dist_patch_evaluate(GfsVpRegion*R,GfsVpDistPatch*Q,const GfsVarPressureConfig*c,GfsVarPressureState*st,double horizon,int inject){
 SimParameters*s=gfs_vp_dist_sim;const MPI_Comm comm=MPI_COMM(s);GfsVpDistBlock*B=&gfs_vp_db;const int n=B->n,nl=B->n+B->npad;
 int rank=0;MPI_Comm_rank(comm,&rank);
 const double t0=MPI_Wtime();
 for(int k=0;k<B->fnsend;k++)B->fsbuf[k]=st[B->fsidx[k]];
 gfs_ks_alltoallv(B->fsbuf,B->fscnt,B->fsdsp,MPI_BYTE,B->frbuf,B->frcnt,B->frdsp,MPI_BYTE,comm);
 for(int k=0;k<nl;k++)if(B->src[k]>=0)B->loc[k]=st[B->src[k]];
 for(int t=0;t<B->fnrecv;t++)B->loc[B->fridx[t]]=B->frbuf[t];
 for(int k=0;k<nl;k++){GfsVarPressureState*q=B->loc+k;
  for(int d=0;d<2;d++)q->x[d]=gfs_vp_dist_image(q->x[d],B->xb[k][d],c->L[d]);
  if(!(q->P>0))q->P=(c->gamma-1)*q->U/q->V;}
 gfs_var_bound_mask(Q->skipm);
 gfs_var_halo_sync(gfs_vp_halo_sync_cb,&Q->plan);gfs_var_halo_reduce(gfs_vp_halo_sum_cb,Q->ownm);gfs_var_halo_abort(0);
 int ok=inject?0:gfs_vp_region_evaluate(R,c,B->loc,horizon);
 const int aborted=gfs_var_halo_aborted();
 gfs_var_halo_sync(NULL,NULL);gfs_var_halo_reduce(NULL,NULL);gfs_var_bound_mask(gfs_vp_stage_skip);gfs_var_halo_abort(0);
 if(ok)ok=!gfs_vp_halo_status(comm,0);
 else if(!aborted)gfs_vp_halo_status(comm,1);
 if(!ok&&(!aborted||inject))fprintf(stderr,"[DIST] rank %d: patch evaluation failed (failure %d%s, where %d); every rank repeats the step\n",rank,inject?-1:R->audit.failure,inject?", injected":"",gfs_vp_region_why);
 if(ok)for(int q=0;q<R->nr;q++){const int e=R->cell[q];if(e>=n)continue;
  const double x0=st[e].x[0],x1=st[e].x[1];st[e]=B->loc[e];st[e].x[0]=x0;st[e].x[1]=x1;}
 Q->evals++;Q->seconds+=MPI_Wtime()-t0;
 return ok;
}
