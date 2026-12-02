/* PATCH INSTANCE OF THE LOCAL TICKS (2026-11-30; the 3D form of the 2D gfs_variational_pressure_region_native.inc).
 * A patch = the cells that tick + `guard` rings that are evaluated with them but held + 2 rings of sites. It is a
 * second, small instance of the same solver in the same periodic box: slots [0,nm) are evaluated cells, slots
 * [nm,nt) are sites = the surrounding cells with their predicted state, their shapes and their weight rates of
 * the last whole-mesh evaluation, without faces of their own. The patch operator is the hyperbolic operator only;
 * what the whole-mesh operator has beyond it (physical viscosity, the reach of the weight closure) is the slow
 * part of v3_kdk. */
typedef struct {
    int nm,nt,nin,cap,ncap;      /* evaluated cells, all slots, ticked cells; capacity in slots, size of the parent */
    int *cell,*dep;              /* global cell and ring of each slot */
    g3sim s;Var3 b;GfsVarPressureState*u;Var3Rate*r;
} V3Patch;
static V3Patch v3_patch;
static GfsVarPressureState*v3_carry_state=NULL;      /* state of the closing evaluation of the last macro step */
static int v3_patch_reserve(V3Patch*P,const g3sim*ps,int nt){
    g3sim*s=&P->s;Var3*b=&P->b;GfsVarPressureWorkspace*w=&b->w;
    if(!s->tb)s->tb=(g3fbuf*)g3_alloc(sizeof(g3fbuf)*(size_t)ps->nthreads);
    if(P->cap>=nt)return 1;
    const size_t cap=(size_t)nt+(size_t)nt/4+1024;
    double **fd[]={&s->x,&s->y,&s->z,&s->vx,&s->vy,&s->vz,&s->m,&s->ie,&s->vol,&s->den,&s->P,&s->cs,&s->K,&s->w2,&s->w2old,&s->material_radius,
                   &w->cap,&b->cell_bound,&b->cell_sig,&b->tkin,&b->ty,&b->tys};
    for(size_t q=0;q<sizeof(fd)/sizeof(fd[0]);q++){free(*fd[q]);*fd[q]=(double*)g3_alloc(cap*sizeof(double));}
    free(s->ftid);free(s->fcnt);free(s->foff);free(s->next);free(s->vertex_offset);free(s->vertex_count);
    s->ftid=(int*)g3_alloc(cap*sizeof(int));s->fcnt=(int*)g3_alloc(cap*sizeof(int));s->foff=(long*)g3_alloc(cap*sizeof(long));s->next=(int*)g3_alloc(cap*sizeof(int));
    s->vertex_offset=ps->vertex_bounds?g3_alloc(cap*sizeof(*s->vertex_offset)):NULL;s->vertex_count=ps->vertex_bounds?g3_alloc(cap*sizeof(*s->vertex_count)):NULL;
    free(w->row);free(w->near_row);free(w->mesh.geometry);free(b->shape);free(b->dual);free(P->u);free(P->r);free(P->cell);free(P->dep);
    w->row=g3_alloc((cap+1)*sizeof(int));w->near_row=g3_alloc((cap+1)*sizeof(int));w->mesh.geometry=g3_alloc(cap*sizeof(*w->mesh.geometry));
    b->shape=g3_alloc(cap*sizeof(*b->shape));b->dual=g3_alloc(cap*sizeof(*b->dual));
    P->u=g3_alloc(cap*sizeof(*P->u));P->r=g3_alloc(cap*sizeof(*P->r));P->cell=g3_alloc(cap*sizeof(int));P->dep=g3_alloc(cap*sizeof(int));
    P->cap=(int)cap;
    return 1;
}
/* scalars and switches of the parent, arrays of the patch */
static void v3_patch_bind(V3Patch*P,const g3sim*ps){
    const g3sim own=P->s;g3sim*s=&P->s;
    *s=*ps;
    s->x=own.x;s->y=own.y;s->z=own.z;s->vx=own.vx;s->vy=own.vy;s->vz=own.vz;s->m=own.m;s->ie=own.ie;s->vol=own.vol;s->den=own.den;
    s->P=own.P;s->cs=own.cs;s->K=own.K;s->w2=own.w2;s->w2old=own.w2old;s->material_radius=own.material_radius;
    s->ftid=own.ftid;s->fcnt=own.fcnt;s->foff=own.foff;s->next=own.next;s->head=own.head;s->tb=own.tb;
    s->vertex_offset=own.vertex_offset;s->vertex_count=own.vertex_count;
    s->ax=s->ay=s->az=s->gx=s->gy=s->gz=s->phi=s->phiext=s->die=s->dK=s->ie0=s->V0=s->dtp=s->grad=s->k=NULL;
    s->id=NULL;s->scalar_origin=NULL;s->material_owner_mask=NULL;
}
/* seed[i] != 0: the cells that need a finer step. K rings around them are evaluated (the inner K - G tick), 2 more
 * rings are sites. depth and list are work arrays of n ints. */
static int v3_patch_build(V3Patch*P,const g3sim*ps,const Var3*pb,int n,const unsigned char*seed,int K,int G,int*depth,int*list){
    const int nt=v3_rings(pb,n,seed,K+2,depth,list);int nm=0;
    while(nm<nt&&depth[list[nm]]<=K)nm++;      /* the list is in the order of the rings */
    if(nm<2||nt<=nm||!pb->kin_last)return 0;
    if(!v3_patch_reserve(P,ps,nt))return 0;
    v3_patch_bind(P,ps);
    g3sim*s=&P->s;Var3*b=&P->b;GfsVarPressureWorkspace*w=&b->w;
    P->nm=nm;P->nt=nt;P->nin=0;
    s->n=nt;s->ncell=nm;s->bin_h=cbrt(ps->L[0]*ps->L[1]*ps->L[2]/(double)ps->n);
    w->c=pb->w.c;w->c.n=nt;w->blend_base=NULL;
    b->ncell=nm;b->extensive_energy=pb->extensive_energy;b->converting=pb->converting;b->profile=0;
    for(int q=0;q<nt;q++){
        const int i=list[q];P->cell[q]=i;P->dep[q]=depth[i];if(depth[i]<=K-G)P->nin++;
        s->m[q]=ps->m[i];s->material_radius[q]=ps->material_radius[i];
        b->shape[q]=pb->shape[i];memcpy(w->mesh.geometry[q].centroid,pb->w.mesh.geometry[i].centroid,sizeof(w->mesh.geometry[q].centroid));
        b->tkin[q]=pb->kin_last[i];b->ty[q]=pb->y_last[i];b->tys[q]=pb->ys_last?pb->ys_last[i]:0;
    }
    return P->nin>0;
}
/* rates of the evaluated cells for the global state cur (all cells predicted to the tick) */
/* LAG3D_PATCH_TIMING=1 (diagnostic): seconds spent in [0] the choice of the macro step and the patch build, [1] patch
 * geometry, [2] patch rates, [3] whole-mesh geometry, [4] whole-mesh rates; [5] patch evaluations, [6] whole evaluations */
static double v3_tm[7];
static int v3_patch_evaluate(V3Patch*P,const GfsVarPressureState*cur,double hf,double*bound){
    for(int q=0;q<P->nt;q++)P->u[q]=cur[P->cell[q]];
    double defect=0;int active=0;
    P->b.w.blend_base=NULL;
    const double t0=omp_get_wtime();
    if(!v3_geometry(&P->s,&P->b,P->u,0))return 0;
    const double t1=omp_get_wtime();
    const int ok=v3_rhs(&P->s,&P->b,P->u,P->r,hf,bound,&defect,&active);
    v3_tm[1]+=t1-t0;v3_tm[2]+=omp_get_wtime()-t1;v3_tm[5]+=1;
    return ok;
}
/* levels of block steps: a cell is at most one level coarser than a face neighbour (as 2D gfs_var_level_limit) */
static void v3_level_limit(const Var3*b3,int n,int*lev){
    /* least fixed point lev_i >= lev_j - 1 above the input: Jacobi sweeps in parallel reach the same integers (2026-12-02) */
    int*next=malloc((size_t)(n>0?n:1)*sizeof(int));
    if(!next){
    for(int pass=0,changed=1;changed&&pass<64;pass++){changed=0;
        for(int i=0;i<n;i++){const GfsFvGeometry*g=b3->w.mesh.geometry+i;
            for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j<0||j>=n)continue;if(lev[i]<lev[j]-1){lev[i]=lev[j]-1;changed=1;}}}}
    return;}
    for(int pass=0,changed=1;changed&&pass<4096;pass++){changed=0;
        #pragma omp parallel for schedule(static) reduction(|:changed)
        for(int i=0;i<n;i++){const GfsFvGeometry*g=b3->w.mesh.geometry+i;int l=lev[i];
            for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j<0||j>=n)continue;if(l<lev[j]-1)l=lev[j]-1;}
            next[i]=l;if(l!=lev[i])changed=1;}
        memcpy(lev,next,(size_t)n*sizeof(int));
    }
    free(next);
}
