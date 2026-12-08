#include "common_rate.h"
#include "kinetic_transpose.inc"
/* GFS_VAR_BOUND_COUPLED=1: step bound of the coupled (dynamic-weight) system instead of the fixed-weight
 * Hessian row. With V_dot = C[target + rho] v, rho_f = (D w_kin)_f - t_f the part of the bisector sweep the
 * weights do not absorb, and the force its transpose, the oscillation operator is m^-1 G^T Gamma G with
 * G = C T_u + C d(rho)/dv. For the one-sweep closure (w_i = sum_{g in i} K_g d_g t_g / diag_i):
 *   rho_f = -(1 - phi_f) t_f + [sum_{g in i, g!=f} K_g d_g t_g/diag_i - sum_{g in j, g!=f} K_g d_g t_g/diag_j]/(2 d_f),
 *   phi_f = K_f (1/diag_i + 1/diag_j)/2,  |dt_g/dv| = L_g = |n/2 - c/d| (offset of the face centroid from the
 *   pair midpoint over d) for both cells of g; C T_u gives A_f/2 for the neighbour across f.
 * The same Gershgorin form as the fixed-weight bound is evaluated with these entries; a regular mesh
 * (L = 0) leaves the acoustic part only. Result om2[i] (rad^2/s^2), used by face_response.inc. */
static int vp_bound_coupled(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_BOUND_COUPLED");v=e&&!strcmp(e,"1");
    if(e&&strcmp(e,"0")&&strcmp(e,"1")){fprintf(stderr,"GFS_VAR_BOUND_COUPLED=%s: only 0 and 1 exist (the power-estimate modes 2 and 3 were removed 2026-11-29)\n",e);abort();}}return v;}
static double *vp_coupled_om2=NULL;static int vp_coupled_n=0;
/* GFS_VAR_COUPLED_DIAG probe (2026-12-03, DIAGNOSTIC): the pair of largest lever of the worst cell */
static int vp_probe_k=-1,vp_probe_o=-1;static double vp_probe_A,vp_probe_L,vp_probe_phi,vp_probe_l[2];
/* GFS_VAR_CQ_PAR_MIN (default 1024): the smallest n for which the lists of coupled_frequency are built in parallel */
static int vp_cq_min(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_CQ_PAR_MIN");v=e?atoi(e):1024;if(v<0)v=0;}return v;}
static int coupled_frequency(GfsVarPressureWorkspace *w,const GfsVarPressureState *s,const SharedGraph *g){
    const int n=g->n,nf=g->nf;
    if(vp_coupled_n<n){free(vp_coupled_om2);vp_coupled_om2=malloc((size_t)n*sizeof(double));vp_coupled_n=vp_coupled_om2?n:0;if(!vp_coupled_om2)return 0;}
    int *start=vp_calloc((size_t)n+2,sizeof(int)),*inc=malloc((size_t)(2*nf+1)*sizeof(int));
    double *K=malloc((size_t)(nf+1)*sizeof(double)),*L=malloc((size_t)(nf+1)*sizeof(double)),*R=vp_calloc((size_t)n,sizeof(double));
    if(!start||!inc||!K||!L||!R){free(start);free(inc);free(K);free(L);free(R);return 0;}
    /* 2026-12-02: in parallel; the lists are sorted by edge index afterwards (= the serial fill order) */
    #pragma omp parallel for schedule(static) if(nf>vp_par_min())
    for(int e=0;e<nf;e++){
        const SharedEdge ed=g->edge[e];const GfsFvNativeFace*f=ed.f;const double d=f->distance;
        K[e]=f->area*(ed.left_z+ed.right_z)/(4*d*d);
        double q=0;for(int t=0;t<2;t++){const double u=.5*f->normal[t]-f->centroid[t]/d;q+=u*u;}
        L[e]=sqrt(q);
        #pragma omp atomic
        start[ed.i+2]++;
        #pragma omp atomic
        start[ed.j+2]++;
    }
    for(int i=0;i<n;i++)start[i+2]+=start[i+1];
    #pragma omp parallel for schedule(static) if(nf>vp_par_min())
    for(int e=0;e<nf;e++){int p;
        #pragma omp atomic capture
        p=start[g->edge[e].i+1]++;
        inc[p]=e;
        #pragma omp atomic capture
        p=start[g->edge[e].j+1]++;
        inc[p]=e;}
    #pragma omp parallel for schedule(dynamic,256) if(n>vp_par_min())
    for(int k=0;k<n;k++){int*l=inc+start[k];const int m=start[k+1]-start[k];
        for(int x=1;x<m;x++){const int v=l[x];int y=x-1;while(y>=0&&l[y]>v){l[y+1]=l[y];y--;}l[y+1]=v;}}
    #pragma omp parallel for schedule(static) if(n>vp_par_min())
    for(int i=0;i<n;i++)vp_coupled_om2[i]=0;
    const double gamma=w->c.gamma;
    /* Signed coefficient of each t_g in the residual volume rate of cell k (one-sweep closure,
     * w_i = sum_{g in i} K_g d_g t_g / diag_i with t_g outward from i):
     *   own face g=(k,o):        -A_g + h_k K_g d_g/diag_k + (A_g/2) K_g/diag_o,   h_k = sum_e A_e/(2 d_e)
     *   face g' of neighbour o:  -(A_e/(2 d_e)) K_g' d_g'/diag_o                  (e = face between k and o)
     * The entries for generator k and for each neighbour o are summed as vectors with the acoustic part
     * A_e n_e/2 (the own-cell compensation is a cancellation, not a sum of magnitudes); generators two
     * rings away enter by magnitude. */
    /* DETERMINISTIC SUM (2026-12-05). The contributions to om2 of other cells were added with "omp atomic" from a
     * dynamically scheduled loop, so their order (and the last bits of the coupled step bound, then of the step and of
     * the whole run) changed from run to run. Now every cell writes its contributions into its own slots, each target
     * cell gets the list of the slots addressed to it, sorted by slot index (= the order of the serial loop), and sums
     * them in that order: parallel, the same bits for any number of threads and equal to the serial loop. */
    {
        static long *cq_off=NULL,cq_cap=0;static int *cq_cnt=NULL,*cq_ts=NULL,*cq_b=NULL,*cq_l=NULL,cq_n=0;static double *cq_v=NULL;
        if(cq_n<n){free(cq_off);free(cq_cnt);free(cq_ts);cq_off=malloc((size_t)(n+1)*sizeof(long));cq_cnt=malloc((size_t)n*sizeof(int));cq_ts=malloc((size_t)(n+2)*sizeof(int));
            cq_n=cq_off&&cq_cnt&&cq_ts?n:0;if(!cq_n){free(start);free(inc);free(K);free(L);free(R);return 0;}}
        #pragma omp parallel for schedule(static) if(n>vp_cq_min())
        for(int k=0;k<n;k++){int need=1;
            for(int a=start[k];a<start[k+1];a++){const SharedEdge ed=g->edge[inc[a]];const int o=ed.i==k?ed.j:ed.i;need+=1+start[o+1]-start[o];}
            cq_cnt[k]=need;}
        cq_off[0]=0;for(int k=0;k<n;k++)cq_off[k+1]=cq_off[k]+cq_cnt[k];
        const long tot=cq_off[n];
        if(tot>=2147483647L){free(start);free(inc);free(K);free(L);free(R);return 0;}
        if(cq_cap<tot){free(cq_b);free(cq_l);free(cq_v);const long cap=tot+tot/4+1024;
            cq_b=malloc((size_t)cap*sizeof(int));cq_l=malloc((size_t)cap*sizeof(int));cq_v=malloc((size_t)cap*sizeof(double));
            cq_cap=cq_b&&cq_l&&cq_v?cap:0;if(!cq_cap){free(start);free(inc);free(K);free(L);free(R);return 0;}}
        #pragma omp parallel for schedule(dynamic,256) if(n>vp_cq_min())
        for(int k=0;k<n;k++){
            int cnt=0;int*const bl=cq_b+cq_off[k];double*const bc=cq_v+cq_off[k];
            const double Gk=gamma*s[k].P/s[k].V;double Rk=0,hk=0,self[2]={0,0};
            #define CQ_EMIT(l,cv) do{bl[cnt]=(l);bc[cnt]=(cv);Rk+=bc[cnt]/sqrt(s[bl[cnt]].m);cnt++;}while(0)
            for(int a=start[k];a<start[k+1];a++){const SharedEdge ed=g->edge[inc[a]];hk+=ed.f->area/(2*ed.f->distance);}
            for(int a=start[k];a<start[k+1];a++){
                const int e=inc[a];const SharedEdge ed=g->edge[e];const GfsFvNativeFace*f=ed.f;
                const int first=ed.i==k,o=first?ed.j:ed.i;const double A=f->area,d=f->distance;
                double nout[2],lk[2],nb[2];
                for(int t=0;t<2;t++){
                    nout[t]=first?f->normal[t]:-f->normal[t];
                    const double crel=first?f->centroid[t]:f->centroid[t]-f->r[t];
                    lk[t]=.5*nout[t]-crel/d;                         /* dt_e/dv_k; dt_e/dv_o = -lk */
                }
                const double coef=-A+hk*K[e]*d/g->diag[k]+.5*A*K[e]/g->diag[o];
                for(int t=0;t<2;t++){self[t]+=.5*A*nout[t]+coef*lk[t];nb[t]=.5*A*nout[t]-coef*lk[t];}
                for(int b=start[o];b<start[o+1];b++){
                    const int ge=inc[b];if(ge==e)continue;
                    const SharedEdge gd=g->edge[ge];const GfsFvNativeFace*gf=gd.f;const int gfirst=gd.i==o,q=gfirst?gd.j:gd.i;
                    const double coef2=-A/(2*d)*K[ge]*gf->distance/g->diag[o];
                    double lo[2];
                    for(int t=0;t<2;t++){
                        const double no=gfirst?gf->normal[t]:-gf->normal[t],crel=gfirst?gf->centroid[t]:gf->centroid[t]-gf->r[t];
                        lo[t]=.5*no-crel/gf->distance;nb[t]+=coef2*lo[t];
                    }
                    if(q==k){for(int t=0;t<2;t++)self[t]-=coef2*lo[t];}
                    else CQ_EMIT(q,fabs(coef2)*L[ge]);
                }
                CQ_EMIT(o,hypot(nb[0],nb[1]));
            }
            CQ_EMIT(k,hypot(self[0],self[1]));
            #undef CQ_EMIT
            for(int q=0;q<cnt;q++)bc[q]=Gk*bc[q]*Rk/sqrt(s[bl[q]].m);
            cq_cnt[k]=cnt;
        }
        #pragma omp parallel for schedule(static) if(n>vp_cq_min())
        for(int i=0;i<n+2;i++)cq_ts[i]=0;
        #pragma omp parallel for schedule(static) if(n>vp_cq_min())
        for(int k=0;k<n;k++)for(int q=0;q<cq_cnt[k];q++){
            #pragma omp atomic
            cq_ts[cq_b[cq_off[k]+q]+2]++;}
        for(int i=0;i<n;i++)cq_ts[i+2]+=cq_ts[i+1];
        #pragma omp parallel for schedule(static) if(n>vp_cq_min())
        for(int k=0;k<n;k++)for(int q=0;q<cq_cnt[k];q++){int p;
            #pragma omp atomic capture
            p=cq_ts[cq_b[cq_off[k]+q]+1]++;
            cq_l[p]=(int)(cq_off[k]+q);}
        #pragma omp parallel for schedule(dynamic,256) if(n>vp_cq_min())
        for(int i=0;i<n;i++){int*l=cq_l+cq_ts[i];const int m=cq_ts[i+1]-cq_ts[i];double sum=0;
            for(int x=1;x<m;x++){const int v=l[x];int y=x-1;while(y>=0&&l[y]>v){l[y+1]=l[y];y--;}l[y+1]=v;}
            for(int x=0;x<m;x++)sum+=cq_v[l[x]];
            vp_coupled_om2[i]=sum;}
    }
    /* GFS_VAR_COUPLED_DIAG=1 (2026-12-03): DIAGNOSTIC, no effect on the evolution. For the cell with the largest
     * coupled frequency, print each face: neighbour, d, d/sqrt(V), area, K, lever L = |n/2 - c/d| and the offset
     * |c - d n/2| of the face centroid from the pair midpoint, and the neighbour's frequency. */
    if(getenv("GFS_VAR_COUPLED_DIAG")){
        int wk=-1;double wo=0;for(int i=0;i<n;i++)if(vp_coupled_om2[i]>wo){wo=vp_coupled_om2[i];wk=i;}
        if(wk>=0&&vp_probe_k<0){          /* record the face of largest lever of the worst cell for the probe (operator.c) */
            double bl=0;
            for(int a=start[wk];a<start[wk+1];a++){const int e=inc[a];const SharedEdge ed=g->edge[e];const GfsFvNativeFace*f=ed.f;
                const int first=ed.i==wk,o=first?ed.j:ed.i;if(o<0||o>=n||f->mirror||L[e]<=bl)continue;bl=L[e];
                vp_probe_k=wk;vp_probe_o=o;vp_probe_A=f->area;vp_probe_L=L[e];
                vp_probe_phi=K[e]*(1/g->diag[wk]+1/g->diag[o])/2;
                for(int t=0;t<2;t++){const double nout=first?f->normal[t]:-f->normal[t],crel=first?f->centroid[t]:f->centroid[t]-f->r[t];vp_probe_l[t]=.5*nout-crel/f->distance;}}
            if(vp_probe_k>=0)fprintf(stderr,"[COUPLED_DIAG] probe pair %d-%d A %.4g L %.4g phi %.6f predicted G entry A L (1-phi) %.4g, Gamma_k %.4g Gamma_o %.4g\n",
                vp_probe_k,vp_probe_o,vp_probe_A,vp_probe_L,vp_probe_phi,vp_probe_A*vp_probe_L*(1-vp_probe_phi),gamma*s[vp_probe_k].P/s[vp_probe_k].V,gamma*s[vp_probe_o].P/s[vp_probe_o].V);
        }
        if(wk>=0){
            fprintf(stderr,"[COUPLED_DIAG] cell %d omega %.4g V %.4g m %.4g P %.4g W %.6g\n",wk,sqrt(wo),s[wk].V,s[wk].m,s[wk].P,s[wk].W);
            for(int a=start[wk];a<start[wk+1];a++){const int e=inc[a];const SharedEdge ed=g->edge[e];const GfsFvNativeFace*f=ed.f;
                const int first=ed.i==wk,o=first?ed.j:ed.i;double off=0;
                for(int t=0;t<2;t++){const double crel=first?f->centroid[t]:f->centroid[t]-f->r[t];const double nout=first?f->normal[t]:-f->normal[t];const double u=crel-.5*f->distance*nout;off+=u*u;}
                fprintf(stderr,"[COUPLED_DIAG]   face %d nb %d d %.4g d/h %.4g area %.4g K %.4g L %.4g offset %.4g (offset/h %.4g) nb omega %.4g W_nb %.6g\n",
                    e,o,f->distance,f->distance/sqrt(s[wk].V),f->area,K[e],L[e],sqrt(off),sqrt(off)/sqrt(s[wk].V),o>=0&&o<n?sqrt(vp_coupled_om2[o]):0,o>=0&&o<n?s[o].W:0);}
        }
    }
    free(start);free(inc);free(K);free(L);free(R);
    return 1;
}
/* GFS_VAR_SITE_NORM=1 (2026-12-07, user: "implement up to the least-norm correction"; default off; section 7 of
 * Docs/GENERATOR_VELOCITY_CLOSURE_2026-12-07.md). The generator (site) of a cell moves with s = v + delta, where delta is
 * the correction that makes the centroid follow the cell velocity for the kinematic rates of this evaluation:
 *   e = (C - 1) v + D a_kin ,   delta = -J e   (J = ms Jacobi sweeps of C delta = -e with the 2x2 blocks C_ii; e = 0 and
 *   delta = 0 where the weights already do it: 1D-like meshes), weights follow the sites: da = B_K tau(delta), tau = the
 *   kinematic load of the site motion (faces keep following the fluid).
 * Closed bookkeeping (cell pressures): extra volume rate dV = Q delta + H da enters Vdot (thermal work -P dV), and the
 * momentum gets F = -[(C - 1)^T + T^T B_K D^T] J^T y,  y = f~ + d(p~.tau)/d delta,  f~ = Q^T P, p~ = B_K H^T P, so that
 * sum F.v = sum P dV for any state. The runner drifts the generators with v + delta (gfs_var_generator_drift). */
static int vp_site_norm(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_SITE_NORM");v=e&&!strcmp(e,"1");}return v;}
static void sn_C(const GfsVarPressureWorkspace*w,int n,const double(*in)[2],double(*out)[2]){
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;double acc[2]={0,0};
  if(g->V>0)for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;const int j=f->j;if(j<0)continue;
   double dj[2]={0,0};if(j<n)for(int d=0;d<2;d++)dj[d]=vp_sign(f->mirror,d)*in[j][d];
   for(int m=0;m<f->count;m++){const GfsFvPoint*P=g->point+f->point+m;const double*x=P->x;
    const double gen=P->weight*((x[0]*in[i][0]+x[1]*in[i][1])+((f->r[0]-x[0])*dj[0]+(f->r[1]-x[1])*dj[1]))/f->distance;
    acc[0]+=(x[0]-g->centroid[0])*gen;acc[1]+=(x[1]-g->centroid[1])*gen;}}
  out[i][0]=g->V>0?acc[0]/g->V:0;out[i][1]=g->V>0?acc[1]/g->V:0;}
}
static void sn_CT(const GfsVarPressureWorkspace*w,int n,const double(*q)[2],double(*out)[2],double*fn){
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;double own[2]={0,0};
  for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;const int j=f->j;const long sl=vp_fo[i]+k;fn[2*sl]=fn[2*sl+1]=0;
   if(j<0||!(g->V>0))continue;double ai[2]={0,0},aj[2]={0,0};
   for(int m=0;m<f->count;m++){const GfsFvPoint*P=g->point+f->point+m;const double*x=P->x;
    const double ph=P->weight*(q[i][0]*(x[0]-g->centroid[0])+q[i][1]*(x[1]-g->centroid[1]))/f->distance;
    ai[0]+=ph*x[0];ai[1]+=ph*x[1];aj[0]+=ph*(f->r[0]-x[0]);aj[1]+=ph*(f->r[1]-x[1]);}
   own[0]+=ai[0]/g->V;own[1]+=ai[1]/g->V;if(j<n){fn[2*sl]=aj[0]/g->V;fn[2*sl+1]=aj[1]/g->V;}}
  out[i][0]=own[0];out[i][1]=own[1];}
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int t=0;t<n;t++){double a0=0,a1=0;
  for(long z=vp_io[t];z<vp_io[t+1];z++){if(!(vp_inc[z]&2))continue;const long sl=vp_inc[z]>>2;const int i=vp_own[sl];
   const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-vp_fo[i]);a0+=vp_sign(f->mirror,0)*fn[2*sl];a1+=vp_sign(f->mirror,1)*fn[2*sl+1];}
  out[t][0]+=a0;out[t][1]+=a1;}
}
static void sn_BK(const SharedGraph*g,int sweeps,const double*b,double*u,double*res,double*x){
 const int n=g->n;
 #pragma omp parallel for schedule(static) if(n>vp_par_min())
 for(int i=0;i<n;i++)u[i]=0;
 for(int it=0;it<sweeps;it++){shared_residual(g,b,u,res);shared_block_solve(g,res,x);
  #pragma omp parallel for schedule(static) if(n>vp_par_min())
  for(int i=0;i<n;i++)u[i]+=.5*x[i];}
}
/* GFS_VAR_PAIR_SPRING=f (2026-12-07, user: "a repulsive force from the distance of two generators"; default 0 = off).
 * Two generators that share a face and are closer than r0 = f sqrt(V_ij) (V_ij = mean volume of the two cells) repel
 * each other with the linear spring F = k (r0 - d) along their line, k = gamma P_ij V_ij / r0^2 = gamma P_ij / f^2 in 2D
 * (energy 1/2 gamma P V at d = 0; frequency sqrt(2 k / m) ~ c / (f h), inside the step limit through vp_ps_om2).
 * A wall face (reflecting wall, fixed solid facet) is the pair of the generator with its own mirror image (distance
 * 2 x gap): the same rule keeps generators off walls. The work of the force is exchanged with the heat of the two cells
 * (half each): d changes only through the generator velocities, so what an approach stores is what the separation
 * returns (reversible up to the change of k), and the total energy is exact. No force with exterior samples. */
static double*vp_ps_om2=NULL;static int vp_ps_cap=0,vp_ps_n=0;
static double vp_pair_spring(void){static double v=-1;if(v<0){const char*e=getenv("GFS_VAR_PAIR_SPRING");v=e?atof(e):0;if(!(v>0)||!isfinite(v))v=0;}return v;}
static double (*vp_gdrift)[2]=NULL;static int vp_gdrift_cap=0,vp_gdrift_n=0;static const GfsVarPressureWorkspace*vp_gdrift_w=NULL;
/* correction of the generator velocity of the first cap cells from the last evaluation of workspace w (0 if none) */
int gfs_var_generator_drift(const GfsVarPressureWorkspace*w,int cap,double(*out)[2]){
 if(!w||w!=vp_gdrift_w||!vp_gdrift)return 0;
 const int m=cap<vp_gdrift_n?cap:vp_gdrift_n;for(int i=0;i<m;i++){out[i][0]=vp_gdrift[i][0];out[i][1]=vp_gdrift[i][1];}return vp_gdrift_n;}
static int material_fraction_response(GfsVarPressureWorkspace *w,GfsVarPressureState *s,
                                      FaceShapeCell *c,GfsVarPressureRate *r,double *heat_total,int *active)
{
    const int n=w->c.n;
    SharedGraph graph={0};int ok=0,solves=0;
    double *deposition=vp_calloc(n,sizeof(double));if(!deposition)return 0;
    GfsVarPressureAudit audit={0};
    double started=omp_get_wtime();
    if(!pressure_network(w,s,c,&graph,&audit,deposition,&solves))goto done;
    *active=audit.active;w->performance.linear_solves+=solves;w->performance.linear_seconds+=omp_get_wtime()-started;
    if(vp_bound_coupled()&&!coupled_frequency(w,s,&graph))goto done;
    double*sn_p2=NULL;
    if(vp_site_norm()&&!vp_no_kinematic()&&vp_metric_split()>=2&&vp_weight_local()&&vp_inc_ok&&vp_inc_n==n&&vp_inc_geom==w->mesh.geometry&&!vp_halo_sync&&!vp_cen_have){
     static int ms=-1;static double om=-1;if(ms<0){const char*e=getenv("GFS_VAR_SITE_SWEEPS");ms=e?atoi(e):12;if(ms<1)ms=1;e=getenv("GFS_VAR_SITE_OMEGA");om=e?atof(e):1;if(!(om>0))om=1;}
     const int msw=vp_weight_local();const long T=vp_fo[n];
     double(*vv)[2]=malloc((size_t)n*sizeof(*vv)),(*ee)[2]=malloc((size_t)n*sizeof(*ee)),(*dl)[2]=vp_calloc((size_t)n+1,sizeof(*dl)),(*tv)[2]=malloc((size_t)n*sizeof(*tv));
     double(*yy)[2]=vp_calloc((size_t)n+1,sizeof(*yy)),(*qq)[2]=vp_calloc((size_t)n+1,sizeof(*qq)),(*Ci)[4]=malloc((size_t)n*sizeof(*Ci));
     double*fn=malloc((2*(size_t)T+2)*sizeof(double)),*tau=vp_calloc((size_t)n+1,sizeof(double)),*da=malloc((size_t)n*sizeof(double)),*lt=malloc((size_t)n*sizeof(double));
     double*pt=malloc((size_t)n*sizeof(double)),*nq=malloc((size_t)n*sizeof(double)),*res=malloc((size_t)n*sizeof(double)),*xx=malloc((size_t)n*sizeof(double));
     sn_p2=malloc((size_t)n*sizeof(double));
     if(!vv||!ee||!dl||!tv||!yy||!qq||!Ci||!fn||!tau||!da||!lt||!pt||!nq||!res||!xx||!sn_p2){fprintf(stderr,"[site norm] allocation failed\n");goto done;}
     #pragma omp parallel for schedule(static) if(n>vp_par_min())
     for(int i=0;i<n;i++){vv[i][0]=s[i].v[0];vv[i][1]=s[i].v[1];}
     sn_C(w,n,(const double(*)[2])vv,tv);
     /* e = C v - v + D a_kin; inverse of the diagonal blocks C_ii */
     #pragma omp parallel for schedule(static) if(n>vp_par_min())
     for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;double e0=tv[i][0]-vv[i][0],e1=tv[i][1]-vv[i][1],c00=0,c01=0,c10=0,c11=0;
      if(g->V>0)for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;const int j=f->j;if(j<0)continue;
       if(j<n&&!f->mirror&&j!=i){const double b=f->area*(graph.kin[i]-graph.kin[j])/(2*f->distance*g->V);e0+=b*(f->centroid[0]-g->centroid[0]);e1+=b*(f->centroid[1]-g->centroid[1]);}
       for(int m=0;m<f->count;m++){const GfsFvPoint*P=g->point+f->point+m;const double*x=P->x,wq=P->weight/(f->distance*g->V),a0=x[0]-g->centroid[0],a1=x[1]-g->centroid[1];
        c00+=wq*a0*x[0];c01+=wq*a0*x[1];c10+=wq*a1*x[0];c11+=wq*a1*x[1];}}
      const double det=c00*c11-c01*c10;
      if(g->V>0&&fabs(det)>1e-6){Ci[i][0]=c11/det;Ci[i][1]=-c01/det;Ci[i][2]=-c10/det;Ci[i][3]=c00/det;}else{Ci[i][0]=Ci[i][3]=1;Ci[i][1]=Ci[i][2]=0;e0=e1=0;}
      ee[i][0]=e0;ee[i][1]=e1;}
     for(int it=0;it<ms;it++){sn_C(w,n,(const double(*)[2])dl,tv);
      #pragma omp parallel for schedule(static) if(n>vp_par_min())
      for(int i=0;i<n;i++){const double r0=-ee[i][0]-tv[i][0],r1=-ee[i][1]-tv[i][1];dl[i][0]+=om*(Ci[i][0]*r0+Ci[i][1]*r1);dl[i][1]+=om*(Ci[i][2]*r0+Ci[i][3]*r1);}}
     {static long dc=0;if(dc++%500==0){sn_C(w,n,(const double(*)[2])dl,tv);double se=0,sr=0,dmin=1e300;for(int i=0;i<n;i++){const double h2=w->mesh.geometry[i].V;if(!(h2>0))continue;
        se+=(ee[i][0]*ee[i][0]+ee[i][1]*ee[i][1])/h2;const double r0=ee[i][0]+tv[i][0],r1=ee[i][1]+tv[i][1];sr+=(r0*r0+r1*r1)/h2;const double det=1/(Ci[i][0]*Ci[i][3]-Ci[i][1]*Ci[i][2]);if(det<dmin)dmin=det;}
       fprintf(stderr,"[site norm] rms e/sqrtV %.4e, residual after %d sweeps (omega %.2f) %.4e, smallest det C_ii %.3g\n",sqrt(se/n),ms,om,sqrt(sr/n),dmin);}}
     /* weights follow the sites: tau(delta) on the edges (serial, edge order), da = B_K tau */
     for(int k=0;k<graph.nf;k++){const SharedEdge e=graph.edge[k];const GfsFvNativeFace*f=e.f;if(e.i==e.j)continue;
      const double coef=2*f->distance*shared_edge_K(e);double gen=0;
      for(int d=0;d<2;d++)gen+=(f->centroid[d]*dl[e.i][d]+(f->r[d]-f->centroid[d])*vp_sign(f->mirror,d)*dl[e.j][d])/f->distance;
      tau[e.i]-=coef*gen;tau[e.j]+=coef*gen;}
     sn_BK(&graph,msw,tau,da,res,xx);
     /* volume rate of the site motion into the bisector rate; weight rates; load l~ = H^T P */
     #pragma omp parallel for schedule(static) if(n>vp_par_min())
     for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;double dq=0,l=0,own[2]={0,0};
      for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;const int j=f->j;const long sl=vp_fo[i]+k;fn[2*sl]=fn[2*sl+1]=0;if(j<0)continue;
       double gen=0;for(int d=0;d<2;d++){gen+=f->centroid[d]*dl[i][d]/f->distance;if(j<n)gen+=(f->r[d]-f->centroid[d])*vp_sign(f->mirror,d)*dl[j][d]/f->distance;}
       dq+=f->area*gen;
       for(int d=0;d<2;d++){own[d]+=s[i].P*f->area*f->centroid[d]/f->distance;if(j<n)fn[2*sl+d]=s[i].P*f->area*(f->r[d]-f->centroid[d])/f->distance;}
       if(!f->mirror&&j!=i)l+=f->area*(s[i].P-(j<n?s[j].P:0))/(2*f->distance);}
      w->bv[i]+=dq;lt[i]=l;yy[i][0]=own[0];yy[i][1]=own[1];}
     #pragma omp parallel for schedule(static) if(n>vp_par_min())
     for(int t=0;t<n;t++){double a0=0,a1=0;
      for(long z=vp_io[t];z<vp_io[t+1];z++){if(!(vp_inc[z]&2))continue;const long sl=vp_inc[z]>>2;const int i=vp_own[sl];
       const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-vp_fo[i]);a0+=vp_sign(f->mirror,0)*fn[2*sl];a1+=vp_sign(f->mirror,1)*fn[2*sl+1];}
      yy[t][0]+=a0;yy[t][1]+=a1;graph.rate[t]+=da[t];graph.kin[t]+=da[t];}
     sn_BK(&graph,msw,lt,pt,res,xx);
     for(int k=0;k<graph.nf;k++){const SharedEdge e=graph.edge[k];const GfsFvNativeFace*f=e.f;if(e.i==e.j)continue;
      const double gq=2*f->distance*shared_edge_K(e)*(pt[e.i]-pt[e.j]);
      for(int d=0;d<2;d++){yy[e.i][d]-=gq*f->centroid[d]/f->distance;yy[e.j][d]-=gq*vp_sign(f->mirror,d)*(f->r[d]-f->centroid[d])/f->distance;}}
     /* q = J^T y */
     #pragma omp parallel for schedule(static) if(n>vp_par_min())
     for(int i=0;i<n;i++){tv[i][0]=yy[i][0];tv[i][1]=yy[i][1];}
     for(int it=0;it<ms;it++){
      #pragma omp parallel for schedule(static) if(n>vp_par_min())
      for(int i=0;i<n;i++){ee[i][0]=om*(Ci[i][0]*tv[i][0]+Ci[i][2]*tv[i][1]);ee[i][1]=om*(Ci[i][1]*tv[i][0]+Ci[i][3]*tv[i][1]);qq[i][0]+=ee[i][0];qq[i][1]+=ee[i][1];}
      sn_CT(w,n,(const double(*)[2])ee,vv,fn);
      #pragma omp parallel for schedule(static) if(n>vp_par_min())
      for(int i=0;i<n;i++){tv[i][0]-=vv[i][0];tv[i][1]-=vv[i][1];}}
     /* F = -(C^T - 1) q - T^T B_K D^T q */
     sn_CT(w,n,(const double(*)[2])qq,vv,fn);
     #pragma omp parallel for schedule(static) if(n>vp_par_min())
     for(int i=0;i<n;i++){r[i].force[0]+=qq[i][0]-vv[i][0];r[i].force[1]+=qq[i][1]-vv[i][1];}
     #pragma omp parallel for schedule(static) if(n>vp_par_min())
     for(int t=0;t<n;t++){double acc=0;
      for(long z=vp_io[t];z<vp_io[t+1];z++){const long sl=vp_inc[z]>>2;const int role=(int)(vp_inc[z]&3),i=vp_own[sl];
       const GfsFvGeometry*g=w->mesh.geometry+i;const GfsFvNativeFace*f=g->face+(sl-vp_fo[i]);const int j=f->j;
       if(j<0||j>=n||f->mirror||j==i||!(g->V>0))continue;
       const double b0=f->area*(f->centroid[0]-g->centroid[0])/(2*f->distance*g->V),b1=f->area*(f->centroid[1]-g->centroid[1])/(2*f->distance*g->V);
       if(role&1)acc+=b0*qq[t][0]+b1*qq[t][1];if(role&2)acc-=b0*qq[i][0]+b1*qq[i][1];}
      nq[t]=acc;}
     sn_BK(&graph,msw,nq,sn_p2,res,xx);
     #pragma omp parallel for schedule(static) if(n>vp_par_min())
     for(int i=0;i<n;i++)graph.peff[i]-=sn_p2[i];
     if(vp_gdrift_cap<n){free(vp_gdrift);vp_gdrift=malloc((size_t)n*sizeof(*vp_gdrift));vp_gdrift_cap=vp_gdrift?n:0;}
     if(vp_gdrift){for(int i=0;i<n;i++){vp_gdrift[i][0]=dl[i][0];vp_gdrift[i][1]=dl[i][1];}vp_gdrift_n=n;vp_gdrift_w=w;}
     {static long calls=0;if(calls++%500==0){double se=0,sd=0;for(int i=0;i<n;i++){const double h2=w->mesh.geometry[i].V;if(!(h2>0))continue;se+=(ee[i][0]*0);sd+=(dl[i][0]*dl[i][0]+dl[i][1]*dl[i][1])/h2;}
       fprintf(stderr,"[site norm] cells %d rms |delta|/sqrtV %.4e\n",n,sqrt(sd/n));(void)se;}}
     free(vv);free(ee);free(dl);free(tv);free(yy);free(qq);free(Ci);free(fn);free(tau);free(da);free(lt);free(pt);free(nq);free(res);free(xx);
    }
    if(!vp_no_kinematic())kinetic_trace_transpose(w,c,r,&graph);
    if(sn_p2){for(int i=0;i<n;i++)graph.peff[i]+=sn_p2[i];free(sn_p2);sn_p2=NULL;}
    /* GFS_VAR_CENTROID_FIT: reaction of the centroid term. The right-hand side -N^T omega g0 depends on the velocities
     * through g0 = (C - 1) v; with p = peff (the K-slip of the load, as in kinetic_trace_transpose) the force is
     * -(C - 1)^T z, z_i = omega_i sum_f beta_if (p_i - p_j): on i  z_i - C_ii^T z_i, on a neighbour j  -C_ij^T z_i
     * (C^T z as the offset force above: 1/(V d_f) int_f [z.(x - c_i)] (x - x_i) dA and ... (x_j - x) dA). No heat. */
    if(vp_cen_have&&vp_cen_geom==w->mesh.geometry){
      double*fn=vp_calloc(2*(size_t)vp_fo[n]+2,sizeof(double)),(*fs)[2]=vp_calloc((size_t)n+1,sizeof(*fs));
      if(!fn||!fs){free(fn);free(fs);goto done;}
      vp_cen_forward(n,graph.peff,NULL,vp_cen_z);
      #pragma omp parallel for schedule(static) if(n>vp_par_min())
      for(int i=0;i<n;i++){
       const GfsFvGeometry*g=w->mesh.geometry+i;const double V=g->V,z0=vp_cen_z[i][0],z1=vp_cen_z[i][1];
       if(!(V>0)||(z0==0&&z1==0))continue;
       double gii[2]={0,0};
       for(int q=0;q<g->faces;q++){
        const GfsFvNativeFace*f=g->face+q;const int j=f->j;if(j<0||j>=n)continue;
        double ai[2]={0,0},aj[2]={0,0};
        for(int m=0;m<f->count;m++){
         const GfsFvPoint*P=g->point+f->point+m;const double*x=P->x;
         const double ph=P->weight*(z0*(x[0]-g->centroid[0])+z1*(x[1]-g->centroid[1]))/f->distance;
         ai[0]+=ph*x[0];ai[1]+=ph*x[1];aj[0]+=ph*(f->r[0]-x[0]);aj[1]+=ph*(f->r[1]-x[1]);
        }
        gii[0]+=ai[0]/V;gii[1]+=ai[1]/V;
        const long sl=vp_fo[i]+q;fn[2*sl]=-aj[0]/V;fn[2*sl+1]=-aj[1]/V;
       }
       fs[i][0]=z0-gii[0];fs[i][1]=z1-gii[1];
      }
      #pragma omp parallel for schedule(static) if(n>vp_par_min())
      for(int t=0;t<n;t++){
       double a0=fs[t][0],a1=fs[t][1];
       for(long q=vp_io[t];q<vp_io[t+1];q++){
        if(!(vp_inc[q]&2))continue;
        const long sl=vp_inc[q]>>2;const int i=vp_own[sl];const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-vp_fo[i]);
        a0+=vp_sign(f->mirror,0)*fn[2*sl];a1+=vp_sign(f->mirror,1)*fn[2*sl+1];
       }
       r[t].force[0]+=a0;r[t].force[1]+=a1;
      }
      free(fn);free(fs);
    }
    /* reaction of the local ownership constraint (shared_graph.inc, GFS_VAR_OWNERSHIP_LOCAL): the two
     * generators of an edge held at the limit are pushed apart with 2 lambda r */
    for(int k=0;k<graph.nf;k++){
        if(graph.lam[k]==0)continue;
        const SharedEdge e=graph.edge[k];const GfsFvNativeFace*f=e.f;const double l=fabs(graph.lam[k]);
        for(int d=0;d<2;d++){r[e.i].force[d]-=2*l*f->r[d];r[e.j].force[d]+=vp_sign(f->mirror,d)*2*l*f->r[d];}
    }
    if(vp_jump_complement())for(int k=0;k<graph.nf;k++){
        SharedEdge e=graph.edge[k];const GfsFvNativeFace*f=e.f;const int i=e.i,j=e.j;
        if(f->mirror)continue;
        const double z=.5*((graph.rate[i]-graph.rate[j])-(graph.kin[i]-graph.kin[j]))/f->distance;
        const double q=(1-face_jump_weight(w,i,f,vp_jump_mode(0)))*f->area*(e.left_z+e.right_z)*z;
        double g0=0,ni=0,nj=0;
        for(int d=0;d<2;d++){
            g0+=(f->centroid[d]*s[i].v[d]+(f->r[d]-f->centroid[d])*s[j].v[d])/f->distance;
            ni+=f->normal[d]*s[i].v[d];nj+=f->normal[d]*s[j].v[d];
            r[i].force[d]+=q*(f->centroid[d]/f->distance-.5*f->normal[d]);
            r[j].force[d]+=q*((f->r[d]-f->centroid[d])/f->distance-.5*f->normal[d]);
        }
        c[i].cov_work+=.5*q*(g0-ni);c[j].cov_work+=.5*q*(g0-nj);
    }
    /* GFS_VAR_OFFSET_SPRING=beta (2026-12-07, user's choice "(3b) offset potential"; default 0 = off). Cause it addresses
     * (runs/JOBS.txt, diagnostic GFS_VAR_CENTROID_DIAG): one weight per cell fixes the volume of a cell, not its first moment,
     * so nothing ties the centroid c_i of a cell to its momentum and the offset d_i = x_i - c_i has no restoring force.
     * Each cell gets the acoustic strain energy of the strain |d_i|/h_i, e_i = 1/2 k_i |d_i|^2 with
     * k_i = beta gamma P_i V_i / h_i^2 (h_i^2 = V_i in 2D; an offset then oscillates at the sound-crossing frequency of
     * its cell for beta = 1, inside the acoustic step limit). The forces are -de_i/dx at frozen k_i and weights, with the
     * centroid derivative of a Laguerre cell (a point x of the face i|j moves along the normal by
     * [(x-x_i).dx_i + (x_j-x).dx_j]/d): on i  -k_i (d_i - g_ii), on a neighbour j  +k_i g_ij,
     *   g_ii = 1/V_i sum_f 1/d_f int_f [d_i.(x-c_i)] (x-x_i) dA,   g_ij = 1/(V_i d_f) int_f [d_i.(x-c_i)] (x_j-x) dA.
     * They sum to zero for a cell without fixed facets (momentum; a solid facet does not move and takes the rest). The work
     * of the forces of cell i is exchanged with the heat of cell i (heat_i = -sum_k F_k.v_k), so the total energy is exact
     * and e_i is part of the thermal energy of its cell, not a separate store. Fixed solid facets and exterior samples take
     * no force and no work. Parallel: per-cell terms, then a gather over the incidence lists in slot order. */
    {static double beta=-1;if(beta<0){const char*e=getenv("GFS_VAR_OFFSET_SPRING");beta=e?atof(e):0;if(!(beta>0)||!isfinite(beta))beta=0;}
     if(beta>0){
      const int par=vp_inc_ok&&vp_inc_n==n&&vp_inc_geom==w->mesh.geometry&&n>vp_par_min();
      long*fo=par?vp_fo:malloc((size_t)(n+1)*sizeof(long));
      if(!fo)goto done;
      if(!par){fo[0]=0;for(int i=0;i<n;i++)fo[i+1]=fo[i]+w->mesh.geometry[i].faces;}
      double*fn=vp_calloc(2*(size_t)fo[n]+2,sizeof(double)),(*fs)[2]=vp_calloc((size_t)n+1,sizeof(*fs));
      if(!fn||!fs){free(fn);free(fs);if(!par)free(fo);goto done;}
      const double gam=w->c.gamma;
      #pragma omp parallel for schedule(static) if(n>vp_par_min())
      for(int i=0;i<n;i++){
       const GfsFvGeometry*g=w->mesh.geometry+i;const double V=g->V;if(!(V>0))continue;
       const double d0=-g->centroid[0],d1=-g->centroid[1];      /* d_i = x_i - c_i (the stored centroid is relative to the generator) */
       if(d0==0&&d1==0)continue;
       const double k=beta*gam*s[i].P;                            /* gamma P V / h^2, h^2 = V */
       double gii[2]={0,0},power=0;
       for(int q=0;q<g->faces;q++){
        const GfsFvNativeFace*f=g->face+q;const int j=f->j;if(j<0)continue;      /* a fixed solid facet does not move */
        double ai[2]={0,0},aj[2]={0,0};
        for(int m=0;m<f->count;m++){
         const GfsFvPoint*P=g->point+f->point+m;const double*x=P->x;
         const double ph=P->weight*(d0*(x[0]-g->centroid[0])+d1*(x[1]-g->centroid[1]))/f->distance;
         ai[0]+=ph*x[0];ai[1]+=ph*x[1];aj[0]+=ph*(f->r[0]-x[0]);aj[1]+=ph*(f->r[1]-x[1]);
        }
        gii[0]+=ai[0]/V;gii[1]+=ai[1]/V;
        if(j<n){const long sl=fo[i]+q;
         for(int t=0;t<2;t++){const double F=k*aj[t]/V;fn[2*sl+t]=F;power+=F*vp_sign(f->mirror,t)*s[j].v[t];}}
       }
       for(int t=0;t<2;t++){const double F=-k*((t?d1:d0)-gii[t]);fs[i][t]=F;power+=F*s[i].v[t];}
       deposition[i]-=power;
      }
      if(par){
       #pragma omp parallel for schedule(static)
       for(int t=0;t<n;t++){
        double a0=fs[t][0],a1=fs[t][1];
        for(long q=vp_io[t];q<vp_io[t+1];q++){
         if(!(vp_inc[q]&2))continue;
         const long sl=vp_inc[q]>>2;const int i=vp_own[sl];const GfsFvNativeFace*f=w->mesh.geometry[i].face+(sl-vp_fo[i]);
         a0+=vp_sign(f->mirror,0)*fn[2*sl];a1+=vp_sign(f->mirror,1)*fn[2*sl+1];
        }
        r[t].force[0]+=a0;r[t].force[1]+=a1;
       }
      }else{
       for(int i=0;i<n;i++){
        const GfsFvGeometry*g=w->mesh.geometry+i;r[i].force[0]+=fs[i][0];r[i].force[1]+=fs[i][1];
        for(int q=0;q<g->faces;q++){const GfsFvNativeFace*f=g->face+q;const int j=f->j;if(j<0||j>=n)continue;
         const long sl=fo[i]+q;for(int t=0;t<2;t++)r[j].force[t]+=vp_sign(f->mirror,t)*fn[2*sl+t];}
       }
       free(fo);
      }
      free(fn);free(fs);
     }}
    vp_ps_n=0;
    if(vp_pair_spring()>0){
     const double fr=vp_pair_spring(),gam=w->c.gamma;long nact=0;double dmin=1e300;
     if(vp_ps_cap<n){free(vp_ps_om2);vp_ps_om2=malloc((size_t)n*sizeof(double));vp_ps_cap=vp_ps_om2?n:0;}
     if(!vp_ps_om2)goto done;
     #pragma omp parallel for schedule(static) reduction(+:nact) reduction(min:dmin) if(n>vp_par_min())
     for(int i=0;i<n;i++){
      const GfsFvGeometry*g=w->mesh.geometry+i;double F0=0,F1=0,ht=0,om2=0;
      for(int k=0;k<g->faces;k++){
       const GfsFvNativeFace*f=g->face+k;const int j=f->j;
       const double d=hypot(f->r[0],f->r[1]);if(!(d>0))continue;
       /* v257: a face to an exterior sample (j >= n: a held cell of a patch, a cell of another rank, an inflow / outflow
        * sample) acts on this cell's side with the sample's state, as every other face does; the sample's own side is
        * computed where it is a cell. Before, a patch cell next to a sample missed that spring (1 vs 4 ranks differed). */
       const GfsVarPressureState*sj=j<0?s+i:j<n?s+j:vp_cyl_state(w,s,j);
       static double pref=-1;if(pref<0){const char*e=getenv("GFS_VAR_PAIR_SPRING_PREF");pref=e?atof(e):0;if(!(pref>0))pref=0;}
       /* GFS_VAR_PAIR_SPRING_PREF=P (TEST v255): a constant pressure scale for the stiffness instead of the pressure of the
        * pair (with the pair pressure the stiffness follows the compression of the very cells it pushes apart) */
       /* v258: the pressure of an exterior sample from its own U and V (the states that the distributed runner hands over
        * carry P = 0 for samples; cells get P from the operator) */
       const double Pj=j>=n&&sj->V>0?(gam-1)*sj->U/sj->V:sj->P;
       const double Vb=.5*(s[i].V+sj->V),Pb=pref>0?pref:.5*(s[i].P+Pj),r0=fr*sqrt(Vb);
       const double kk=gam*Pb/(fr*fr);
       /* v254: the step limit of the spring also for a pair that is still outside the range but within 1.5 r0: the
        * steps of a macro step are chosen at its start, and a pair that enters the range during the step would
        * otherwise meet the stiffness without ticks (trace of the f = 0.2 failure: bursts of |v| up to 20 in ticks) */
       if(d<1.5*r0)om2+=2*kk/s[i].m;
       if(!(d<r0))continue;
       const double n0=f->r[0]/d,n1=f->r[1]/d;double vj0,vj1;
       if(j<0){const double vn=s[i].v[0]*f->normal[0]+s[i].v[1]*f->normal[1];vj0=s[i].v[0]-2*vn*f->normal[0];vj1=s[i].v[1]-2*vn*f->normal[1];}
       else{vj0=vp_sign(f->mirror,0)*sj->v[0];vj1=vp_sign(f->mirror,1)*sj->v[1];}
       const double mag=kk*(r0-d),dd=n0*(vj0-s[i].v[0])+n1*(vj1-s[i].v[1]);
       F0-=mag*n0;F1-=mag*n1;ht-=.5*mag*dd;nact++;if(d/sqrt(Vb)<dmin)dmin=d/sqrt(Vb);
      }
      r[i].force[0]+=F0;r[i].force[1]+=F1;deposition[i]+=ht;vp_ps_om2[i]=om2;
     }
     vp_ps_n=n;
     {static long calls=0;if(calls++%2000==0)fprintf(stderr,"[pair spring] f %.3g: %ld face records inside the range, smallest d/sqrtV %.4g\n",fr,nact,nact?dmin:0.);}
    }
    long double heat=0;
    static int nopair=-1;if(nopair<0){const char*e=getenv("GFS_VAR_CONTACT_NO_PAIR_FORCE");nopair=e&&!strcmp(e,"1");}
    #pragma omp parallel for schedule(static) if(n>vp_par_min())
    for(int i=0;i<n;i++){
        r[i].fraction_rate=r[i].Wdot=w->kd[i]=graph.rate[i];
        /* GFS_VAR_CONTACT_NO_PAIR_FORCE=1: DIAGNOSTIC ONLY (energy no longer closes): the ownership
         * contact still limits the weight rates but exerts no force on the generators. */
        {if(!nopair)for(int d=0;d<2;d++)r[i].force[d]+=c[i].contact_force[d];
         else for(int d=0;d<2;d++)deposition[i]+=c[i].contact_force[d]*s[i].v[d]; /* the unperformed work is booked as (signed) heat so the power audit closes */}
        if(pair_ledger)for(int d=0;d<2;d++)pair_ledger[i][8+d]+=c[i].contact_force[d];
        r[i].heat+=deposition[i];
    }
    for(int i=0;i<n;i++)heat+=deposition[i];      /* the sum in the serial order */
    /* GFS_VAR_CENTROID_DIAG=x0,y0,R[,every] (DIAGNOSTIC, print only, 2026-12-07): close-pair mode. For the cells whose
     * generator lies within R of (x0,y0): centroid velocity implied by the rates of this evaluation (generators at v,
     * weights at graph.rate = kinematic part graph.kin + pressure-jump part), from the face normal speed of the
     * Laguerre face (appendix: w_n = [(x-x_i).v_i + (x_j-x).v_j]/d + (Wdot_i-Wdot_j)/(2d)) integrated with the face
     * points: cdot = (int x w_n - c Vdot)/V. Its deviation from the cell velocity v_i is the rate at which the offset
     * x_i - c_i changes; reported along the offset direction (positive = offset grows), in sqrt(V) per unit time. */
    {static int on=-1;static double zx=0,zy=0,zr=0;static long every=50,calls=0;
     if(on<0){const char*e=getenv("GFS_VAR_CENTROID_DIAG");on=0;long ev=50;if(e&&(sscanf(e,"%lf,%lf,%lf,%ld",&zx,&zy,&zr,&ev)>=3||sscanf(e,"%lf:%lf:%lf:%ld",&zx,&zy,&zr,&ev)>=3)){on=1;every=ev>0?ev:1;}      /* ":" also: sbatch --export splits at "," */}
     if(on&&(calls++%every)==0){
      double sg[4]={0},sq[4]={0},soff=0,pmis=0,pp=0,pk=0,kk=0,rr=0;int cnt=0,skipped=0;double big[4]={0};
      for(int i=0;i<n;i++){
       const double ex=s[i].x[0]-zx,ey=s[i].x[1]-zy;if(ex*ex+ey*ey>zr*zr)continue;
       const GfsFvGeometry*g=w->mesh.geometry+i;const double V=g->V;if(!(V>0))continue;
       double M[3][2]={{0}},Vd[3]={0};int bad=0;
       for(int k=0;k<g->faces&&!bad;k++){
        const GfsFvNativeFace*f=g->face+k;const int j=f->j;
        if(j<0)continue;                    /* fixed solid facet: no motion */
        if(j>=n){bad=1;break;}               /* exterior sample: its rate is not in this graph */
        double vj[2];for(int d=0;d<2;d++)vj[d]=vp_sign(f->mirror,d)*s[j].v[d];
        const double dd=f->distance,rt=(graph.rate[i]-graph.rate[j])/(2*dd),rk=(graph.kin[i]-graph.kin[j])/(2*dd);
        double wsum=0,cx=0,cy=0;
        for(int q=0;q<f->count;q++){
         const GfsFvPoint*P=g->point+f->point+q;const double*x=P->x,wq=P->weight;
         const double gen=((x[0]*s[i].v[0]+x[1]*s[i].v[1])+((f->r[0]-x[0])*vj[0]+(f->r[1]-x[1])*vj[1]))/dd;
         const double wn[3]={gen+rt,gen+rk,gen};
         for(int m=0;m<3;m++){Vd[m]+=wq*wn[m];M[m][0]+=wq*x[0]*wn[m];M[m][1]+=wq*x[1]*wn[m];}
         wsum+=wq;cx+=wq*x[0];cy+=wq*x[1];
        }
        if(wsum>0)pmis=fmax(pmis,hypot(cx/wsum-f->centroid[0],cy/wsum-f->centroid[1])/sqrt(V));
       }
       if(bad){skipped++;continue;}
       const double*gc=g->centroid,oc=hypot(gc[0],gc[1]),h=sqrt(V);if(!(oc>0))continue;
       const double e0=-gc[0]/oc,e1=-gc[1]/oc;      /* offset direction x_i - c_i */
       double cd[3][2];for(int m=0;m<3;m++)for(int d=0;d<2;d++)cd[m][d]=(M[m][d]-gc[d]*Vd[m])/V;
       /* 0: total - v_i, 1: kinematic part - v_i, 2: pressure-jump part (total - kinematic), 3: generators only - v_i */
       double dv[4][2];for(int d=0;d<2;d++){dv[0][d]=cd[0][d]-s[i].v[d];dv[1][d]=cd[1][d]-s[i].v[d];dv[2][d]=cd[0][d]-cd[1][d];dv[3][d]=cd[2][d]-s[i].v[d];}
       for(int m=0;m<4;m++){const double al=-(dv[m][0]*e0+dv[m][1]*e1)/h,mg=hypot(dv[m][0],dv[m][1])/h;sg[m]+=al;sq[m]+=mg*mg;if(mg>big[m])big[m]=mg;}
       {double pg[2];for(int a=0;a<2;a++)pg[a]=c[i].gradv[a][0]*gc[0]+c[i].gradv[a][1]*gc[1];      /* anchoring error G_i (c_i - x_i) */
        pp+=pg[0]*pg[0]+pg[1]*pg[1];pk+=pg[0]*dv[1][0]+pg[1]*dv[1][1];kk+=dv[1][0]*dv[1][0]+dv[1][1]*dv[1][1];
        rr+=(dv[1][0]-pg[0])*(dv[1][0]-pg[0])+(dv[1][1]-pg[1])*(dv[1][1]-pg[1]);}
       soff+=oc/h;cnt++;
      }
      if(cnt)fprintf(stderr,"[CENTROID_DIAG] cells %d (skipped %d) mean offset/sqrtV %.4f | offset growth along the offset, mean [total kin slip gen] %.4f %.4f %.4f %.4f | rms |cdot-v|/sqrtV [total kin slip gen] %.4f %.4f %.4f %.4f | max %.3g %.3g %.3g %.3g | face-point check %.1e\n",
       cnt,skipped,soff/cnt,sg[0]/cnt,sg[1]/cnt,sg[2]/cnt,sg[3]/cnt,sqrt(sq[0]/cnt),sqrt(sq[1]/cnt),sqrt(sq[2]/cnt),sqrt(sq[3]/cnt),big[0],big[1],big[2],big[3],pmis);
      if(cnt)fprintf(stderr,"[CENTROID_DIAG] anchoring test: kinematic deviation vs G_i(c_i-x_i): cosine %.4f, |kin dev| rms %.4g, |G(c-x)| rms %.4g, residual rms %.4g (absolute velocity units)\n",
       pk/sqrt(fmax(pp*kk,1e-300)),sqrt(kk/cnt),sqrt(pp/cnt),sqrt(rr/cnt));
     }}
    /* GFS_VAR_FACE_RESID_DIAG=every (DIAGNOSTIC, print only, 2026-12-07, user: "the face velocity from the dynamic weights
     * does not match the generator velocity in 2D and above; the least-squares fit fails under some condition").
     * Per interior face: normal speed of the face at its centroid from the generators alone (gen), with the kinematic
     * weight rates (kin) and with the complete rates (tot), against the reconstructed fluid velocity there (target, mean
     * of the two linear traces). Area-weighted rms over all faces, in units of the rms normal velocity jump of the pairs. */
    {static long every=-1,calls=0;if(every<0){const char*e=getenv("GFS_VAR_FACE_RESID_DIAG");every=e?atol(e):0;if(every<0)every=0;}
     if(every>0&&(calls++%every)==0){
      double sa=0,sg=0,sk=0,st=0,sj=0,mk=0;long nf=0,nbad=0;
      #pragma omp parallel for schedule(static) reduction(+:sa,sg,sk,st,sj,nf,nbad) reduction(max:mk)
      for(int i=0;i<n;i++){
       const GfsFvGeometry*g=w->mesh.geometry+i;
       for(int q=0;q<g->faces;q++){
        const GfsFvNativeFace*f=g->face+q;const int j=f->j;if(j<=i||j>=n||f->mirror)continue;
        const double dd=f->distance,A=f->area;double gen=0,tar=0,jmp=0;
        for(int a2=0;a2<2;a2++){
         gen+=(f->centroid[a2]*s[i].v[a2]+(f->r[a2]-f->centroid[a2])*s[j].v[a2])/dd;
         double ti=s[i].v[a2],tj=s[j].v[a2];
         for(int e=0;e<2;e++){ti+=c[i].gradv[a2][e]*f->centroid[e];tj+=c[j].gradv[a2][e]*(f->centroid[e]-f->r[e]);}
         tar+=.5*(ti+tj)*f->normal[a2];jmp+=(s[j].v[a2]-s[i].v[a2])*f->normal[a2];
        }
        const double rk=gen+(graph.kin[i]-graph.kin[j])/(2*dd)-tar,rt=gen+(graph.rate[i]-graph.rate[j])/(2*dd)-tar,rg=gen-tar;
        sa+=A;sg+=A*rg*rg;sk+=A*rk*rk;st+=A*rt*rt;sj+=A*jmp*jmp;nf++;
        const double cs=sqrt(w->c.gamma*s[i].P*s[i].V/s[i].m);if(fabs(rk)>mk)mk=fabs(rk);if(fabs(rk)>.1*cs)nbad++;
       }
      }
      if(sa>0)fprintf(stderr,"[FACE_RESID_DIAG] faces %ld rms normal jump %.4e | face speed minus fluid speed, rms: generators only %.4e, + kinematic weight rates %.4e, complete rates %.4e | ratio kin/gen %.4f | max |kin resid| %.4e, faces above 0.1 c: %ld\n",
       nf,sqrt(sj/sa),sqrt(sg/sa),sqrt(sk/sa),sqrt(st/sa),sqrt(sk/fmax(sg,1e-300)),mk,nbad);
     }}
    /* GFS_VAR_GEN_DRIFT=1 (TEST, user 2026-12-07 "worth a look"; default off): the generator of a cell moves with the
     * reconstructed fluid velocity at its own position, v_i + G_i (x_i - c_i), instead of the cell-mean velocity v_i
     * (a generator that sits at the wall end of a compressing wall cell otherwise runs into the wall at the mean speed).
     * The library only provides the correction of the last evaluation; the runner adds it to the drift. The rates of the
     * operator are unchanged (they assume generators at v_i), so this is a consistency experiment, not a closed scheme. */
    {static int on=-1;if(on<0){const char*e=getenv("GFS_VAR_GEN_DRIFT");on=e&&!strcmp(e,"1");}
     if(on&&!vp_site_norm()){
      if(vp_gdrift_cap<n){free(vp_gdrift);vp_gdrift=malloc((size_t)n*sizeof(*vp_gdrift));vp_gdrift_cap=vp_gdrift?n:0;}
      if(vp_gdrift){
       #pragma omp parallel for schedule(static) if(n>vp_par_min())
       for(int i=0;i<n;i++){const double*gc=w->mesh.geometry[i].centroid;
        for(int a2=0;a2<2;a2++)vp_gdrift[i][a2]=-(c[i].gradv[a2][0]*gc[0]+c[i].gradv[a2][1]*gc[1]);}
       vp_gdrift_n=n;vp_gdrift_w=w;}
     }}
    *heat_total=heat; ok=1;
done:
    free(deposition);shared_free(&graph);
    return ok;
}
/* Rate of the material volume of every cell at the state of the last evaluation: bisector volume rate plus the
 * fluid flux relative to the bisectors (shared_graph.inc). */
int gfs_var_material_rate(const GfsVarPressureWorkspace*w,double*out){
 if(!w||!out||vp_vflux_n<w->c.n)return 0;
 for(int i=0;i<w->c.n;i++)out[i]=w->bv[i]+vp_vflux[i];
 if(vp_material_slip()&&vp_slipflux&&vp_slipflux_n>=w->c.n)for(int i=0;i<w->c.n;i++)out[i]+=vp_slipflux[i];
 return 1;
}

/* Merging generators (GFS_VAR_MERGE, v239): one generator at c replaces the cells cell[0..m-1] of the last
 * evaluation. A point x of an outer face (towards a neighbour k that is not in the group) satisfies
 * |x - o|^2 - W_o = |x - k|^2 - W_k for its owner o; the face stays where it is when the new generator has the
 * same power there, |x - c|^2 - W = |x - o|^2 - W_o. The weight is the least-squares solution over the outer
 * face centroids, each displacement g/(2 d) weighted with the face area:
 *     W = sum_f a_f (|x_f - c|^2 - pi_f) / sum_f a_f,   pi_f = |x_f - o|^2 - W_o,   a_f = A_f / (4 d_f^2).
 * out[0] = W, out[1] = rms displacement of the outer faces (area weighted). Diagnostic: the same fit with the
 * position free (three numbers, linear): out[2..3] = position, out[4] = weight, out[5] = rms displacement.
 * Wall and box faces (j < 0) do not depend on the weights and are left out. Returns the number of faces used. */
int gfs_var_merge_weight(const GfsVarPressureWorkspace*w,const GfsVarPressureState*s,int m,const int*cell,const double c[2],double out[6]){
 if(!w||!s||m<1)return 0;
 const int n=w->c.n;long double sa=0,sb=0,N[3][3]={{0}},R[3]={0};int used=0;
 for(int pass=0;pass<2;pass++){
  long double e1=0,e3=0,ar=0;double c3[2]={0,0},q3=0,W1=0;
  if(pass){
   if(!(sa>0))return 0;
   W1=(double)(sb/sa);out[0]=W1;
   long double M[3][4];for(int a=0;a<3;a++){for(int b=0;b<3;b++)M[a][b]=N[a][b];M[a][3]=R[a];}
   int okk=1;
   for(int a=0;a<3&&okk;a++){int pv=a;for(int b=a+1;b<3;b++)if(fabsl(M[b][a])>fabsl(M[pv][a]))pv=b;
    if(!(fabsl(M[pv][a])>1e-300L)){okk=0;break;}
    if(pv!=a)for(int b=0;b<4;b++){long double x=M[a][b];M[a][b]=M[pv][b];M[pv][b]=x;}
    for(int b=0;b<3;b++)if(b!=a){long double fct=M[b][a]/M[a][a];for(int d=a;d<4;d++)M[b][d]-=fct*M[a][d];}}
   if(okk){c3[0]=(double)(M[0][3]/M[0][0]);c3[1]=(double)(M[1][3]/M[1][1]);q3=(double)(M[2][3]/M[2][2]);}
   if(!okk||!isfinite(c3[0])||!isfinite(c3[1])||!isfinite(q3)){c3[0]=c3[1]=0;q3=-W1;}      /* no three-number solution: the weight alone */
   out[2]=c[0]+c3[0];out[3]=c[1]+c3[1];out[4]=c3[0]*c3[0]+c3[1]*c3[1]-q3;
  }
  for(int a=0;a<m;a++){
   const int i=cell[a];if(i<0||i>=n)return 0;
   const GfsFvGeometry*g=w->mesh.geometry+i;
   for(int k=0;k<g->faces;k++){
    const GfsFvNativeFace*f=g->face+k;const int j=f->j;if(j<0||!(f->area>0)||!(f->distance>0))continue;
    int in=0;for(int b=0;b<m;b++)if(cell[b]==j&&!f->mirror){in=1;break;}
    if(in)continue;
    const double x[2]={s[i].x[0]+f->centroid[0]-c[0],s[i].x[1]+f->centroid[1]-c[1]};      /* relative to c */
    const double pi=f->centroid[0]*f->centroid[0]+f->centroid[1]*f->centroid[1]-s[i].W,x2=x[0]*x[0]+x[1]*x[1];
    const double af=f->area/(4*f->distance*f->distance);
    if(!pass){
     sa+=af;sb+=af*(x2-pi);used++;
     /* g = x2 - 2 x.c' + q - pi, unknowns (c'_x, c'_y, q) */
     const double row[3]={-2*x[0],-2*x[1],1},rhs=pi-x2;
     for(int u=0;u<3;u++){for(int v=0;v<3;v++)N[u][v]+=af*row[u]*row[v];R[u]+=af*row[u]*rhs;}
    }else{
     const double g1=x2-W1-pi,g3=x2-2*(x[0]*c3[0]+x[1]*c3[1])+q3-pi;
     e1+=af*g1*g1;e3+=af*g3*g3;ar+=f->area;
    }
   }
  }
  if(pass){out[1]=ar>0?(double)sqrtl(e1/ar):0;out[5]=ar>0?(double)sqrtl(e3/ar):0;}
 }
 return used;
}
