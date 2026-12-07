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
    if(!vp_no_kinematic())kinetic_trace_transpose(w,c,r,&graph);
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
