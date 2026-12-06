/* For the oriented W_i-W_j constraint, l is the smaller adjacent site
   distance of i. For an open 1D mesh the two adjacent bonds suffice. */
typedef struct {
    int lo,hi,wall; /* A wall bond goes from the mirror to its real site (or reversed). */
    double length,speed;
} SupportBond;
static SupportBond support_bond(const GfsVarPressureConfig*c,const GfsVarPressureState *pos,
                                const GfsVarPressureState *vel,int left){
    if(left<0)return (SupportBond){0,0,-1,2*pos[0].x[0],2*vel[0].v[0]};
    if(left+1>=c->n){int i=c->n-1;return (SupportBond){i,i,1,2*(c->L[0]-pos[i].x[0]),-2*vel[i].v[0]};}
    return (SupportBond){left,left+1,0,pos[left+1].x[0]-pos[left].x[0],vel[left+1].v[0]-vel[left].v[0]};
}
static void support_force(GfsVarPressureRate*r,SupportBond b,double g){
    if(b.wall){r[b.lo].force[0]-=2*b.wall*g;return;}
    r[b.lo].force[0]-=g;r[b.hi].force[0]+=g;
}
#include "/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native/contact_crossing.h"

/* Atomic root, release, and support-switch intervals of a frozen force stage.
   The projected weight rate, its square and the conjugate impulse use the same time interval. */
static int support_interval(GfsVarPressureWorkspace*w,GfsVarPressureRate*r,
        int i,SupportBond bonds[3],double low,double high,double h,double q,double K,double tol,
        long double *drop,double *mean_rate,double *mean_square,double kinetic){
    double mid=.5*(low+high);
    int use[2]={1,1},tie[2]={0};
    for(int b=0;b<2;b++){
        int other=b==0?2:0; /* lower bound belongs to j, upper to i */
        if(!isfinite(bonds[other].length))continue;
        double dv=bonds[other].speed-bonds[1].speed;
        double diff=(bonds[other].length-bonds[1].length)+mid*dv;
        if(diff<0 || (diff==0 && dv<0))use[b]=other;
        if(diff==0 && dv==0)tie[b]=1;
    }
    double t=low;
    for(int count=0;count<12;count++){
        int selected=-1;double hit=HUGE_VAL;
        for(int b=0;b<2;b++){
            double sg=2*b-1;
            SupportBond z=bonds[use[b]];double l=z.length+t*z.speed;
            if(!(l>0))return 0;
            double edge=bonds[1].length+t*bonds[1].speed;
            double deriv=l*bonds[1].speed+edge*z.speed;
            double root=gfs_contact_crossing_time((double)((long double)l*edge-sg*(*drop)),deriv-sg*q,z.speed*bonds[1].speed,tol,
                                      64*DBL_EPSILON*(fabs(q)+fabs(deriv)));
            if(root<0)return 0;
            if(root<hit){selected=b;hit=root;}
        }
        if(hit>high-t || !isfinite(hit)){
            double span=high-t,frac=h?span/h:1;
            *mean_rate+=frac*q;*mean_square+=frac*(q-kinetic)*(q-kinetic);*drop+=(long double)span*q;
            return 1;
        }
        const int b=selected,sg=2*b-1;
        SupportBond z=bonds[use[b]];
        *mean_rate+=(h?hit/h:0)*q;*mean_square+=(h?hit/h:0)*(q-kinetic)*(q-kinetic);
        t+=hit;
        double l=z.length+t*z.speed;
        SupportBond edge=bonds[1];
        double edge_length=edge.length+t*edge.speed;
        double excess=sg*q-(l*edge.speed+edge_length*z.speed),curv=z.speed*edge.speed;
        double duration=curv>0?fmin(high-t,fmax(0.,excess/(2*curv))):high-t;
        double fraction=h?duration/h:1,tm=t+.5*duration;
        double lm=z.length+tm*z.speed,em=edge.length+tm*edge.speed;
        double cm=lm*edge.speed+em*z.speed,lambda=K*(sg*q-cm);
        double cov=-K*curv*duration*duration/6.;
        support_force(r,edge,fraction*(lambda*lm+cov*z.speed));
        double reaction=fraction*(lambda*em+cov*edge.speed);
        if(tie[b]){
            support_force(r,edge,.5*reaction);support_force(r,bonds[b==0?2:0],.5*reaction);
        }else support_force(r,z,reaction);
        *mean_rate+=fraction*sg*cm;
        *mean_square+=fraction*((sg*cm-kinetic)*(sg*cm-kinetic)+curv*curv*duration*duration/3);
        t+=duration;l=z.length+t*z.speed;
        *drop=sg*(long double)l*(edge.length+t*edge.speed);
        w->contact_events++;
        w->touched_cell[i]=w->touched_cell[i+1]=1;
        if(t>=high){
            if(high==h)w->end_side[i]=sg*(use[b]+1);
            return 1;
        }
        if(!(duration>0))return 0;
    }
    return 0;
}
static void store_line_endpoint(GfsVarPressureWorkspace*,int,int);
#include "cluster.inc"
#include "screen.inc"
/* GFS_VAR_BOUND_COUPLED=1 (same law as 2D fraction.inc / 3D native_graph.inc coupled_frequency): row bound
 * of the coupled operator with weight-absorbed levers; result per cell, used by face_response.inc. */
static int vp_bound_coupled(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_BOUND_COUPLED");v=e&&!strcmp(e,"1");}return v;}
static double *vp_coupled_om2=NULL;static int vp_coupled_n=0;
static int material_fraction_response(GfsVarPressureWorkspace*w,GfsVarPressureState*s,
                                      FaceShapeCell*c,GfsVarPressureRate*r,double*heat){
    const int n=w->c.n;
    w->line_end_count=0;memset(w->touched_cell,0,n);w->used_cells=0;
    const GfsVarPressureState *origin=w->contact_base?w->contact_base:s;
    /* Stage geometry: generators move from origin with the evaluated velocity for h. SSPRK2 (origin = half
     * state, trial evaluated) leaves dt/2; the midpoint (GFS_VAR_MIDPOINT=1, origin = base, half state
     * evaluated, as in 2D/3D) covers the full horizon dt. */
    static int midpoint=-1;if(midpoint<0){const char*e=getenv("GFS_VAR_MIDPOINT");midpoint=e&&!strcmp(e,"1");}
    const double h=w->contact_base&&!midpoint?.5*w->face_horizon:w->face_horizon;
    long double load=0,rate=0,sum=0,heating=0;
    double start=omp_get_wtime();r[0].Wdot=0;
    double kinetic[n],offset[n],distance[n],free_rate[n],inverse[n],left_z[n],right_z[n],factor[n],mean_z[n],mean_sq[n];
    /* GFS_VAR_METRIC_SPLIT=2 (same law as 2D shared_graph.inc / 3D, 2026-11-29; local closure): the fit metric K of
     * the kinematic weight rates carries the factor d/chord (chord = mean cell length in 1D), the slip matrix S
     * does not. invk = 1/K of the fit metric, inverse = 1/K of the slip matrix; slipk = drop of y_K = B_K l, which
     * gives the reaction on the generators. Without the switch invk = inverse. */
    static int msplit=-1;if(msplit<0){const char*e=getenv("GFS_VAR_METRIC_SPLIT");msplit=e&&atoi(e)==2;}
    double invk[n],slipk[n];memset(slipk,0,sizeof(slipk));
    /* GFS_VAR_FACE_VELOCITY_IMPEDANCE=1 (same law as 2D shared_graph.inc): the fluid velocity at the face is the
     * impedance-weighted mean (z_i u_i + z_j u_j)/(z_i + z_j) of the two reconstructions instead of their arithmetic
     * mean; with the pressure-jump slip J/(z_i+z_j) the face target is the acoustic Riemann contact speed.
     * wl[i] = weight of the left cell of edge i (1/2 without the switch); the reaction uses the same weights. */
    static int fvi=-1;if(fvi<0){const char*e=getenv("GFS_VAR_FACE_VELOCITY_IMPEDANCE");fvi=e&&!strcmp(e,"1");}
    double wl[n],tgL[n],tgR[n];
    unsigned char keep[w->cut_count+1];screen_line_cuts(w,origin,s,h,keep);
    int reach[n];memset(reach,0,sizeof(reach));memset(mean_z,0,sizeof(mean_z));memset(mean_sq,0,sizeof(mean_sq));
    for(int k=0;k<w->cut_count;k++){if(!keep[k])continue;int a=w->line_cuts[k][0],b=w->line_cuts[k][1];int l=a<b?a:b,u=a<b?b:a;if(u>reach[l])reach[l]=u;}
    for(int i=0;i<n-1;i++){
        const int j=i+1;load+=c[i].drive;
        const GfsFvGeometry *g=w->mesh.geometry+i;const GfsFvNativeFace *f=NULL;
        for(int k=0;k<g->faces;k++)if(g->face[k].j==j && !g->face[k].mirror)f=g->face+k;
        if(!f)return 0;
        double zi=sqrt(w->c.gamma*s[i].P*s[i].m/s[i].V),zj=sqrt(w->c.gamma*s[j].P*s[j].m/s[j].V);
        if(vp_weight_pair_impedance()){
            const double rhoi=s[i].m/s[i].V,rhoj=s[j].m/s[j].V;
            vp_pair_Z(vp_edgedelta?vp_edgedelta[i]:0,w->c.gamma,rhoi,rhoj,sqrt(w->c.gamma*s[i].P/rhoi),sqrt(w->c.gamma*s[j].P/rhoj),&zi,&zj);
        }
        /* GFS_VAR_VOLUME_MATCH=1 (same law as 2D/3D, h=V in 1D): face impedance * d/h_pair. The 1D chain
         * solves each edge here, not through shared_graph.inc. */
        {static int volume_match=-1;if(volume_match<0){const char*e=getenv("GFS_VAR_VOLUME_MATCH");volume_match=e&&!strcmp(e,"1");}
         if(volume_match){const double vm=f->distance/(.5*(s[i].V+s[j].V));zi*=vm;zj*=vm;}}
        /* GFS_VAR_WEIGHT_IMPEDANCE_FACTOR (default 1): DIAGNOSTIC, uniform factor on the weight-equation
         * impedance (same switch as 2D). */
        {static double wif=-1;if(wif<0){const char*e=getenv("GFS_VAR_WEIGHT_IMPEDANCE_FACTOR");wif=e?atof(e):1;if(!(wif>0))wif=1;}
         zi*=wif;zj*=wif;}
        /* GFS_VAR_WEIGHT_SHOCK_IMPEDANCE (same law as 2D/3D): wave mass flux of the total face pressure
         * p* = pbar + q into each cell, in units of rho*c; =2 without q. */
        if(vp_shock_impedance()){
            double pi=s[i].P+face_dp(g,f,c+i),pj=s[j].P;
            for(int t=0;t<2;t++)pj+=c[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
            const double ps=.5*(pi+pj)+(vp_shock_impedance()==1&&vp_edgeq?vp_edgeq[i]:0);
            zi*=vp_wave_impedance(w->c.gamma,ps,pi);zj*=vp_wave_impedance(w->c.gamma,ps,pj);
        }
        /* GFS_VAR_OWNERSHIP_BARRIER=1 (same law as 2D/3D, experiment 2026-11-27): the face cannot be displaced
         * beyond either generator, s = (W_i - W_j)/d^2 in (-1,1); its impedance is divided by 1 - s^2. */
        {static int barrier=-1;if(barrier<0){const char*e=getenv("GFS_VAR_OWNERSHIP_BARRIER");barrier=e&&!strcmp(e,"1");}
         /* one-sided: only a load that pushes the face further towards the generator it is approaching is
          * resisted; a load of the opposite sign moves it back freely */
         if(barrier){const double sr=(s[i].W-s[j].W)/(f->distance*f->distance);
          if(sr*(double)load>0){const double room=fmax(1-sr*sr,1e-6);zi/=room;zj/=room;}}}
        double coeff=f->area/(4*f->distance*f->distance),K=coeff*(zi+zj),q=(double)(load/K);
        distance[i]=f->distance;offset[i]=f->centroid[0];
        double d=distance[i],x=offset[i];
        /* Each edge of an open chain admits its own potential drop.
           The kinetic projection therefore reduces to this local expression. */
        wl[i]=fvi?zi/(zi+zj):.5;
        /* GFS_VAR_TRACE_SPLIT (same law as 2D shared_graph.inc vp_split_coef): =1 linear axial target (no gradient),
         * =2 cubic Hermite axial target; gL / gR = offsets on which the gradients of i / j act */
        static int tsplit=-1;if(tsplit<0){const char*e=getenv("GFS_VAR_TRACE_SPLIT");tsplit=e?atoi(e):0;}
        double gL=wl[i]*x,gR=(1-wl[i])*(x-d);
        if(tsplit){const double sa=x/d;
         if(tsplit==2&&sa<0){wl[i]=1;gL=x;gR=0;}
         else if(tsplit==2&&sa>1){wl[i]=0;gL=0;gR=x-d;}
         else if(tsplit==2){const double h00=2*sa*sa*sa-3*sa*sa+1;wl[i]=h00;gL=d*(sa*sa*sa-2*sa*sa+sa);gR=d*(sa*sa*sa-sa*sa);}
         else{wl[i]=1-sa;gL=gR=0;}}
        tgL[i]=gL;tgR[i]=gR;
        double correction=(x/d-wl[i])*(s[j].v[0]-s[i].v[0])+gL*c[i].gradv[0][0]+gR*c[j].gradv[0][0];
        kinetic[i]=2*d*correction;
        /* GFS_VAR_FIXED_WEIGHT=1 (1D form of the 2D shared_graph switch): the pressure load q
         * and the kinetic trace are both removed, so W rate, traction and dissipation are zero. */
        {static int fixed_weight=-1;
         if(fixed_weight<0){const char*e=getenv("GFS_VAR_FIXED_WEIGHT");fixed_weight=e&&!strcmp(e,"1");
          if(fixed_weight)fprintf(stderr,"[var1d] GFS_VAR_FIXED_WEIGHT=1: weight loads removed\n");}
         if(fixed_weight){q=0;kinetic[i]=0;}}
        free_rate[i]=q+kinetic[i];inverse[i]=1/K;factor[i]=coeff;left_z[i]=zi;right_z[i]=zj;
        /* GFS_VAR_KIN_GEOM=1 (same law as 2D shared_graph.inc / 3D native_graph.inc; compiled default since 2026-12-01):
         * the metric of the kinematic fit is geometric, A d/lbar without the impedances; the slip keeps them */
        {static int kg=-1;if(kg<0){const char*e=getenv("GFS_VAR_KIN_GEOM");kg=e?atoi(e):0;}
         invk[i]=msplit?1/((kg==1?coeff:K)*(f->distance/(.5*(s[i].V+s[j].V)))):inverse[i];}
    }
    if(vp_bound_coupled()){
        if(vp_coupled_n<n){free(vp_coupled_om2);vp_coupled_om2=malloc((size_t)n*sizeof(double));vp_coupled_n=vp_coupled_om2?n:0;if(!vp_coupled_om2)return 0;}
        double A[n],Kd[n],lam[n],dg[n],R[n];int cl[n][8];double cc[n][8];int cn[n];
        for(int e=0;e<n-1;e++){A[e]=4*distance[e]*distance[e]*factor[e];Kd[e]=distance[e]/invk[e];lam[e]=wl[e]-offset[e]/distance[e];}
        for(int k=0;k<n;k++){dg[k]=(k<n-1?1/invk[k]:0)+(k>0?1/invk[k-1]:0);vp_coupled_om2[k]=0;}
        for(int k=0;k<n;k++){
            double hk=0,self=0;cn[k]=0;R[k]=0;
            #define C1_EMIT(l,cv) do{cl[k][cn[k]]=(l);cc[k][cn[k]]=(cv);R[k]+=(cv)/sqrt(s[l].m);cn[k]++;}while(0)
            for(int side=0;side<2;side++){const int e=side?k:k-1;if(e>=0&&e<n-1)hk+=A[e]/(2*distance[e]);}
            for(int side=0;side<2;side++){
                const int e=side?k:k-1;if(e<0||e>=n-1)continue;
                const int o=side?k+1:k-1;const double nout=side?1.:-1.;
                const double coef=-A[e]+hk*Kd[e]/dg[k]+.5*A[e]/(invk[e]*dg[o]);
                self+=.5*A[e]*nout+coef*lam[e];double nb=.5*A[e]*nout-coef*lam[e];
                const int ge=side?e+1:e-1,q=side?k+2:k-2;
                if(ge>=0&&ge<n-1){
                    const double c2=-A[e]/(2*distance[e])*Kd[ge]/dg[o];
                    nb+=c2*lam[ge];C1_EMIT(q,fabs(c2*lam[ge]));
                }
                C1_EMIT(o,fabs(nb));
            }
            /* faces outside the chain keep their fixed-weight entries: an open face b = 1.5 x_k - 0.5 x_inner */
            const GfsFvGeometry*gk=w->mesh.geometry+k;
            for(int q=0;q<gk->faces;q++){
                const GfsFvNativeFace*f=gk->face+q;
                if(interval_open(w,f)){const int inner=k+(f->normal[0]>0?-1:1);self+=1.5*f->area*f->normal[0];if(inner>=0&&inner<n)C1_EMIT(inner,.5*f->area);}
            }
            C1_EMIT(k,fabs(self));
            #undef C1_EMIT
        }
        for(int k=0;k<n;k++){const double Gk=w->c.gamma*s[k].P/s[k].V;for(int q=0;q<cn[k];q++){const int l=cl[k][q];vp_coupled_om2[l]+=Gk*cc[k][q]*R[k]/sqrt(s[l].m);}}
    }
    /* GFS_VAR_WEIGHT_LOCAL=m (same law as 2D shared_graph.inc / 3D native_graph.inc): the edge-exact chain
     * solution is replaced by m damped-Jacobi sweeps of the cell weight rates, B_m = (1/2) sum_{k<m} T^k diag^-1,
     * T = I - diag^-1 L/2, diag_i = K_i + K_{i-1}; w_kin = B D^T M t, y = B l. Heat l^T y split into
     * non-negative cell terms diag_i x_j,i^2/2 and edge terms K_e (x_j,i + x_j,i+1)^2/4. */
    static int wlocal=-1;if(wlocal<0){const char*e=getenv("GFS_VAR_WEIGHT_LOCAL");wlocal=e?atoi(e):0;if(wlocal<0)wlocal=0;}
    /* An edge next to a reflecting wall keeps its exact edge solution and its support bound
     * (GFS_VAR_OWNERSHIP_WALL=1): the wall cell's load is carried by that edge alone (delta = l_0/K_0), so
     * eliminating the wall cell leaves the same chain without that edge and with l_0 added to its
     * neighbour. The composite operator E B E^T + e_0 e_0^T/K_0 is still symmetric and positive. */
    double local_heat[n];memset(local_heat,0,sizeof(local_heat));
    unsigned char exact_edge[n];memset(exact_edge,0,sizeof(exact_edge));
    if(wlocal){
        static int wallx=-1;if(wallx<0){const char*e=getenv("GFS_VAR_OWNERSHIP_WALL");wallx=e&&!strcmp(e,"1");}
        int a0=0,b0=n-1;
        if(wallx&&n>3&&gfs_fv_boundary_type(w->c.bc[0],0)==GFS_FV_REFLECT){exact_edge[0]=1;a0=1;}
        if(wallx&&n>3&&gfs_fv_boundary_type(w->c.bc[0],1)==GFS_FV_REFLECT){exact_edge[n-2]=1;b0=n-2;}
        double dg[n],dgk[n],tr[n],ld[n],kk[n],yy[n],yk[n],xx[n],rs[n];
        for(int i=a0;i<=b0;i++){
            const double Kr=i<b0?1/inverse[i]:0,Kl=i>a0?1/inverse[i-1]:0;
            const double Krk=i<b0?1/invk[i]:0,Klk=i>a0?1/invk[i-1]:0;
            dg[i]=Kr+Kl;dgk[i]=Krk+Klk;tr[i]=(i<b0?Krk*kinetic[i]:0)-(i>a0?Klk*kinetic[i-1]:0);kk[i]=yy[i]=yk[i]=xx[i]=0;
            ld[i]=(double)c[i].drive;
        }
        if(a0==1)ld[1]+=(double)c[0].drive;
        if(b0==n-2)ld[n-2]+=(double)c[n-1].drive;
        /* GFS_VAR_PAIR_BLOCK=1 (2026-11-27, same law as 2D shared_graph.inc / 3D native_graph.inc): an edge whose
         * conductance is more than half of the diagonal of both its cells (a close pair) is relaxed as a 2x2 block,
         * D_b = block diagonal; heat h_2j = x^T D_b x, h_2j+1 = (1/2)[sum_other K (x_i+x_j)^2 + sum_block K (x_i-x_j)^2]. */
        static int pblock=-1;if(pblock<0){const char*e=getenv("GFS_VAR_PAIR_BLOCK");pblock=e&&!strcmp(e,"1");}
        unsigned char pe[n];memset(pe,0,sizeof(pe));   /* pe[i]: edge (i,i+1) is a block */
        if(pblock)for(int i=a0;i<b0;i++){const double K=1/inverse[i];if(K>.5*fmax(dg[i],dg[i+1])&&!(i>a0&&pe[i-1]))pe[i]=1;}
        unsigned char pek[n];memset(pek,0,sizeof(pek));   /* the same blocks on the fit metric */
        if(pblock)for(int i=a0;i<b0;i++){const double K=1/invk[i];if(K>.5*fmax(dgk[i],dgk[i+1])&&!(i>a0&&pek[i-1]))pek[i]=1;}
        for(int it=0;it<wlocal;it++){
            /* column 0: kinematic rates on the fit metric; 1: slip on the slip matrix; 2 (metric split): y_K */
            for(int col=0;col<(msplit?3:2);col++){
                double *u=col==0?kk:col==1?yy:yk;
                const double *iv=col==1?inverse:invk,*dd=col==1?dg:dgk;const unsigned char *pb=col==1?pe:pek;
                for(int i=a0;i<=b0;i++){
                    double b=col?ld[i]:tr[i],Lu=0;
                    if(i<b0)Lu+=(u[i]-u[i+1])/iv[i];
                    if(i>a0)Lu+=(u[i]-u[i-1])/iv[i-1];
                    rs[i]=b-Lu;
                }
                for(int i=a0;i<=b0;i++){
                    if(i<b0&&pb[i]){
                        const double K=1/iv[i],det=dd[i]*dd[i+1]-K*K,ri=rs[i],rj=rs[i+1];
                        rs[i]=(dd[i+1]*ri+K*rj)/det;rs[i+1]=(K*ri+dd[i]*rj)/det;i++;
                    }else rs[i]=dd[i]>0?rs[i]/dd[i]:0;
                }
                for(int i=a0;i<=b0;i++){u[i]+=.5*rs[i];if(col==1)xx[i]=rs[i];}
            }
            if(2*it<wlocal)for(int i=a0;i<=b0;i++){
                const double K=(i<b0&&pe[i])?1/inverse[i]:((i>a0&&pe[i-1])?1/inverse[i-1]:0);
                local_heat[i]+=.5*(dg[i]-K)*xx[i]*xx[i];
                if(i<b0&&pe[i]){const double q=xx[i]-xx[i+1],hp=.5*K*q*q,Z=left_z[i]+right_z[i];local_heat[i]+=hp*left_z[i]/Z;local_heat[i+1]+=hp*right_z[i]/Z;}
            }
            if(2*it+1<wlocal)for(int i=a0;i<b0;i++){
                const double q=pe[i]?xx[i]-xx[i+1]:xx[i]+xx[i+1],hf=.25/inverse[i]*q*q,Z=left_z[i]+right_z[i];
                local_heat[i]+=hf*left_z[i]/Z;local_heat[i+1]+=hf*right_z[i]/Z;
            }
        }
        /* GFS_VAR_OWNERSHIP_LOCAL=1 (same law as 2D shared_graph.inc, 2026-11-27): the face between two
         * generators lies between them, sigma (W_i - W_j) <= d^2. Edges at the limit whose free rates would carry
         * the face further get a multiplier (Uzawa passes with the edge conductance as step, the slip being
         * recomputed with the same sweeps for the load l - A^T lambda); the two generators are pushed apart with
         * 2 lambda d; the part of the violation that is left is heat (kept non-negative). */
        {static int ownl=-1;if(ownl<0){const char*e=getenv("GFS_VAR_OWNERSHIP_LOCAL");ownl=e&&!strcmp(e,"1");}
         if(ownl){
          double nu[n],lam[n],gd[n],lm[n];int na[n],any=0;
          for(int i=0;i<n;i++){nu[i]=lam[i]=gd[i]=0;na[i]=0;}
          for(int i=a0;i<b0;i++){
           const double d=distance[i],sr=(double)(origin[i].W-origin[i+1].W)/(d*d);
           if(!(fabs(sr)>=1))continue;
           const double sg=sr>0?1:-1;gd[i]=2*d*(s[i+1].v[0]-s[i].v[0]);
           const double v=sg*((kk[i]+yy[i])-(kk[i+1]+yy[i+1]))-gd[i];
           if(v>0){nu[i]=sg*v;na[i]++;na[i+1]++;any++;}
          }
          if(any){
           #define OWN1_RES(i,sg) ((sg)*((kk[i]+yy[i])-(kk[(i)+1]+yy[(i)+1]))-gd[i])
           #define OWN1_APPLY() do{\
             for(int i=a0;i<=b0;i++){lm[i]=ld[i];yy[i]=0;local_heat[i]=0;}\
             for(int i=a0;i<b0;i++)if(lam[i]!=0){lm[i]-=lam[i];lm[i+1]+=lam[i];}\
             for(int it=0;it<wlocal;it++){\
              for(int i=a0;i<=b0;i++){double Lu=0;\
               if(i<b0)Lu+=(yy[i]-yy[i+1])/inverse[i];\
               if(i>a0)Lu+=(yy[i]-yy[i-1])/inverse[i-1];\
               rs[i]=dg[i]>0?(lm[i]-Lu)/dg[i]:0;}\
              for(int i=a0;i<=b0;i++){yy[i]+=.5*rs[i];xx[i]=rs[i];}\
              if(2*it<wlocal)for(int i=a0;i<=b0;i++)local_heat[i]+=.5*dg[i]*xx[i]*xx[i];\
              if(2*it+1<wlocal)for(int i=a0;i<b0;i++){\
               const double q=xx[i]+xx[i+1],hf=.25/inverse[i]*q*q,Z=left_z[i]+right_z[i];\
               local_heat[i]+=hf*left_z[i]/Z;local_heat[i+1]+=hf*right_z[i]/Z;}\
             }}while(0)
           for(int pass=0;pass<3;pass++){
            for(int i=a0;i<b0;i++){
             if(nu[i]==0)continue;
             const double sg=nu[i]>0?1:-1;
             double l=fabs(lam[i])+OWN1_RES(i,sg)/inverse[i]/(na[i]>na[i+1]?na[i]:na[i+1]);
             lam[i]=l>0?sg*l:0;
            }
            OWN1_APPLY();
           }
           for(int fix=0;fix<4;fix++){
            int bad=0;
            for(int i=a0;i<b0;i++){
             if(lam[i]==0)continue;
             if(OWN1_RES(i,lam[i]>0?1:-1)<0){lam[i]=fix<2?.5*lam[i]:0;bad++;}
            }
            if(!bad)break;
            if(fix==3)for(int i=0;i<n;i++)lam[i]=0;
            OWN1_APPLY();
           }
           for(int i=a0;i<b0;i++){
            if(lam[i]==0)continue;
            const double sg=lam[i]>0?1:-1,Z=left_z[i]+right_z[i],left=OWN1_RES(i,sg),hc=fabs(lam[i])*left;
            if(left<0)return 0;
            local_heat[i]+=hc*left_z[i]/Z;local_heat[i+1]+=hc*right_z[i]/Z;
            r[i].force[0]-=2*fabs(lam[i])*distance[i];r[i+1].force[0]+=2*fabs(lam[i])*distance[i];
           }
           #undef OWN1_RES
           #undef OWN1_APPLY
          }
         }}
        /* GFS_VAR_OWNERSHIP_BOUND=k (p39, 2026-12-07; default 0 = off; same law as 2D shared_graph.inc v233,
         * Docs/OWNERSHIP_METRIC_SPLIT_2026-12-06.md): |W_i - W_j| <= k d^2 for neighbours. An edge at the bound whose
         * final rates (kinematic + slip on the slip matrix) would carry it further gets a multiplier lambda >= 0 in the
         * load, l' = l - A^T lambda; the two generators receive -/+ 2 k lambda d; the slip is recomputed with the same
         * sweeps (pair blocks included), y_K of the fit metric too (its drop gives the reaction on the generators), and
         * lambda times the violation that is left is heat. Over-corrected edges are halved, then dropped, one by one.
         * GFS_VAR_OWNERSHIP_LOCAL=1 (the form of 2026-11-27) excludes this switch. */
        {static double kb=-1;if(kb<0){const char*e=getenv("GFS_VAR_OWNERSHIP_BOUND"),*o=getenv("GFS_VAR_OWNERSHIP_LOCAL");kb=e?atof(e):0;if(!(kb>0)||(o&&!strcmp(o,"1")))kb=0;}
         if(kb>0){
          double lam[n],gd[n],lm[n];int na[n],act[n],any=0;
          for(int i=0;i<n;i++){lam[i]=gd[i]=0;na[i]=act[i]=0;lm[i]=ld[i];}
          #define OB1_RES(i,sg) ((sg)*((kk[i]+yy[i])-(kk[(i)+1]+yy[(i)+1]))-gd[i])
          for(int i=a0;i<b0;i++){
           const double d=distance[i],sr=(double)(origin[i].W-origin[i+1].W)/(d*d);
           if(!(fabs(sr)>=kb))continue;
           const double sg=sr>0?1:-1;gd[i]=kb*2*d*(s[i+1].v[0]-s[i].v[0]);
           if(OB1_RES(i,sg)>0){act[i]=sg>0?1:-1;na[i]++;na[i+1]++;any++;}
          }
          if(any){
           /* the slip sweeps of the loop above (column 1) for the load lm, with their heat */
           #define OB1_APPLY() do{\
             for(int i=a0;i<=b0;i++){lm[i]=ld[i];yy[i]=0;local_heat[i]=0;}\
             for(int i=a0;i<b0;i++)if(lam[i]!=0){lm[i]-=lam[i];lm[i+1]+=lam[i];}\
             for(int it=0;it<wlocal;it++){\
              for(int i=a0;i<=b0;i++){double Lu=0;\
               if(i<b0)Lu+=(yy[i]-yy[i+1])/inverse[i];\
               if(i>a0)Lu+=(yy[i]-yy[i-1])/inverse[i-1];\
               rs[i]=lm[i]-Lu;}\
              for(int i=a0;i<=b0;i++){\
               if(i<b0&&pe[i]){const double K=1/inverse[i],det=dg[i]*dg[i+1]-K*K,ri=rs[i],rj=rs[i+1];\
                rs[i]=(dg[i+1]*ri+K*rj)/det;rs[i+1]=(K*ri+dg[i]*rj)/det;i++;}\
               else rs[i]=dg[i]>0?rs[i]/dg[i]:0;}\
              for(int i=a0;i<=b0;i++){yy[i]+=.5*rs[i];xx[i]=rs[i];}\
              if(2*it<wlocal)for(int i=a0;i<=b0;i++){\
               const double K=(i<b0&&pe[i])?1/inverse[i]:((i>a0&&pe[i-1])?1/inverse[i-1]:0);\
               local_heat[i]+=.5*(dg[i]-K)*xx[i]*xx[i];\
               if(i<b0&&pe[i]){const double q=xx[i]-xx[i+1],hp=.5*K*q*q,Z=left_z[i]+right_z[i];local_heat[i]+=hp*left_z[i]/Z;local_heat[i+1]+=hp*right_z[i]/Z;}}\
              if(2*it+1<wlocal)for(int i=a0;i<b0;i++){\
               const double q=pe[i]?xx[i]-xx[i+1]:xx[i]+xx[i+1],hf=.25/inverse[i]*q*q,Z=left_z[i]+right_z[i];\
               local_heat[i]+=hf*left_z[i]/Z;local_heat[i+1]+=hf*right_z[i]/Z;}\
             }}while(0)
           for(int pass=0;pass<3;pass++){
            for(int i=a0;i<b0;i++){
             if(!act[i])continue;
             const double sg=act[i];
             const double l=fabs(lam[i])+OB1_RES(i,sg)/inverse[i]/(na[i]>na[i+1]?na[i]:na[i+1]);
             lam[i]=l>0?sg*l:0;
            }
            OB1_APPLY();
           }
           for(int round=0;round<8;round++){
            int bad=0;
            for(int i=a0;i<b0;i++){
             if(lam[i]==0)continue;
             if(OB1_RES(i,lam[i]>0?1.:-1.)<0){lam[i]=round<2?.5*lam[i]:0;bad++;}
            }
            if(!bad)break;
            if(round==7)for(int i=0;i<n;i++)lam[i]=0;
            OB1_APPLY();
           }
           for(int i=a0;i<b0;i++){
            if(lam[i]==0)continue;
            const double sg=lam[i]>0?1:-1,Z=left_z[i]+right_z[i],left=OB1_RES(i,sg),hc=fabs(lam[i])*left;
            if(left<0)return 0;
            local_heat[i]+=hc*left_z[i]/Z;local_heat[i+1]+=hc*right_z[i]/Z;
            r[i].force[0]-=2*kb*fabs(lam[i])*distance[i];r[i+1].force[0]+=2*kb*fabs(lam[i])*distance[i];
           }
           if(msplit){      /* y_K = B_K l' for the final load: the sweeps of column 2 */
            for(int i=a0;i<=b0;i++)yk[i]=0;
            for(int it=0;it<wlocal;it++){
             for(int i=a0;i<=b0;i++){double Lu=0;
              if(i<b0)Lu+=(yk[i]-yk[i+1])/invk[i];
              if(i>a0)Lu+=(yk[i]-yk[i-1])/invk[i-1];
              rs[i]=lm[i]-Lu;}
             for(int i=a0;i<=b0;i++){
              if(i<b0&&pek[i]){const double K=1/invk[i],det=dgk[i]*dgk[i+1]-K*K,ri=rs[i],rj=rs[i+1];
               rs[i]=(dgk[i+1]*ri+K*rj)/det;rs[i+1]=(K*ri+dgk[i]*rj)/det;i++;}
              else rs[i]=dgk[i]>0?rs[i]/dgk[i]:0;}
             for(int i=a0;i<=b0;i++)yk[i]+=.5*rs[i];
            }
           }
           #undef OB1_APPLY
          }
          #undef OB1_RES
         }}
        for(int i=a0;i<b0;i++){kinetic[i]=kk[i]-kk[i+1];free_rate[i]=kinetic[i]+yy[i]-yy[i+1];slipk[i]=yk[i]-yk[i+1];}
    }
    /* GFS_VAR_OWNERSHIP_SCALE >= 1e6 (same meaning as 2D/3D "no bound"): no ownership / support
     * constraint; every edge keeps its free rate over the whole stage. */
    static int nobound=-1;if(nobound<0){const char*e=getenv("GFS_VAR_OWNERSHIP_SCALE");nobound=e&&atof(e)>=1e6;}
    for(int i=0;i<n-1;){
        /* GFS_VAR_OWNERSHIP_WALL=1: with no bound, the edge next to a reflecting wall keeps the support
         * bound (its third site is the mirror image: the cell of a generator approaching the wall must
         * shrink with the distance to its image, which is what stops the generator at the wall). */
        static int wallb=-1;if(wallb<0){const char*e=getenv("GFS_VAR_OWNERSHIP_WALL");wallb=e&&!strcmp(e,"1");}
        const int at_wall=wallb&&((i==0&&gfs_fv_boundary_type(w->c.bc[0],0)==GFS_FV_REFLECT)||
                                  (i+1==n-1&&gfs_fv_boundary_type(w->c.bc[0],1)==GFS_FV_REFLECT));
        if(nobound&&!at_wall){
            mean_z[i]=free_rate[i];mean_sq[i]=(free_rate[i]-kinetic[i])*(free_rate[i]-kinetic[i]);
            w->end_drop[i]=(long double)origin[i].W-origin[i+1].W+(long double)h*free_rate[i];w->end_side[i]=0;i++;continue;
        }
        if(reach[i]>i+1){
            int end=reach[i];
            for(int j=i+1;j<end;j++)if(reach[j]>end)end=reach[j];
            if(!line_cluster(w,origin,s,r,i,end,h,free_rate,inverse,mean_z,mean_sq,keep,kinetic))return 0;
            i=end;continue;
        }
        int j=i+1;double q=free_rate[i],K=1/inverse[i];
        SupportBond bonds[3];
        for(int k=0;k<3;k++){
            bonds[k]=support_bond(&w->c,origin,s,i+k-1);
            if(bonds[k].wall && gfs_fv_boundary_type(w->c.bc[0],bonds[k].wall>0)!=GFS_FV_REFLECT)
                bonds[k].length=HUGE_VAL;
        }
        double cuts[4]={0},end=h;int nc=1;
        for(int k=0;k<3;k+=2){
            double diff=bonds[k].length-bonds[1].length,dv=bonds[k].speed-bonds[1].speed;
            if(isfinite(diff)&&dv!=0){
                double event=-diff/dv;
                if(event>0 && event<end)cuts[nc++]=event;
            }
        }
        if(nc==3 && cuts[1]>cuts[2]){double swap=cuts[1];cuts[1]=cuts[2];cuts[2]=swap;}
        cuts[nc++]=end;
        long double drop=(long double)origin[i].W-origin[j].W;
        double tol=128*DBL_EPSILON*(bonds[1].length*bonds[1].length+fabs(origin[i].W)+fabs(origin[j].W));
        double dz=0,square=0;w->end_side[i]=0;
        for(int k=0;k<nc-1;k++){
            if(cuts[k]==cuts[k+1] && h>0)continue;
            if(!support_interval(w,r,i,bonds,cuts[k],cuts[k+1],h,q,K,tol,&drop,&dz,&square,kinetic[i]))return 0;
        }
        w->end_drop[i]=drop;
        mean_z[i]=dz;mean_sq[i]=square;i++;
    }
    for(int i=0;i<n-1;i++){
        double dissip=wlocal&&!exact_edge[i]?0:factor[i]*mean_sq[i];
        double d=distance[i],x=offset[i];
        double traction=wlocal&&msplit&&!exact_edge[i]?2*d*slipk[i]/invk[i]:2*d*(mean_z[i]-kinetic[i])/inverse[i];
        double impulse=traction*(wl[i]-x/d);
        r[i].force[0]+=impulse;r[i+1].force[0]-=impulse;
        c[i].motion_dual[0][0]+=traction*tgL[i];
        c[i+1].motion_dual[0][0]+=traction*tgR[i];
        r[i].heat+=left_z[i]*dissip;r[i+1].heat+=right_z[i]*dissip;heating+=(left_z[i]+right_z[i])*dissip;
        rate-=mean_z[i];r[i+1].Wdot=(double)rate;sum+=rate;
    }
    if(wlocal)for(int i=0;i<n;i++){r[i].heat+=local_heat[i];heating+=local_heat[i];}
    for(int i=0;i<n;i++){
        const GfsFvGeometry *geometry=w->mesh.geometry+i;
        for(int k=0;k<geometry->faces;k++){
            const GfsFvNativeFace *face=geometry->face+k;
            int j=face->j;
            if(j<0 || j>=n || interval_open(w,face))continue;
            double coeff=vp_kin_fit_weight(face->area,face->distance)*face->r[0];
            double impulse=c[i].motion_dual[0][0]*c[i].inv[0]*coeff;
            r[i].force[0]-=impulse;r[j].force[0]+=vp_sign(face->mirror,0)*impulse;
        }
    }
    double mean=(double)(sum/n);
    for(int i=0;i<n;i++){r[i].Wdot-=mean;r[i].fraction_rate=w->kd[i]=r[i].Wdot;}
    for(int i=0;i<n;i++)w->used_cells+=w->touched_cell[i];
    *heat=(double)heating;w->performance.linear_seconds+=omp_get_wtime()-start;
    return 1;
}
