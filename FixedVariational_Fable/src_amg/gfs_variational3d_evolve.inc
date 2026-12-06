static double v3_omega_max=0;
static int v3_block_levels(void);
static double *v3_jump_om2=NULL;static int v3_jump_n=0;   /* pressure-jump term of the row bound, per cell (GFS_VAR_BOUND_COUPLED=1) */
/* Pressure force is the transpose of the same velocity/weight map used for
 * pressure work. Apply the LSQ transpose after the face integrals. */
/* LAG3D_VAR_VISCOSITY_NU=nu (kinematic viscosity; 3D form of the 2D law operator.c vp_physical_viscosity, 2026-11-29).
 * Newtonian stress with zero bulk viscosity, tau = rho nu [G + G^T - (2/3)(div v) I]. G_i is the least-squares
 * velocity gradient of cell i over its faces with the weight A/d (exact for an affine field):
 *   G_i = sum_k (v_k - v_i) (x) a_ik,   a_ik = (A/d) M_i^-1 r_ik,   M_i = sum_k (A/d) r_ik (x) r_ik.
 * Heat Q_i = V_i tau_i : G_i = 2 m_i nu |dev sym G_i|^2 >= 0 (a sum of squares, no clipping); force = exact
 * transpose, F_i += (V tau)_i a_ik, F_k -= (V tau)_i a_ik, so that sum v.F + sum Q = 0 to rounding.
 * Explicit step limit 1/max_k row_k from the mass-normalised bound of the quadratic form (as in 2D):
 * |G_i v|^2 <= S_i sum_k |a_ik| sqrt(m_k) |v_k|^2. Mirror faces are refused (periodic / open interior only).
 * This is physical viscosity, independent of the pair viscosity. */
static double v3_viscosity_nu(void){static double v=-2;if(v<-1){const char*e=getenv("LAG3D_VAR_VISCOSITY_NU");v=e?atof(e):0;if(!(v>0)||!isfinite(v))v=0;
    if(v>0)fprintf(stderr,"[var3d] physical viscosity nu=%.17g\n",v);}return v;}
static int v3_physical_viscosity(Var3*b,const GfsVarPressureState*u,Var3Rate*r,double *bound){
    const double nu=v3_viscosity_nu();if(!(nu>0))return 1;
    const GfsVarPressureWorkspace*w=&b->w;const int n=w->c.n;int bad=0;
    static double (*st)[15]=NULL,*row=NULL;static int cap=0;
    if(cap<n){free(st);free(row);st=malloc((size_t)n*sizeof(*st));row=malloc((size_t)n*sizeof(double));cap=st&&row?n:0;if(!cap)return 0;}
    long double heat_sum=0;
    #pragma omp parallel for schedule(static) reduction(|:bad) reduction(+:heat_sum)
    for(int i=0;i<n;i++){
        const GfsFvGeometry*g=w->mesh.geometry+i;double M[3][3]={{0}},T[3][3]={{0}};row[i]=0;
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;const int j=f->j;
            if(f->mirror||j<0||j>=n){bad=1;continue;}
            const double z=f->area/f->distance;
            for(int a=0;a<3;a++)for(int c=0;c<3;c++){M[a][c]+=z*f->r[a]*f->r[c];T[a][c]+=z*(u[j].v[a]-u[i].v[a])*f->r[c];}
        }
        double I[3][3];
        I[0][0]=M[1][1]*M[2][2]-M[1][2]*M[2][1];I[0][1]=M[0][2]*M[2][1]-M[0][1]*M[2][2];I[0][2]=M[0][1]*M[1][2]-M[0][2]*M[1][1];
        I[1][1]=M[0][0]*M[2][2]-M[0][2]*M[2][0];I[1][2]=M[0][2]*M[1][0]-M[0][0]*M[1][2];I[2][2]=M[0][0]*M[1][1]-M[0][1]*M[1][0];
        const double det=M[0][0]*I[0][0]+M[0][1]*(M[1][2]*M[2][0]-M[1][0]*M[2][2])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
        if(!(det>0)||!isfinite(det)||!(det>64*DBL_EPSILON*M[0][0]*M[1][1]*M[2][2])){bad=1;continue;}
        I[0][0]/=det;I[0][1]/=det;I[0][2]/=det;I[1][1]/=det;I[1][2]/=det;I[2][2]/=det;I[1][0]=I[0][1];I[2][0]=I[0][2];I[2][1]=I[1][2];
        double G[3][3];
        for(int a=0;a<3;a++)for(int c=0;c<3;c++)G[a][c]=T[a][0]*I[0][c]+T[a][1]*I[1][c]+T[a][2]*I[2][c];
        const double div=G[0][0]+G[1][1]+G[2][2],mnu=u[i].m*nu;
        double *q=st[i],e2=0;
        q[0]=I[0][0];q[1]=I[0][1];q[2]=I[0][2];q[3]=I[1][1];q[4]=I[1][2];q[5]=I[2][2];
        q[6]=mnu*(2*G[0][0]-(2./3)*div);q[7]=mnu*(G[0][1]+G[1][0]);q[8]=mnu*(G[0][2]+G[2][0]);
        q[9]=mnu*(2*G[1][1]-(2./3)*div);q[10]=mnu*(G[1][2]+G[2][1]);q[11]=mnu*(2*G[2][2]-(2./3)*div);
        for(int a=0;a<3;a++)for(int c=0;c<3;c++){const double e=.5*(G[a][c]+G[c][a])-(a==c?div/3:0);e2+=e*e;}
        const double Q=2*mnu*e2;
        if(!(Q>=0)||!isfinite(Q)){bad=1;continue;}
        r[i].heat+=Q;heat_sum+=Q;
    }
    if(bad){fprintf(stderr,"[var3d] physical viscosity: mirror face or rank-deficient gradient\n");return 0;}
    /* transpose and row bound: serial, deterministic order */
    for(int i=0;i<n;i++){
        const GfsFvGeometry*g=w->mesh.geometry+i;const double *q=st[i];double gs[3]={0},S=0;
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;const int j=f->j;const double z=f->area/f->distance;
            const double a[3]={z*(q[0]*f->r[0]+q[1]*f->r[1]+q[2]*f->r[2]),z*(q[1]*f->r[0]+q[3]*f->r[1]+q[4]*f->r[2]),z*(q[2]*f->r[0]+q[4]*f->r[1]+q[5]*f->r[2])};
            const double F[3]={q[6]*a[0]+q[7]*a[1]+q[8]*a[2],q[7]*a[0]+q[9]*a[1]+q[10]*a[2],q[8]*a[0]+q[10]*a[1]+q[11]*a[2]};
            for(int t=0;t<3;t++){r[i].force[t]+=F[t];r[j].force[t]-=F[t];gs[t]+=a[t];}
            S+=sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2])/sqrt(u[j].m);
        }
        const double gn=sqrt(gs[0]*gs[0]+gs[1]*gs[1]+gs[2]*gs[2]);
        S+=gn/sqrt(u[i].m);
        const double scale=2*u[i].m*nu*S;
        row[i]+=scale*gn/sqrt(u[i].m);
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;const int j=f->j;const double z=f->area/f->distance;
            const double a[3]={z*(q[0]*f->r[0]+q[1]*f->r[1]+q[2]*f->r[2]),z*(q[1]*f->r[0]+q[3]*f->r[1]+q[4]*f->r[2]),z*(q[2]*f->r[0]+q[4]*f->r[1]+q[5]*f->r[2])};
            row[j]+=scale*sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2])/sqrt(u[j].m);
        }
    }
    double worst=0;for(int i=0;i<n;i++)if(row[i]>worst)worst=row[i];
    if(worst>0)*bound=fmin(*bound,1/worst);
    if(b->cell_bound)for(int i=0;i<n;i++)if(row[i]>0)b->cell_bound[i]=fmin(b->cell_bound[i],1/row[i]);
    {static long calls=0;if(calls++%500==0)fprintf(stderr,"[var3d viscosity] nu=%.6g heat rate=%.9Lg step limit=%.6g\n",nu,heat_sum,worst>0?1/worst:0.);}
    return 1;
}
static int v3_prepare_rates(g3sim*s,Var3*b,GfsVarPressureState*u,Var3Rate*r,double *bound){
    GfsVarPressureWorkspace*w=&b->w;int n=w->c.n;
    memset(b->shape,0,(size_t)(b->ncell>0?b->ncell:n)*sizeof(*b->shape));memset(r,0,n*sizeof(*r));memset(b->dual,0,n*sizeof(*b->dual));
    if(!v3_shapes(b,u)){fprintf(stderr,"[var3d] rank-deficient fit\n");return 0;}
    if(v3_av_heldout()&&(v3_av_onesided()||v3_av_robust_fraction()||v3_av_mc())&&!v3_onesided_prepare(b,u))return 0;
    *bound=INFINITY;
    /* LAG3D_VAR_FACE_BOUND_HESSIAN=1: Gershgorin row of M^-1/2 H M^-1/2 for the adiabatic energy
     * E=sum_k U_k(V_k) with fixed weights, H = sum_k (gamma P_k/V_k) dV_k dV_k^T - sum_k P_k d2V_k.
     * Exact first derivatives of a Laguerre volume: dV_k/dx_l = -(A/d)(c - x_l) on the shared face,
     * dV_k/dx_k = -sum_l dV_k/dx_l. The second term vanishes for uniform pressure and is bounded per
     * face by (|P_i+dp_i - P_j - dp_j| + q) A/d. No fitted constant; Courant number unchanged. */
    static int hess=-1;if(hess<0){const char*e=getenv("LAG3D_VAR_FACE_BOUND_HESSIAN");hess=e&&!strcmp(e,"1");}
    static double *hs_S=NULL,*hs_self=NULL;static int hs_n=0;
    if(hess){
        if(hs_n<n){free(hs_S);free(hs_self);hs_S=malloc(n*sizeof(double));hs_self=malloc(n*sizeof(double));hs_n=n;}
#pragma omp parallel for schedule(static)
        for(int k=0;k<n;k++){
            const GfsFvGeometry*g=w->mesh.geometry+k;double self[3]={0,0,0},S=0;
            for(int q=0;q<g->faces;q++){
                const GfsFvNativeFace*f=g->face+q;const int l=f->j;double cl[3],nl=0;
                for(int a=0;a<3;a++){cl[a]=f->centroid[a]-f->r[a];nl+=cl[a]*cl[a];self[a]+=f->area*cl[a]/f->distance;}
                S+=f->area*sqrt(nl)/f->distance/sqrt(u[l].m);
            }
            hs_self[k]=sqrt(self[0]*self[0]+self[1]*self[1]+self[2]*self[2]);
            hs_S[k]=S+hs_self[k]/sqrt(u[k].m);
        }
    }
    /* LAG3D_VAR_PARALLEL_PREPARE=1: each cell assembles only its own side of every shared face
     * (the shared pressure load is antisymmetric), so the loop has no cross-cell writes. Same
     * arithmetic per face as the one-sided form up to the rounding of the face centroid seen from j. */
    static int par=-1;if(par<0){const char*e=getenv("LAG3D_VAR_PARALLEL_PREPARE");par=e&&!strcmp(e,"1");}
    static int imp=-1;if(imp<0){const char*e=getenv("LAG3D_VAR_AV_BOUND_IMPEDANCE");imp=e&&!strcmp(e,"1");}
    static int rot=-1;if(rot<0){const char*e=getenv("LAG3D_VAR_FACE_BOUND_ROTATION");rot=e&&!strcmp(e,"1");}
    (void)v3_av_symmetric();(void)v3_mnm_mode();
    if(v3_shock_impedance()||v3_weight_pair_impedance()){
        if(v3_faceq_n<n){free(v3_faceq_off);v3_faceq_off=malloc((size_t)(n+1)*sizeof(*v3_faceq_off));v3_faceq_n=v3_faceq_off?n:0;}
        if(!v3_faceq_off)return 0;
        long tot=0;for(int i=0;i<n;i++){v3_faceq_off[i]=tot;tot+=w->mesh.geometry[i].faces;}v3_faceq_off[n]=tot;
        if(v3_faceq_cap<tot){free(v3_faceq);free(v3_facedelta);v3_faceq=malloc((size_t)tot*sizeof(double));v3_facedelta=malloc((size_t)tot*sizeof(double));v3_faceq_cap=v3_faceq&&v3_facedelta?tot:0;}
        if(!v3_faceq||!v3_facedelta)return 0;
    }
    if(n>0&&w->mesh.geometry[0].faces>0){double e0[3];(void)v3_mnm_delta(w,b->shape,u,0,w->mesh.geometry,w->mesh.geometry[0].face,e0);}
    /* GFS_VAR_MNM_DIAG=1: DIAGNOSTIC (first two calls), linear-exactness defect of the 3D M(n,m)
     * stencil (see the 2D face_response.inc): e = weighted mean of cell centroids - face centroid. */
    {static int diag=-1,shown=0;if(diag<0){const char*q=getenv("GFS_VAR_MNM_DIAG");diag=q&&!strcmp(q,"1");}
     if(diag&&shown<2){
        shown++;double vm=0;for(int i=0;i<n;i++)vm+=u[i].V;const double h=cbrt(vm/n);
        long double e0=0,eh=0,g0e=0,ghe=0,half=0,dl=0,jj=0;long nf=0,ncs=0;
        for(int i=0;i<n;i++){
            const GfsFvGeometry*g=w->mesh.geometry+i;
            for(int k=0;k<g->faces;k++){
                const GfsFvNativeFace*f=g->face+k;const int j=f->j;if(j<=i)continue;
                double e[3];const double dlt=v3_mnm_delta(w,b->shape,u,i,g,f,e);
                const GfsFvGeometry*gj=w->mesh.geometry+j;double a0=0,ah=0,d0=0,dh=0,dpi=0,dpj=0;int nc=0;
                for(int a=0;a<g->faces;a++){const int kk=g->face[a].j;if(kk==j||kk==i)continue;for(int q=0;q<gj->faces;q++)if(gj->face[q].j==kk){nc++;break;}}
                for(int t=0;t<3;t++){
                    const double x0=.5*(g->centroid[t]+f->r[t]+gj->centroid[t])-f->centroid[t],gp=.5*(b->shape[i].gradp[t]+b->shape[j].gradp[t]);
                    a0+=x0*x0;ah+=e[t]*e[t];d0+=gp*x0;dh+=gp*e[t];
                    dpi+=b->shape[i].gradp[t]*(f->centroid[t]-g->centroid[t]);dpj+=b->shape[j].gradp[t]*(f->centroid[t]-f->r[t]-gj->centroid[t]);
                }
                const double J=(u[i].P+dpi)-(u[j].P+dpj);
                e0+=a0;eh+=ah;g0e+=d0*d0;ghe+=dh*dh;half+=.25*(u[i].P-u[j].P)*(u[i].P-u[j].P);dl+=dlt*dlt;jj+=J*J;nf++;ncs+=nc;
            }
        }
        if(nf)fprintf(stderr,"[MNM_DIAG3D] faces=%ld h=%.4g edge cells per face=%.2f | rms|e|/h two-owner=%.4f mnm=%.4f | rms gradP.e two-owner=%.4g mnm=%.4g | rms half pair difference=%.4g rms(p_mnm-pbar_rec)=%.4g rms J=%.4g\n",
            nf,h,(double)ncs/nf,(double)sqrtl(e0/nf)/h,(double)sqrtl(eh/nf)/h,(double)sqrtl(g0e/nf),(double)sqrtl(ghe/nf),(double)sqrtl(half/nf),(double)sqrtl(dl/nf),(double)sqrtl(jj/nf));
     }}
    if(n>0&&w->mesh.geometry[0].faces>0)(void)v3_viscosity(s,b,u,0,w->mesh.geometry[0].face,0.);
    if(hess&&v3_bound_coupled()&&v3_jump_n<n){free(v3_jump_om2);v3_jump_om2=malloc((size_t)n*sizeof(double));v3_jump_n=v3_jump_om2?n:0;}
    double bnd=INFINITY,ommax=v3_omega_max;
    /* GFS_VAR_AV_SQUEEZE=2: per face excess pressure, heat share, closing speed; per cell row bound of the excess */
    static double *sq_x=NULL,*sq_s=NULL,*sq_c=NULL,*sq_l=NULL;static size_t sq_cap=0;static int sq_n=0;
    if(v3_av_squeeze()==2){
        const size_t nf=(size_t)w->row[n];
        if(sq_cap<nf){free(sq_x);free(sq_s);free(sq_c);sq_x=malloc(nf*sizeof(double));sq_s=malloc(nf*sizeof(double));sq_c=malloc(nf*sizeof(double));sq_cap=sq_x&&sq_s&&sq_c?nf:0;}
        if(sq_n<n){free(sq_l);sq_l=malloc((size_t)n*sizeof(double));sq_n=sq_l?n:0;}
        if(!sq_cap||!sq_n)return 0;
        memset(sq_x,0,nf*sizeof(double));memset(sq_l,0,(size_t)n*sizeof(double));
    }
#pragma omp parallel for schedule(dynamic,256) reduction(min:bnd) reduction(max:ommax) if(par)
    for(int i=0;i<n;i++){
        GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=b->shape+i;double av_bound=0,rot_om2=0,h=cbrt(u[i].V),cb=INFINITY,sgc=INFINITY;   /* cb: step bound of this cell, sgc: its signal part */
        if(hess&&!v3_bound_coupled())rot_om2+=s->gamma*u[i].P/u[i].V*hs_self[i]*hs_S[i]/sqrt(u[i].m);
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;int j=f->j;
            const double A=f->area,d=f->distance,dp=v3_dp(g,f,c);
            const double dpx=v3_mnm_mode()==3?dp+v3_mnm_delta(w,b->shape,u,i,g,f,NULL):dp;
            double g0=0,mu=0;
            /* Assemble both pressure traces on ONE oriented face. This is the
             * same transpose as two directed loads, with the common pressure
             * cancelled before multiplication, including at a density contact. */
            if(par){
                double dpj=0;
                for(int t=0;t<3;t++)dpj+=b->shape[j].gradp[t]*
                    (f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
                double load=(A/d)*((u[i].P-u[j].P)+(dp-dpj));
                c->drive+=.5*load;
                for(int a=0;a<3;a++)r[i].force[a]+=load*f->centroid[a];
            }else
            if(j>i){
                double dpj=0;
                for(int t=0;t<3;t++)dpj+=b->shape[j].gradp[t]*
                    (f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
                double load=(A/d)*((u[i].P-u[j].P)+(dp-dpj));
                c->drive+=.5*load;b->shape[j].drive-=.5*load;
                for(int a=0;a<3;a++){
                    r[i].force[a]+=load*f->centroid[a];r[j].force[a]+=load*(f->r[a]-f->centroid[a]);
                }
            }
            for(int a=0;a<3;a++){
                double z=f->centroid[a],nt=f->normal[a];
                r[i].force[a]-=A*dpx*nt;
                g0+=(f->r[a]-z)*(u[j].v[a]-u[i].v[a])/d;mu+=(u[j].v[a]-u[i].v[a])*nt;
            }
            r[i].Vdot+=A*g0;c->cov_work+=A*dpx*g0;
            v3_last_delta=0;
            double comp=fmax(0.,-mu),av=v3_viscosity(s,b,u,i,f,comp),sh=v3_share;const double squeeze=v3_squeeze_last;
            if(sq_x){   /* excess of the squeeze factor: recorded, applied after the loop (locally implicit) */
                const size_t idx=(size_t)(f-b->faces);const double cb=.5*(s->cs[i]+s->cs[j]);
                sq_x[idx]=v3_squeeze_excess;sq_s[idx]=v3_squeeze_xshare;sq_c[idx]=comp;
                if(v3_squeeze_excess>0)sq_l[i]+=.5*(s->den[i]+s->den[j])*A*(squeeze*(cb+4*squeeze*comp)-(cb+4*comp))*(1/u[i].m+1/sqrt(u[i].m*u[j].m));
            }
            if((v3_shock_impedance()||v3_weight_pair_impedance())&&v3_faceq){v3_faceq[v3_faceq_off[i]+k]=av;v3_facedelta[v3_faceq_off[i]+k]=av>0?v3_last_delta:0;}
            if(v3_av_symmetric()&&mu>0){
                const double q=v3_viscosity_open(s,b,u,i,f,mu);
                for(int a=0;a<3;a++)r[i].force[a]+=q*A*f->normal[a];
                r[i].heat+=v3_share*q*A*mu;
            }
            for(int a=0;a<3;a++)r[i].force[a]-=av*A*f->normal[a];
            r[i].heat+=sh*av*A*comp;
            double scale=.5*(h+cbrt(u[j].V))/d,cs=.5*(s->cs[i]+s->cs[j]);
            /* LAG3D_VAR_AV_BOUND_IMPEDANCE=1: the (h/d) factor belongs to the 1D/2D pair law
             * q=rho(c+2mu)mu with mu=(h/d)*closing (gfs_variational_pair_pressure). v3_viscosity is
             * the impedance law q=delta*Zi*Zj/(Zi+Zj) with no 1/d, so its derivative bound is the
             * scale=1 branch. Measured M^-1 dF/dv stays well inside this bound (runs/debug_avjac). */
            if(imp)scale=fmin(scale,1.);
            if(v3_av_squeeze()==1)scale=squeeze;
            av_bound+=.5*(s->den[i]+s->den[j])*A*fmax(cs+4*comp,scale*(cs+4*scale*comp))*
                      (1/u[i].m+1/sqrt(u[i].m*u[j].m));
            {
             if(hess){
                double cn=0,dvn=0,dpj=0;
                for(int a=0;a<3;a++){cn+=f->centroid[a]*f->centroid[a];double q=u[j].v[a]-u[i].v[a];dvn+=q*q;
                    dpj+=b->shape[j].gradp[a]*(f->centroid[a]-f->r[a]-w->mesh.geometry[j].centroid[a]);}
                if(!v3_bound_coupled())rot_om2+=s->gamma*u[j].P/u[j].V*f->area*sqrt(cn)/d*hs_S[j]/sqrt(u[i].m);
                rot_om2+=(fabs(u[i].P+dp-u[j].P-dpj)+av)*A/d*(1/u[i].m+1/sqrt(u[i].m*u[j].m));
                const double hb=.5*(h+cbrt(u[j].V));
                {const double sg=s->courant*hb/(2*cs+4*comp);cb=fmin(cb,sg);sgc=fmin(sgc,sg);}
                /* face turning rate |dv|/d: generators may not pass or turn a face within a step */
                if(dvn>0)cb=fmin(cb,s->courant*d/sqrt(dvn));
             }else
             if(!rot)cb=fmin(cb,s->courant*d/(2*cs+4*comp+fabs(mu)));
             else{
                /* LAG3D_VAR_FACE_BOUND_ROTATION=1. The variational force on a face depends on the
                 * generator separation only through face rotation: an offset of one generator
                 * across the face turns the face, with stiffness k ~ A*Pbar/d per unit offset,
                 * the row sum over the faces of a cell bounds omega. Measured M^-1 dF/dx stays below this
                 * (runs/debug_kh_bound, runs/debug_avjac). The acoustic CFL uses the cell size,
                 * and generators may not cross within a step (d/|mu|). Same Courant number. */
                const double hb=.5*(h+cbrt(u[j].V)),pbar=.5*(u[i].P+u[j].P);
                /* Gershgorin row of M^-1 K: face rotation A*Pbar/d, same symmetrisation as av_bound. */
                /* plus the adiabatic (acoustic) part gamma*Pbar*A^2/Vbar of the same face. */
                rot_om2+=(A*pbar/d+s->gamma*pbar*A*A/(.5*(u[i].V+u[j].V)))*(1/u[i].m+1/sqrt(u[i].m*u[j].m));
                {const double sg=s->courant*hb/(2*cs+4*comp);cb=fmin(cb,sg);sgc=fmin(sgc,sg);}
                if(mu<0)cb=fmin(cb,s->courant*d/(-mu));
             }}
        }
        if(hess&&v3_bound_coupled()){if(v3_jump_om2)v3_jump_om2[i]=rot_om2;}
        else if(rot_om2>0){double om=sqrt(rot_om2);cb=fmin(cb,2*s->courant/om);if(om>ommax)ommax=om;}
        if(av_bound>0)cb=fmin(cb,1/av_bound);
        if(b->cell_bound)b->cell_bound[i]=cb;
        if(b->cell_sig)b->cell_sig[i]=sgc;
        bnd=fmin(bnd,cb);
    }
    if(sq_x&&v3_av_squeeze()==2){
        /* locally implicit repulsion (same law as 2D face_response.inc): excess scaled by 1/(1 + h max(Lambda_i,
         * Lambda_j)), h = tick (the largest allowed step when the tick is not known yet); each cell applies its side */
        const double hh=w->face_horizon>0?w->face_horizon:(isfinite(s->material_dt_max)&&s->material_dt_max<1e30?s->material_dt_max:0);
        #pragma omp parallel for schedule(dynamic,256) if(par)
        for(int i=0;i<n;i++){
            const GfsFvGeometry*g=w->mesh.geometry+i;
            for(int k=0;k<g->faces;k++){
                const GfsFvNativeFace*f=g->face+k;const size_t idx=(size_t)(f-b->faces);
                if(!(sq_x[idx]>0))continue;
                const int j=f->j;const double lam=fmax(sq_l[i],sq_l[j]),q=sq_x[idx]/(1+hh*lam);
                for(int a=0;a<3;a++)r[i].force[a]-=q*f->area*f->normal[a];
                r[i].heat+=sq_s[idx]*q*f->area*sq_c[idx];
            }
        }
    }
    *bound=fmin(*bound,bnd);v3_omega_max=ommax;
    if(getenv("LAG3D_VAR_BOUND_AUDIT"))fprintf(stderr,"[FACEBOUND] max omega_f=%.6g 2/omega=%.6g\n",v3_omega_max,2/v3_omega_max);
    v3_omega_max=0;
    /* a patch instance carries the hyperbolic operator only: the physical viscosity enters its cells through the
     * slow part (whole - patch) of the local ticks */
    if(!b->ncell&&!v3_physical_viscosity(b,u,r,bound))return 0;
    return 1;
}

/* 2026-12-02: slot incidence of one evaluation (slot = v3_fo[i] + k). v3_inc lists, for every cell t in ascending slot
 * order, the slots that write into t: its own faces (role 1), faces of other cells pointing at t (role 2), faces to its
 * own image (role 3); built by a parallel counting sort, valid for the current geometry only. */
static long *v3_fo=NULL,*v3_io=NULL,*v3_inc=NULL;static int v3_fo_n=0;static long v3_inc_cap=0;
static int v3_incidence(const GfsVarPressureWorkspace*w){
    const int n=w->c.n;
    {static int si=-1;if(si<0){const char*e=getenv("GFS_VAR_SERIAL_GATHER");si=e&&!strcmp(e,"1");}if(si||n<=2048)return 0;}
    if(v3_fo_n<n){free(v3_fo);free(v3_io);v3_fo=malloc((size_t)(n+1)*sizeof(long));v3_io=malloc((size_t)(n+2)*sizeof(long));v3_fo_n=v3_fo&&v3_io?n:0;if(!v3_fo_n)return 0;}
    v3_fo[0]=0;for(int i=0;i<n;i++)v3_fo[i+1]=v3_fo[i]+w->mesh.geometry[i].faces;
    const long T=v3_fo[n];
    if(v3_inc_cap<2*T+1){free(v3_inc);v3_inc=malloc((size_t)(2*T+1)*sizeof(long));v3_inc_cap=v3_inc?2*T+1:0;if(!v3_inc)return 0;}
    long*cnt=calloc((size_t)n+2,sizeof(long));if(!cnt)return 0;
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;long own=0;
        for(int k=0;k<g->faces;k++){const int j=g->face[k].j;own++;
            if(j!=i&&j>=0&&j<n){
                #pragma omp atomic
                cnt[j+1]++;}}
        #pragma omp atomic
        cnt[i+1]+=own;}
    v3_io[0]=0;for(int i=0;i<n;i++)v3_io[i+1]=v3_io[i]+cnt[i+1];
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++)cnt[i]=v3_io[i];
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++){const GfsFvGeometry*g=w->mesh.geometry+i;
        for(int k=0;k<g->faces;k++){const int j=g->face[k].j;const long sl=v3_fo[i]+k;long p;
            #pragma omp atomic capture
            p=cnt[i]++;
            v3_inc[p]=(sl<<2)|(j==i?3:1);
            if(j!=i&&j>=0&&j<n){
                #pragma omp atomic capture
                p=cnt[j]++;
                v3_inc[p]=(sl<<2)|2;}}}
    #pragma omp parallel for schedule(dynamic,256)
    for(int t=0;t<n;t++){long*e=v3_inc+v3_io[t];const long m=v3_io[t+1]-v3_io[t];
        for(long a=1;a<m;a++){const long x=e[a];long c=a-1;while(c>=0&&(e[c]>>2)>(x>>2)){e[c+1]=e[c];c--;}e[c+1]=x;}}
    free(cnt);return 1;
}
static int v3_rhs(g3sim*s,Var3*b,GfsVarPressureState*u,Var3Rate*r,double horizon,
                  double *bound,double *defect,int *active){
    GfsVarPressureWorkspace*w=&b->w;int n=w->c.n;
    SharedGraph graph={0};GfsVarPressureAudit audit={0};int factors=0,ok=0;
    Var3Endpoint*saved=&b->endpoint;
    w->face_horizon=horizon;
    if(horizon>0 && saved->state==u && saved->geometry_version==b->geometries){
        graph=saved->graph;
        saved->graph=(SharedGraph){0};
        saved->state=NULL;
        saved->hits++;
        memcpy(r,saved->rates,n*sizeof(*r));
        memcpy(b->dual,saved->dual,n*sizeof(*b->dual));
        *bound=saved->bound;
        memset(graph.fixed,0,n*sizeof(*graph.fixed));
        memset(graph.lambda,0,n*sizeof(*graph.lambda));
        for(int i=0;i<n;i++){
            b->shape[i].cov_work=saved->volume_work[i];
            graph.lower[i]=-INFINITY;graph.upper[i]=INFINITY;
        }
    }else{
        if(saved->state){
            shared_free(&saved->graph);
            saved->graph=(SharedGraph){0};
            saved->state=NULL;
        }
        double tp0=omp_get_wtime();
        if(!v3_prepare_rates(s,b,u,r,bound))goto done;
        double tp1=omp_get_wtime();
        if(getenv("LAG3D_CONTACT_TIMING"))fprintf(stderr,"[rhs timing] prepare=%.3f\n",tp1-tp0);
        v3_nfree=b->ncell;v3_tail[0]=b->tkin;v3_tail[1]=b->ty;
        if(!shared_make(w,u,b->shape,&graph)){fprintf(stderr,"[var3d] graph assembly failed\n");goto done;}
        /* midpoint driver: start-of-step states only (the half-step state does not set the step); kick-drift-kick
         * driver: every tick, because the evaluation of a tick sets the next step (continuous ticks) */
        if(v3_bound_coupled()&&v3_jump_om2&&(horizon==0||v3_block_levels()>=0)){
            /* coupled bound: weight-absorbed levers (native_graph.inc coupled_frequency) + pressure-jump term */
            if(!coupled_frequency(w,u,&graph))goto done;
            double worst=0;
            #pragma omp parallel for schedule(static) reduction(max:worst)
            for(int i=0;i<n;i++){const double om2=v3_coupled_om2[i]+v3_jump_om2[i];if(om2>worst)worst=om2;}
            if(getenv("LAG3D_VAR_BOUND_AUDIT"))fprintf(stderr,"[FACEBOUND coupled] omega=%.6g step=%.6g other bounds %.6g\n",sqrt(worst),worst>0?2*s->courant/sqrt(worst):0,*bound);
            /* LAG3D_VAR_COUPLED_BOUND_FACTOR (default 1): DIAGNOSTIC of how sharp the row bound is (same switch as 2D
             * GFS_VAR_COUPLED_BOUND_FACTOR); multiplies the step it allows. */
            static double cfac=-1;if(cfac<0){const char*e=getenv("LAG3D_VAR_COUPLED_BOUND_FACTOR");cfac=e?atof(e):1;if(!(cfac>0))cfac=1;}
            if(worst>0)*bound=fmin(*bound,cfac*2*s->courant/sqrt(worst));
            if(b->cell_bound){
                #pragma omp parallel for schedule(static)
                for(int i=0;i<n;i++){const double om2=v3_coupled_om2[i]+v3_jump_om2[i];if(om2>0)b->cell_bound[i]=fmin(b->cell_bound[i],cfac*2*s->courant/sqrt(om2));}
            }
        }
        if(saved->rates && horizon==0){
            memcpy(saved->rates,r,n*sizeof(*r));
            memcpy(saved->dual,b->dual,n*sizeof(*b->dual));
            for(int i=0;i<n;i++)saved->volume_work[i]=b->shape[i].cov_work;
            saved->bound=*bound;
        }
    }
    double tc0=omp_get_wtime();
    if(!shared_constrained(w,&graph,&audit,&factors)){fprintf(stderr,"[var3d] active set failed h=%.9g factors=%d\n",horizon,factors);goto done;}
    double *heat=calloc(n,sizeof(*heat));
    if(!heat)goto done;
    double tc1=omp_get_wtime();
    int contact=v3_weight_local()?0:contact_average(w,u,b->shape,&graph,&audit,heat,&factors);
    double *yK=NULL;
    if(v3_weight_local()&&v3_metric_split()){
        /* metric split (same law as 2D shared_graph.inc pressure_network): graph holds the fit metric K with
         * kin = B_K trace and y_K = B_K l (= rate - kin); the slip is b = B_S l on the graph without the
         * d/chord factor, with its own non-negative heat; the reaction below uses y_K. */
        SharedGraph g2={0};const int sweeps=v3_weight_local();
        yK=malloc((size_t)n*sizeof(*yK));
        v3_metric_pass=2;const int made=yK&&shared_make(w,u,b->shape,&g2);v3_metric_pass=0;
        v3_tail[1]=b->tys;
        if(!made){fprintf(stderr,"[var3d] metric split: slip graph failed\n");shared_free(&g2);free(yK);free(heat);goto done;}
        double *ys=g2.sol+n;long double ly=0,hs=0,sc=0;
        shared_pairs(&g2);
        local_slip3(&g2,sweeps,graph.load,g2.sol,g2.rhs,ys,g2.local_heat);
        double *oh=NULL;const double kb=v3_own_bound();
        if(kb>0){      /* ownership bound: multipliers with the final rates kin + B_S l' (see gfs_variational3d.inc) */
            int *na=calloc((size_t)n,sizeof(int)),any=0,kept=0;double *nu=calloc((size_t)graph.nf+1,sizeof(double)),*lp=malloc((size_t)n*sizeof(double));
            if(!na||!nu||!lp){free(na);free(nu);free(lp);shared_free(&g2);free(yK);free(heat);goto done;}
            const int nfr=v3_nfree?v3_nfree:n;      /* held cells of a patch keep their rates: no multiplier on their edges */
            #define OB3_RES(k,sg) ((sg)*((graph.kin[graph.edge[k].i]+ys[graph.edge[k].i])-(graph.kin[graph.edge[k].j]+ys[graph.edge[k].j]))-kb*graph.gdot[k])
            #define OB3_APPLY() do{for(int i=0;i<n;i++)lp[i]=graph.load[i];\
              for(int k=0;k<graph.nf;k++)if(graph.lam[k]!=0){lp[graph.edge[k].i]-=graph.lam[k];lp[graph.edge[k].j]+=graph.lam[k];}\
              local_slip3(&g2,sweeps,lp,g2.sol,g2.rhs,ys,g2.local_heat);}while(0)
            for(int k=0;k<graph.nf;k++){
                graph.lam[k]=0;if(!(fabs(graph.sr[k])>=kb)||graph.edge[k].i>=nfr||graph.edge[k].j>=nfr)continue;
                const double sg=graph.sr[k]>0?1:-1;
                if(OB3_RES(k,sg)>0){nu[k]=sg;na[graph.edge[k].i]++;na[graph.edge[k].j]++;any++;}
            }
            if(any){
                for(int pass=0;pass<3;pass++){
                    for(int k=0;k<graph.nf;k++){
                        if(nu[k]==0)continue;
                        const SharedEdge e=g2.edge[k];const double sg=nu[k],d=e.f->distance,K=e.f->area*(e.left_z+e.right_z)/(4*d*d);
                        const double l=fabs(graph.lam[k])+OB3_RES(k,sg)*K/(na[e.i]>na[e.j]?na[e.i]:na[e.j]);
                        graph.lam[k]=l>0?sg*l:0;
                    }
                    OB3_APPLY();
                }
                for(int round=0;round<8;round++){      /* over-corrected edges, edge by edge */
                    int bad=0;
                    for(int k=0;k<graph.nf;k++){
                        if(graph.lam[k]==0)continue;
                        if(OB3_RES(k,graph.lam[k]>0?1.:-1.)<0){graph.lam[k]=round<2?.5*graph.lam[k]:0;bad++;}
                    }
                    if(!bad)break;
                    if(round==7)for(int k=0;k<graph.nf;k++)graph.lam[k]=0;
                    OB3_APPLY();
                }
                oh=calloc((size_t)n,sizeof(double));
                int neg=!oh;
                for(int k=0;k<graph.nf&&!neg;k++){
                    if(graph.lam[k]==0)continue;
                    const SharedEdge e=g2.edge[k];const double Z=e.left_z+e.right_z,left=OB3_RES(k,graph.lam[k]>0?1.:-1.),hc=fabs(graph.lam[k])*left;
                    if(left<0){neg=1;break;}
                    oh[e.i]+=hc*e.left_z/Z;oh[e.j]+=hc*e.right_z/Z;kept++;
                }
                if(neg){fprintf(stderr,"[var3d] ownership bound: over-corrected edge left after the fixes\n");free(na);free(nu);free(lp);free(oh);shared_free(&g2);free(yK);free(heat);goto done;}
                /* the K sweeps for the final load: y_K = B_K l' of the reaction below */
                {double *yk2=malloc((size_t)n*sizeof(double));
                 if(!yk2){free(na);free(nu);free(lp);free(oh);shared_free(&g2);free(yK);free(heat);goto done;}
                 for(int i=0;i<n;i++)graph.load[i]=lp[i];
                 v3_tail[1]=b->ty;local_slip3(&graph,sweeps,graph.load,graph.sol,graph.rhs,yk2,graph.local_heat);v3_tail[1]=b->tys;
                 for(int i=0;i<n;i++)graph.rate[i]=graph.kin[i]+yk2[i];
                 free(yk2);}
            }
            #undef OB3_RES
            #undef OB3_APPLY
            {static long calls=0;if(calls++%500==0)fprintf(stderr,"[var3d] ownership bound k=%g: %d edges at the bound with a violating rate, %d multipliers kept\n",kb,any,kept);}
            free(na);free(nu);free(lp);
        }
        for(int i=0;i<n;i++){ly+=graph.load[i]*ys[i];hs+=g2.local_heat[i];sc+=fabs(graph.load[i]*ys[i]);}
        {static int he=-1;if(he<0){const char*e=getenv("GFS_VAR_HEAT_EXACT");he=e&&!strcmp(e,"1");}   /* same law as 2D */
         if(he&&!b->ncell&&hs>0&&fabsl(ly-hs)<=1e-6L*fmaxl(sc,1e-300L)){const long double f=ly/hs;long double h2=0;
          for(int i=0;i<n;i++){g2.local_heat[i]=(double)(g2.local_heat[i]*f);h2+=g2.local_heat[i];}hs=h2;}}
        if(!b->ncell&&fabsl(ly-hs)>1e-9L*fmaxl(sc,1e-300L)){fprintf(stderr,"[var3d] metric split: heat identity defect %Lg of %Lg\n",ly-hs,sc);shared_free(&g2);free(yK);free(heat);goto done;}
        for(int i=0;i<n;i++){yK[i]=graph.rate[i]-graph.kin[i];graph.rate[i]=graph.kin[i]+ys[i];heat[i]+=g2.local_heat[i];if(oh)heat[i]+=oh[i];}
        free(oh);
        if(b->ys_last)for(int i=0;i<n;i++)b->ys_last[i]=ys[i];
        shared_free(&g2);
    }else if(v3_weight_local())for(int i=0;i<n;i++)heat[i]+=graph.local_heat[i];
    if(getenv("LAG3D_CONTACT_TIMING"))fprintf(stderr,"[rhs timing] constrained=%.3f contact=%.3f\n",tc1-tc0,omp_get_wtime()-tc1);
    if(contact<0){free(heat);free(yK);goto done;}
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++){
        r[i].heat+=heat[i];
        for(int a=0;a<3;a++)r[i].force[a]+=b->shape[i].contact_force[a];
    }
    free(heat);
    *active=audit.active;
    if(b->kin_last)for(int i=0;i<n;i++){b->kin_last[i]=graph.kin[i];b->y_last[i]=yK?yK[i]:graph.rate[i]-graph.kin[i];}
    /* 2026-12-02: each cell gathers the edge terms in edge order (graph incidence), bitwise the serial edge loop */
    if(!v3_trace_split()&&(contact||v3_weight_local())&&n>2048&&(graph.ioff||shared_inc3(&graph))){
        #pragma omp parallel for schedule(static)
        for(int t=0;t<n;t++)for(int q=graph.ioff[t];q<graph.ioff[t+1];q++){
            const int k=graph.inc[q]>>1;SharedEdge e=graph.edge[k];int i=e.i,j=e.j;const GfsFvNativeFace*f=e.f;
            double z=yK?.5*(yK[i]-yK[j])/f->distance:.5*(graph.rate[i]-graph.rate[j]-(graph.kin[i]-graph.kin[j]))/f->distance;
            double force=f->area*(e.left_z+e.right_z)*z;
            if(t==i)for(int a=0;a<3;a++){
                r[i].force[a]+=force*(.5*f->normal[a]-f->centroid[a]/f->distance);
                for(int d=0;d<3;d++){double v=.5*force*f->normal[a];b->dual[i][a][d]+=v*f->centroid[d];}
            }else for(int a=0;a<3;a++){
                r[j].force[a]+=force*(.5*f->normal[a]-(f->r[a]-f->centroid[a])/f->distance);
                for(int d=0;d<3;d++){double v=.5*force*f->normal[a];b->dual[j][a][d]+=v*(f->centroid[d]-f->r[d]);}
            }
        }
    }else
    for(int k=0;k<graph.nf;k++){
        SharedEdge e=graph.edge[k];int i=e.i,j=e.j;const GfsFvNativeFace*f=e.f;
        double z=yK?.5*(yK[i]-yK[j])/f->distance:.5*(graph.rate[i]-graph.rate[j]-(graph.kin[i]-graph.kin[j]))/f->distance;
        double force=f->area*(e.left_z+e.right_z)*z;
        if(!contact&&!v3_weight_local()){r[i].heat+=f->area*e.left_z*z*z;r[j].heat+=f->area*e.right_z*z*z;}
        if(v3_trace_split()){      /* transpose of the split target (native_graph.inc) */
            double aj,gi[3],gj[3];v3_split_coef(v3_trace_split(),f->normal,f->centroid,f->distance,&aj,gi,gj);
            for(int a=0;a<3;a++){
                r[i].force[a]+=force*((1-aj)*f->normal[a]-f->centroid[a]/f->distance);
                r[j].force[a]+=force*(aj*f->normal[a]-(f->r[a]-f->centroid[a])/f->distance);
                for(int d=0;d<3;d++){const double v=force*f->normal[a];b->dual[i][a][d]+=v*gi[d];b->dual[j][a][d]+=v*gj[d];}
            }
        }else
        for(int a=0;a<3;a++){
            r[i].force[a]+=force*(.5*f->normal[a]-f->centroid[a]/f->distance);
            r[j].force[a]+=force*(.5*f->normal[a]-(f->r[a]-f->centroid[a])/f->distance);
            for(int d=0;d<3;d++){
                double v=.5*force*f->normal[a];
                b->dual[i][a][d]+=v*f->centroid[d];b->dual[j][a][d]+=v*(f->centroid[d]-f->r[d]);
            }
        }
    }
    free(yK);
    /* reaction of the local ownership constraint (native_graph.inc shared_local): the two generators of an
     * edge held at the limit are pushed apart with 2 lambda r */
    if(v3_weight_local())for(int k=0;k<graph.nf;k++){
        if(graph.lam[k]==0)continue;
        const SharedEdge e=graph.edge[k];const GfsFvNativeFace*f=e.f;const double l=(v3_own_bound()>0?v3_own_bound():1)*fabs(graph.lam[k]);      /* ownership bound: -/+ 2 k lambda r */
        for(int a=0;a<3;a++){r[e.i].force[a]-=2*l*f->r[a];r[e.j].force[a]+=vp_sign(f->mirror,a)*2*l*f->r[a];}
    }
    double residual=0,row_scale=0,gap=0;
    if(graph.frow&&n>2048){   /* y = L x row by row in parallel, in the serial order of each row (2026-12-02) */
        #pragma omp parallel for schedule(static)
        for(int t=0;t<n;t++){double y=0;
            for(int k=graph.frow[t];k<graph.frow[t+1];k++){const int j=graph.fcol[k];
                if(j<t){const double a=(-graph.fmat[k])*(graph.rate[j]-graph.rate[t]);y-=a;}
                else{const double a=(-graph.fmat[k])*(graph.rate[t]-graph.rate[j]);y+=a;}}
            graph.sol[t]=y;}
    }else shared_L(&graph,graph.rate,graph.sol);
    double *padj=v3_incidence(w)?malloc(3*(size_t)v3_fo[n]*sizeof(double)+24):NULL;
    if(padj){
        double bmin=*bound;
        #pragma omp parallel for schedule(static) reduction(max:residual,row_scale,gap) reduction(min:bmin)
        for(int i=0;i<n;i++){
            GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=b->shape+i;
            double lambda=graph.lambda[i];r[i].etadot=graph.rate[i];
            residual=fmax(residual,fabs(graph.drive[i]-lambda-graph.sol[i]));
            row_scale=fmax(row_scale,fabs(graph.drive[i])+fabs(lambda)+graph.diag[i]*fabs(graph.rate[i]));
            gap=fmax(gap,fmax(graph.lower[i]-graph.rate[i],graph.rate[i]-graph.upper[i]));
            for(int k=0;k<g->faces;k++){
                const GfsFvNativeFace*f=g->face+k;int j=f->j;
                double wt=v3_kin_fit_weight(f->area,f->distance),t[3];
                for(int a=0;a<3;a++)t[a]=wt*v3_dot(c->inv[a],f->r);
                for(int a=0;a<3;a++)padj[3*(v3_fo[i]+k)+a]=v3_dot(b->dual[i][a],t);
                double flow=.5*f->area/f->distance*(graph.rate[i]-graph.rate[j]);
                r[i].Vdot+=flow;c->cov_work+=flow*(v3_dp(g,f,c)+(v3_mnm_mode()==3?v3_mnm_delta(w,b->shape,u,i,g,f,NULL):0));
            }
            r[i].Kdot=(r[i].heat-c->cov_work)*u[i].K/u[i].U;
            double h=cbrt(u[i].V);
            {const double cb=s->courant*h/(s->cs[i]+h*fabs(r[i].Vdot)/u[i].V);bmin=fmin(bmin,cb);if(b->cell_bound)b->cell_bound[i]=fmin(b->cell_bound[i],cb);if(b->cell_sig)b->cell_sig[i]=fmin(b->cell_sig[i],cb);}
        }
        *bound=bmin;
        #pragma omp parallel for schedule(static)
        for(int t=0;t<n;t++)for(long q=v3_io[t];q<v3_io[t+1];q++){
            const long sl=v3_inc[q]>>2;const int role=(int)(v3_inc[q]&3);
            for(int a=0;a<3;a++){const double adj=padj[3*sl+a];if(role&1)r[t].force[a]-=adj;if(role&2)r[t].force[a]+=adj;}
        }
        free(padj);
    }else
    for(int i=0;i<n;i++){
        GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=b->shape+i;
        double lambda=graph.lambda[i];r[i].etadot=graph.rate[i];
        residual=fmax(residual,fabs(graph.drive[i]-lambda-graph.sol[i]));
        row_scale=fmax(row_scale,fabs(graph.drive[i])+fabs(lambda)+graph.diag[i]*fabs(graph.rate[i]));
        gap=fmax(gap,fmax(graph.lower[i]-graph.rate[i],graph.rate[i]-graph.upper[i]));
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;int j=f->j;
            double wt=v3_kin_fit_weight(f->area,f->distance),t[3];
            for(int a=0;a<3;a++)t[a]=wt*v3_dot(c->inv[a],f->r);
            for(int a=0;a<3;a++){
                double adj=v3_dot(b->dual[i][a],t);r[i].force[a]-=adj;r[j].force[a]+=adj;
            }
            double flow=.5*f->area/f->distance*(graph.rate[i]-graph.rate[j]);
            r[i].Vdot+=flow;c->cov_work+=flow*(v3_dp(g,f,c)+(v3_mnm_mode()==3?v3_mnm_delta(w,b->shape,u,i,g,f,NULL):0));
        }
        r[i].Kdot=(r[i].heat-c->cov_work)*u[i].K/u[i].U;
        double h=cbrt(u[i].V);
        {const double cb=s->courant*h/(s->cs[i]+h*fabs(r[i].Vdot)/u[i].V);*bound=fmin(*bound,cb);if(b->cell_bound)b->cell_bound[i]=fmin(b->cell_bound[i],cb);if(b->cell_sig)b->cell_sig[i]=fmin(b->cell_sig[i],cb);}
    }
    if(!v3_weight_local()&&(residual>2e-10*fmax(row_scale,1e-24)||gap>1e-12*fmax(1.,row_scale))){
        fprintf(stderr,"[var3d] graph residual=%g scale=%g gap=%g horizon=%g\n",residual,row_scale,gap,horizon);goto done;
    }
    long double work=0,sum=0;
    for(int i=0;i<n;i++){
        double thermal=-u[i].P*r[i].Vdot+r[i].heat-b->shape[i].cov_work;
        work+=thermal;sum+=fabs(thermal);
        for(int d=0;d<3;d++){double mech=u[i].v[d]*r[i].force[d];work+=mech;sum+=fabs(mech);}
        if(!isfinite(r[i].Kdot)||!(r[i].heat>=0)){if(getenv("LAG3D_CONTACT_TIMING"))fprintf(stderr,"[var3d] reject cell=%d heat=%.6g Kdot=%.6g h=%.4g\n",i,r[i].heat,r[i].Kdot,horizon);goto done;}
    }
    *defect=(double)(fabsl(work)/fmaxl(sum,1e-25L));
    if(b->ncell)*defect=0;      /* a patch is an open system: no identity of its own */
    ok=isfinite(*defect)&&*defect<=2e-9&&*bound>0;
    if(!ok)fprintf(stderr,"[var3d] pressure-work defect=%g bound=%g\n",*defect,*bound);
done:
    v3_nfree=0;v3_tail[0]=v3_tail[1]=NULL;
    if(ok && saved->rates && horizon==0){
        saved->state=u;
        saved->geometry_version=b->geometries;
        saved->graph=graph;
    }else{
        shared_free(&graph);
    }
    return ok;
}
/* Time-centred work (LAG3D_VAR_CENTERED_WORK=1, fixed weights only).
 * Over a step h with force F the kinetic energy of a cell changes by exactly
 * h F.(v + h F/2m). The volume rate, the reconstruction work and the viscous heat are
 * linear in the velocity field for the frozen stage geometry, and the force is their
 * transpose. Evaluating those same maps on the time-centred velocity v + h F/2m gives a
 * thermal update that balances the kinetic one through the faces, so no kinetic
 * remainder is charged to the internal energy of the accelerated cell itself. */
static Var3 *v3_centered=NULL;
static double v3_centered_worst=0;static long v3_centered_negative_rejects=0;
static int v3_centered_power(const g3sim*s,Var3*b,const GfsVarPressureState*base,const GfsVarPressureState*a,
                             const Var3Rate*r,double h,double *power){
    GfsVarPressureWorkspace*w=&b->w;const int n=w->c.n;
    double (*vc)[3]=malloc((size_t)n*sizeof(*vc));if(!vc)return 0;
    for(int i=0;i<n;i++)for(int d=0;d<3;d++)vc[i][d]=base[i].v[d]+.5*h*r[i].force[d]/base[i].m;
    long double work=0,sum=0;long negf=0,negc=0;double minheat=0;
#pragma omp parallel for schedule(static) reduction(+:work,sum,negf,negc) reduction(min:minheat)
    for(int i=0;i<n;i++){
        const GfsFvGeometry*g=w->mesh.geometry+i;const FaceShapeCell*c=b->shape+i;
        double vdot=0,cov=0,heat=0;
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;const int j=f->j;
            const double A=f->area,dist=f->distance,dp=v3_dp(g,f,c);
            double g0=0,mu_stage=0,mu=0;
            for(int t=0;t<3;t++){
                g0+=(f->r[t]-f->centroid[t])*(vc[j][t]-vc[i][t])/dist;
                mu_stage+=(a[j].v[t]-a[i].v[t])*f->normal[t];
                mu+=(vc[j][t]-vc[i][t])*f->normal[t];
            }
            vdot+=A*g0;cov+=A*dp*g0;
            const double comp=fmax(0.,-mu_stage);
            if(comp>0){double q=v3_viscosity(s,b,a,i,f,comp),hf=v3_share*q*A*(-mu);heat+=hf;if(hf<0)negf++;}
            else if(v3_av_symmetric()&&mu_stage>0){double q=v3_viscosity_open(s,b,a,i,f,mu_stage),hf=v3_share*q*A*mu;heat+=hf;if(hf<0)negf++;}
        }
        /* entropy may not decrease beyond roundoff of the cell's internal energy over the step */
        if(heat<0){minheat=fmin(minheat,heat);if(heat*h<-1e-12*base[i].U)negc++;}
        power[i]=-a[i].P*vdot-cov+heat;
        double mech=0;for(int t=0;t<3;t++)mech+=r[i].force[t]*vc[i][t];
        work+=power[i]+mech;sum+=fabs(power[i])+fabs(mech);
    }
    free(vc);
    const double defect=(double)(fabsl(work)/fmaxl(sum,1e-25L));
    v3_centered_worst=fmax(v3_centered_worst,defect);
    if(!(defect<=2e-9)){fprintf(stderr,"[var3d] centred-work defect=%g h=%g\n",defect,h);return 0;}
    /* The viscous heat on the centred velocity has no sign guarantee (coefficient from the stage).
     * Record it; with LAG3D_VAR_CENTERED_STRICT=1 a cell with net negative viscous heat rejects the trial. */
    if(negf&&getenv("LAG3D_VAR_BOUND_AUDIT"))fprintf(stderr,"[CENTRED_HEAT] h=%.4g negative_faces=%ld negative_cells=%ld min_cell_heat=%.4g\n",h,negf,negc,minheat);
    {static int strict=-1;if(strict<0){const char*e=getenv("LAG3D_VAR_CENTERED_STRICT");strict=e&&!strcmp(e,"1");}
     if(strict&&negc){v3_centered_negative_rejects++;return 0;}}
    return 1;
}
static int v3_step(const g3sim*s,const GfsVarPressureState*base,const GfsVarPressureState*a,
                   const Var3Rate*r,double h,int extensive,GfsVarPressureState*out){
    if(!extensive)return 0;
    double *centred=NULL;
    if(v3_centered){
        centred=malloc((size_t)s->n*sizeof(*centred));
        if(!centred||!v3_centered_power(s,v3_centered,base,a,r,h,centred)){free(centred);return 0;}
    }
    for(int i=0;i<s->n;i++){
        out[i]=base[i];double power=centred?centred[i]:a[i].U/a[i].K*r[i].Kdot-a[i].P*r[i].Vdot;
        for(int d=0;d<3;d++){
            double shift=h*a[i].v[d],kick=h*r[i].force[d]/base[i].m;
            if(!isfinite(shift)||fabs(shift)>=.5*s->L[d])return 0;
            double x=base[i].x[d]+shift;
            out[i].x[d]=x-s->L[d]*floor((x-s->lo[d])/s->L[d]);
            out[i].v[d]=base[i].v[d]+kick;
            if(!centred)power+=(a[i].v[d]-base[i].v[d]-.5*kick)*r[i].force[d];
            if(!isfinite(out[i].v[d])){free(centred);return 0;}
        }
        out[i].W=base[i].W+h*r[i].etadot;out[i].U=base[i].U+h*power;
        if(!(out[i].U>0 && isfinite(out[i].U) && isfinite(out[i].W))){
            if(getenv("LAG3D_VAR_DEBUG_REJECT"))fprintf(stderr,"[var3d reject] cell=%d h=%.6g Ubase=%.6g Unew=%.6g power=%.6g P=%.6g V=%.6g\n",i,h,base[i].U,out[i].U,power,a[i].P,a[i].V);
            free(centred);return 0;}
    }
    free(centred);
    return 1;
}
/* GFS_VAR_BLOCK_KDK=L: the kick-drift-kick macro step of the 2D block path (gfs_vp_block_kdk in
 * gfs_variational_pressure_native.inc) and of the 1D driver (suite.c vp_kdk) with every cell at the finest tick:
 * H = min(2^L x bound, cap) = N h_f. Every tick: all generators drift with their half-kicked velocity, the operator
 * is evaluated at the state predicted to the tick (velocity, U and W half a tick ahead of their accumulated
 * values), U and W take the fresh rates with trapezoid weights, the kick closes the tick and opens the next. The
 * mechanical work weight x F.v of every evaluation goes to an account from which the kicks draw their change of
 * kinetic energy; its remainder returns to U of the same cell (exact total energy). r0 = rates at base.
 * Continuous ticks (GFS_VAR_BLOCK_CONTINUE, default on; as in 2D): the evaluation closing the last tick also opens
 * the next macro step (carry != 0: its thermal rate and mechanical work are taken from the carried arrays); the
 * corrected state is evaluated only when a step ends at an output time. */
static double *v3_carry_e=NULL,*v3_carry_fv=NULL;
static double v3_step_worst=0;      /* largest (tick)/(bound measured at the tick) of the last macro step */
static int v3_lazy=0;      /* the committed state has no closing evaluation (weights corrected, geometry of the predicted ones) */
static int v3_block_levels(void){static int v=-2;if(v==-2){const char*e=getenv("GFS_VAR_BLOCK_KDK");v=e?atoi(e):-1;if(v>12)v=12;}return v;}
static int v3_geometry(g3sim*,Var3*,GfsVarPressureState*,int);
/* Cells within `rings` face rings of the seed cells (seed[i] != 0), by the face lists of the last geometry.
 * depth[i] = ring of the cell (0 = seed) or -1; list = the cells in the order they were reached. Returns their number. */
static int v3_rings(const Var3*b3,int n,const unsigned char*seed,int rings,int*depth,int*list){
    int nl=0;
    for(int i=0;i<n;i++){depth[i]=seed[i]?0:-1;if(seed[i])list[nl++]=i;}
    for(int q=0;q<nl;q++){
        const int i=list[q];if(depth[i]>=rings)continue;
        const GfsFvGeometry*g=b3->w.mesh.geometry+i;
        for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j>=0&&j<n&&depth[j]<0){depth[j]=depth[i]+1;list[nl++]=j;}}
    }
    return nl;
}
/* Number of cells within `rings` face rings of the seeds (the count v3_rings returns), by a parallel ring expansion
 * over each cell's own face list (2026-12-02); next is a work array of n ints. */
static int v3_rings_count(const Var3*b3,int n,const unsigned char*seed,int rings,int*depth,int*next){
    if(n<=4096)return v3_rings(b3,n,seed,rings,depth,next);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++){depth[i]=seed[i]?0:-1;next[i]=depth[i];}
    for(int d=0;d<rings;d++){
        #pragma omp parallel for schedule(static)
        for(int i=0;i<n;i++){
            if(depth[i]!=d)continue;
            const GfsFvGeometry*g=b3->w.mesh.geometry+i;
            for(int k=0;k<g->faces;k++){const int j=g->face[k].j;if(j>=0&&j<n&&depth[j]<0){
                #pragma omp atomic write
                next[j]=d+1;}}
        }
        memcpy(depth,next,(size_t)n*sizeof(int));
    }
    long c=0;
    #pragma omp parallel for schedule(static) reduction(+:c)
    for(int i=0;i<n;i++)c+=depth[i]>=0;
    return (int)c;
}
/* LAG3D_VAR_LOCAL_DIAG=K (DIAGNOSTIC): what local ticks could gain. For macro steps H = 2^l x (smallest bound):
 * cells with a bound below H, the patch they need (K rings + 2 rings of samples) and the cost of a macro step
 * relative to whole-mesh ticks, (1 + (2^l - 1) patch/n) / 2^l. */
static void v3_local_diag(const Var3*b3,int n,double hb,double time){
    static int K=-1;if(K<0){const char*e=getenv("LAG3D_VAR_LOCAL_DIAG");K=e?atoi(e):0;}
    static long calls=0;if(K<=0||!b3->cell_bound||(calls++%50))return;
    unsigned char*seed=malloc((size_t)n);int*depth=malloc((size_t)n*sizeof(int)),*list=malloc((size_t)n*sizeof(int));
    if(seed&&depth&&list){
        double bmin=INFINITY;for(int i=0;i<n;i++)bmin=fmin(bmin,b3->cell_bound[i]);
        fprintf(stderr,"[LOCAL_DIAG] t=%.6g step bound used %.4g, smallest cell bound %.4g; macro step H = 2^l x bound (K=%d)\n",time,hb,bmin,K);
        for(int l=1;l<=6;l++){
            const double H=ldexp(hb,l);long ns=0;
            for(int i=0;i<n;i++){seed[i]=b3->cell_bound[i]<H;ns+=seed[i];}
            const double N=ldexp(1.,l);
            fprintf(stderr,"[LOCAL_DIAG]  l=%d H=%.4g below %ld (%.2f %%); cells within r rings (%% of mesh, relative cost):",l,H,ns,100.*ns/n);
            static const int rr[6]={1,2,3,4,6,10};
            for(int q=0;q<6;q++){const int nm=v3_rings(b3,n,seed,rr[q],depth,list);fprintf(stderr," r=%d %.1f %% (%.3f)",rr[q],100.*nm/n,(1+(N-1)*(double)nm/n)/N);}
            fprintf(stderr,"\n");
            if(ns>=n)break;
        }
    }
    free(seed);free(depth);free(list);
}
#include "gfs_variational3d_patch.inc"
/* LOCAL TICKS (2026-11-30, GFS_VAR_BLOCK_REGION=K; the same rule as the 2D host gfs_vp_block_kdk):
 *  - levels from the per-cell bounds of the start state; candidates H_j = H/2^j with the same finest tick; a patch
 *    step H_j costs one whole-mesh evaluation and N_j + 1 patch evaluations (N_j - 1 ticks and the two values of the
 *    slow part); the candidate with the least work per unit time is taken, and it must save 10 % against whole-mesh
 *    ticks; otherwise the step is one tick of the whole mesh (as without the switch at L = 0);
 *  - inner cells (the cells below H and K - G rings, GFS_VAR_BLOCK_GUARD=G, default 2) take the fresh rates of the
 *    patch operator at every tick; every other cell is held: one kick-drift-kick step H with the two whole-mesh
 *    evaluations, U and W by the trapezoid of the same two, linear prediction in between as a neighbour;
 *  - slow part = whole - patch at the same state, at the two ends of the macro step: an impulse of weight
 *    (H - h_f)/2 on the inner cells (the weight the held cells give to their whole rates);
 *  - the remainders of the energy identity and of the total momentum (two time weights across the edge of the
 *    inner set) go to the held cells of the patch (guard rings and sites), by mass. */
static int v3_kdk(g3sim*s,Var3*b3,const GfsVarPressureState*b,const Var3Rate*r0,double hb,double cap,int L,
                  GfsVarPressureState*cur,Var3Rate*rk,GfsVarPressureState*out,double*Hout,double*worst,int carry,double*last_bound){
    const int n=s->n;double H=ldexp(hb,L);if(cap>0)H=fmin(H,cap);
    int Lmax=0;while(Lmax<L&&ldexp(H,-Lmax)>hb)Lmax++;
    if(ldexp(H,-Lmax)>hb)H=ldexp(hb,Lmax);
    int N=1<<Lmax;double hf=H/N;
    if(!(hf>0))return 0;
    v3_step_worst=0;
    v3_local_diag(b3,n,hb,s->time);
    static int K=-1,G=-1,slow_on=-1;
    if(K<0){const char*e=getenv("GFS_VAR_BLOCK_REGION"),*q=getenv("GFS_VAR_BLOCK_GUARD"),*z=getenv("GFS_VAR_BLOCK_SLOW");K=e?atoi(e):0;G=q?atoi(q):2;if(G<0)G=0;if(G>K)G=K;
        /* The slow part is evaluated when the whole-mesh operator has physics that the patch operator has not (here the
         * physical viscosity). Otherwise whole - patch is only the truncation of the patch at its guard rings, which the
         * guard rings make negligible, and the two extra patch evaluations are not spent (GFS_VAR_BLOCK_SLOW=1 forces them). */
        slow_on=z?atoi(z)!=0:(v3_viscosity_nu()>0);}
    V3Patch*P=&v3_patch;int patch=0,seljump=0;double selcost=1;unsigned char*held=NULL;double (*slow)[6]=NULL;
    const double tsel0=omp_get_wtime();
    if(K>=1&&Lmax>0&&b3->cell_bound&&b3->kin_last){
        int *lev=malloc((size_t)n*sizeof(int)),*lv=malloc((size_t)n*sizeof(int)),*dep=malloc((size_t)n*sizeof(int)),*lst=malloc((size_t)n*sizeof(int));
        unsigned char*sd=malloc((size_t)n);
        if(lev&&lv&&dep&&lst&&sd){
            double bmin=INFINITY;for(int i=0;i<n;i++)bmin=fmin(bmin,b3->cell_bound[i]);
            const double shrink=bmin>0?fmin(1.,hb/bmin):1;      /* the step bound in use may be below the smallest cell bound (retries) */
            for(int i=0;i<n;i++){int l=0;while(l<Lmax&&ldexp(H,-l)>b3->cell_bound[i]*shrink)l++;lev[i]=l;}
            double best=.9*N;int bj=-1;
            /* REACH (as in 2D): in a macro step H_j a signal from a cell crosses Courant x H_j / (its signal bound)
             * cells; a cell that needs finer steps makes the cells within that many rings tick with it. Together
             * with the level limit this is one integer field that falls by one per ring. */
            #define V3_SEED(J,OUT) do{const double Hj=ldexp(H,-(J));for(int i=0;i<n;i++){int v=lev[i]>(J)?lev[i]-(J):0;\
                if(v>0&&b3->cell_sig&&b3->cell_sig[i]>0){const double rr=s->courant*Hj/(b3->cell_sig[i]*shrink);const int q=1+(rr<64?(int)rr:64);if(q>v)v=q;}(OUT)[i]=v;}\
                v3_level_limit(b3,n,(OUT));}while(0)
            for(int j=0;j<Lmax;j++){
                long ns=0;V3_SEED(j,lv);
                for(int i=0;i<n;i++){sd[i]=lv[i]>0;ns+=sd[i];}
                if(!ns)continue;
                const int nm=v3_rings_count(b3,n,sd,K,dep,lst);
                const double Nj=ldexp(1.,Lmax-j),cost=(1+(Nj+(slow_on?1:-1))*(double)nm/n)*ldexp(1.,j);
                if(cost<best){best=cost;bj=j;}
            }
            if(bj>=0){
                V3_SEED(bj,lv);
                for(int i=0;i<n;i++)sd[i]=lv[i]>0;
                if(v3_patch_build(P,s,b3,n,sd,K,G,dep,lst)&&(held=malloc((size_t)n))&&(slow=calloc((size_t)n,sizeof(*slow)))){
                    H=ldexp(H,-bj);Lmax-=bj;N=1<<Lmax;seljump=bj;selcost=best/ldexp(1.,Lmax+bj);patch=1;
                    memset(held,1,(size_t)n);for(int q=0;q<P->nm;q++)if(P->dep[q]<=K-G)held[P->cell[q]]=0;
                }
            }
            #undef V3_SEED
            if(!patch){H=cap>0?fmin(hb,cap):hb;Lmax=0;N=1;hf=H;}      /* no patch: one step of the whole mesh, as without the switch at L = 0 */
        }
        free(lev);free(lv);free(dep);free(lst);free(sd);
    }
    v3_tm[0]+=omp_get_wtime()-tsel0;
    if(patch&&slow_on){
        /* opening value of the slow part: whole - patch at the state of the rates r0 */
        double pbnd=0;const GfsVarPressureState*st0=carry&&v3_carry_state?v3_carry_state:b;
        if(v3_patch_evaluate(P,st0,hf,&pbnd)){
            for(int q=0;q<P->nm;q++){const int i=P->cell[q];if(held[i])continue;
                const GfsVarPressureState*pu=P->u+q;const Var3Rate*rp=P->r+q;
                double ew=b[i].U/b[i].K*r0[i].Kdot-b[i].P*r0[i].Vdot,fw=v3_dot(r0[i].force,b[i].v);
                if(carry){ew=v3_carry_e[i];fw=v3_carry_fv[i];}
                for(int d=0;d<3;d++)slow[i][d]=r0[i].force[d]-rp->force[d];
                slow[i][3]=ew-(pu->U/pu->K*rp->Kdot-pu->P*rp->Vdot);slow[i][4]=fw-v3_dot(rp->force,pu->v);slow[i][5]=r0[i].etadot-rp->etadot;
            }
        }else{patch=0;free(held);held=NULL;free(slow);slow=NULL;H=cap>0?fmin(hb,cap):hb;Lmax=0;N=1;hf=H;}
    }
    #define V3HELD(i) (patch&&held[i])
    double *Ust=malloc((size_t)n*sizeof(double)),*Wst=malloc((size_t)n*sizeof(double)),*eprev=malloc((size_t)n*sizeof(double));
    double *wfresh=malloc((size_t)n*sizeof(double)),*pend=malloc((size_t)n*sizeof(double));
    double (*vh)[3]=malloc((size_t)n*sizeof(*vh)),(*ah)[3]=malloc((size_t)n*sizeof(*ah));
    int ok=Ust&&Wst&&eprev&&wfresh&&pend&&vh&&ah;
    if(!v3_carry_e){v3_carry_e=g3_alloc((size_t)n*sizeof(double));v3_carry_fv=g3_alloc((size_t)n*sizeof(double));}
    if(!v3_carry_state)v3_carry_state=g3_alloc((size_t)n*sizeof(*v3_carry_state));
    long double defect=0,dpin[3]={0,0,0};
    for(int i=0;i<n&&ok;i++){
        cur[i]=b[i];
        const double m=b[i].m,hi=V3HELD(i)?H:hf;double e=b[i].U/b[i].K*r0[i].Kdot-b[i].P*r0[i].Vdot,fv=0;
        for(int d=0;d<3;d++)fv+=r0[i].force[d]*b[i].v[d];
        if(carry){e=v3_carry_e[i];fv=v3_carry_fv[i];}
        Ust[i]=b[i].U+.5*hi*e;Wst[i]=b[i].W+.5*hi*r0[i].etadot;eprev[i]=e;wfresh[i]=r0[i].etadot;pend[i]=.5*hi*fv;
        /* remainders = (what the inner cells received with the tick weights) - (what one step H with the two whole
         * evaluations would have given them): sums over the inner cells only (as 1D and 2D) */
        if(patch&&!held[i]){defect+=(.5*hf-.5*H)*(e+fv);for(int d=0;d<3;d++)dpin[d]-=.5*H*r0[i].force[d];}
        for(int d=0;d<3;d++){const double dv=.5*hi*r0[i].force[d]/m;pend[i]-=m*dv*(b[i].v[d]+.5*dv);vh[i][d]=b[i].v[d]+dv;ah[i][d]=r0[i].force[d]/m;}
        if(patch&&!held[i]){      /* opening impulse of the slow part */
            const double ws=.5*(H-hf);
            Ust[i]+=ws*slow[i][3];Wst[i]+=ws*slow[i][5];pend[i]+=ws*slow[i][4];defect+=ws*(slow[i][3]+slow[i][4]);
            for(int d=0;d<3;d++){const double dv=ws*slow[i][d]/m;pend[i]-=m*dv*(vh[i][d]+.5*dv);vh[i][d]+=dv;}
        }
    }
    for(int k=1;k<=N&&ok;k++){
        const double wk=k==N?.5*hf:hf;const int sub=patch&&k<N;
        for(int i=0;i<n&&ok;i++){
            const int hd=V3HELD(i);const double hi=hd?H:hf,tau=(hd?k:1)*hf-.5*hi;      /* from the middle of the cell's step to the tick */
            for(int d=0;d<3;d++){
                const double shift=hf*vh[i][d];
                if(!isfinite(shift)||fabs(shift)>=.5*s->L[d]){ok=0;break;}
                const double x=cur[i].x[d]+shift;
                cur[i].x[d]=x-s->L[d]*floor((x-s->lo[d])/s->L[d]);
                cur[i].v[d]=vh[i][d]+tau*ah[i][d];
            }
            if(hd){const double f=k==N?.5*H:k*hf;cur[i].W=(k==N?Wst[i]:b[i].W)+f*wfresh[i];cur[i].U=(k==N?Ust[i]:b[i].U)+f*eprev[i];}
            else{cur[i].W=Wst[i]+.5*hf*wfresh[i];cur[i].U=Ust[i]+.5*hf*eprev[i];}
            if(!(cur[i].U>0)||!isfinite(cur[i].U)||!isfinite(cur[i].W))ok=0;
        }
        if(!ok)break;
        double bound=0,dfc=0;int active=0;
        if(sub){
            if(!v3_patch_evaluate(P,cur,hf,&bound)){ok=0;break;}
            for(int q=0;q<P->nm;q++){const int i=P->cell[q];if(held[i])continue;
                rk[i]=P->r[q];cur[i].V=P->u[q].V;cur[i].P=P->u[q].P;cur[i].K=P->u[q].K;
                const double cb=P->b.cell_bound[q];if(cb>0&&hf/cb>v3_step_worst)v3_step_worst=hf/cb;}
        }else{
            b3->w.blend_base=NULL;
            {const double t0=omp_get_wtime();
             if(!v3_geometry(s,b3,cur,0)){ok=0;break;}
             const double t1=omp_get_wtime();
             if(!v3_rhs(s,b3,cur,rk,hf,&bound,&dfc,&active)){ok=0;break;}
             v3_tm[3]+=t1-t0;v3_tm[4]+=omp_get_wtime()-t1;v3_tm[6]+=1;}
            *worst=fmax(*worst,dfc);*last_bound=bound;
            if(patch){for(int i=0;i<n;i++){const double cb=b3->cell_bound[i],hi=held[i]?H:hf;if(cb>0&&hi/cb>v3_step_worst)v3_step_worst=hi/cb;}}
            else if(bound>0&&hf/bound>v3_step_worst)v3_step_worst=hf/bound;
            if(k==N)memcpy(v3_carry_state,cur,(size_t)n*sizeof(*cur));
            if(patch&&slow_on){      /* closing value of the slow part: whole - patch at the closing state */
                double pbnd=0;
                if(!v3_patch_evaluate(P,cur,hf,&pbnd)){ok=0;break;}
                for(int q=0;q<P->nm;q++){const int i=P->cell[q];if(held[i])continue;
                    const GfsVarPressureState*pu=P->u+q;const Var3Rate*rp=P->r+q;
                    for(int d=0;d<3;d++)slow[i][d]=rk[i].force[d]-rp->force[d];
                    slow[i][3]=(cur[i].U/cur[i].K*rk[i].Kdot-cur[i].P*rk[i].Vdot)-(pu->U/pu->K*rp->Kdot-pu->P*rp->Vdot);
                    slow[i][4]=v3_dot(rk[i].force,cur[i].v)-v3_dot(rp->force,pu->v);slow[i][5]=rk[i].etadot-rp->etadot;
                }
            }
        }
        for(int i=0;i<n;i++){
            const int hd=V3HELD(i);if(sub&&hd)continue;
            const double m=cur[i].m,e=cur[i].U/cur[i].K*rk[i].Kdot-cur[i].P*rk[i].Vdot,hi=hd?H:hf,wq=hd?.5*H:wk;double fv=0,vs[3];
            for(int d=0;d<3;d++)fv+=rk[i].force[d]*cur[i].v[d];
            if(k==N){v3_carry_e[i]=e;v3_carry_fv[i]=fv;}
            Ust[i]+=wq*e;Wst[i]+=wq*rk[i].etadot;eprev[i]=e;wfresh[i]=rk[i].etadot;
            if(patch&&!hd){defect+=(k==N?wq-.5*H:wq)*(e+fv);if(k==N)for(int d=0;d<3;d++)dpin[d]-=.5*H*rk[i].force[d];}
            pend[i]+=.5*hi*fv;
            for(int d=0;d<3;d++){const double dv=.5*hi*rk[i].force[d]/m;pend[i]-=m*dv*(vh[i][d]+.5*dv);vs[d]=vh[i][d]+dv;}
            Ust[i]+=pend[i];pend[i]=0;
            if(patch&&k==N&&!hd){      /* closing impulse of the slow part */
                const double ws=.5*(H-hf);double ke=0;
                for(int d=0;d<3;d++){const double dv=ws*slow[i][d]/m;ke+=m*dv*(vs[d]+.5*dv);vs[d]+=dv;}
                Ust[i]+=ws*(slow[i][3]+slow[i][4])-ke;Wst[i]+=ws*slow[i][5];defect+=ws*(slow[i][3]+slow[i][4]);
            }
            if(k<N){
                pend[i]=.5*hf*fv;
                for(int d=0;d<3;d++){const double dv=.5*hf*rk[i].force[d]/m;pend[i]-=m*dv*(vs[d]+.5*dv);vh[i][d]=vs[d]+dv;ah[i][d]=rk[i].force[d]/m;}
            }else for(int d=0;d<3;d++)vh[i][d]=vs[d];
        }
    }
    if(ok&&patch){
        /* remainders: energy identity (two time weights) as heat, momentum as a uniform velocity change with its
         * kinetic energy from their heat, both to the held cells of the patch by mass */
        long double mg=0,dp[3]={dpin[0],dpin[1],dpin[2]};
        /* The energy remainder is shared in proportion to the THERMAL ENERGY of the recipients (one common factor), not
         * their mass: next to a strong shock the held cells differ by many orders of magnitude in energy, and the exchange
         * that the two quadratures disagree about belongs to the cells that carry it; a cold cell cannot be driven to a
         * negative energy by its neighbours' share. The momentum remainder stays a uniform velocity change (by mass). */
        long double uh=0;
        for(int q=0;q<P->nt;q++)if(held[P->cell[q]]){mg+=b[P->cell[q]].m;uh+=Ust[P->cell[q]];}
        if(mg>0&&uh>0&&defect<uh){
            {const double fe=(double)(1-defect/uh);for(int q=0;q<P->nt;q++){const int i=P->cell[q];if(held[i])Ust[i]*=fe;}}
            for(int q=0;q<P->nm;q++){const int i=P->cell[q];if(!held[i])for(int d=0;d<3;d++)dp[d]+=(long double)b[i].m*(vh[i][d]-b[i].v[d]);}
            const double dv[3]={(double)(-dp[0]/mg),(double)(-dp[1]/mg),(double)(-dp[2]/mg)};
            for(int q=0;q<P->nt;q++){const int i=P->cell[q];if(!held[i])continue;
                Ust[i]-=b[i].m*(v3_dot(vh[i],dv)+.5*v3_dot(dv,dv));for(int d=0;d<3;d++)vh[i][d]+=dv[d];}
        }else ok=0;
        static long pc=0;
        if(ok&&pc++%50==0){long double ug=0;for(int q=0;q<P->nt;q++)if(held[P->cell[q]])ug+=b[P->cell[q]].U;
            fprintf(stderr,"[BLOCK_REGION3] t=%.9g H=%.6g ticks %d | cells ticked %d, evaluated %d, slots %d of %d | macro step = top/2^%d, estimated work %.3f | identity remainder %.3e = %.3e of the guard thermal energy, momentum remainder %.2e %.2e %.2e\n",
                s->time+H,H,N,P->nin,P->nm,P->nt,n,seljump,selcost,(double)defect,ug>0?(double)(defect/ug):0,(double)dp[0],(double)dp[1],(double)dp[2]);
            if(getenv("LAG3D_PATCH_TIMING")){
                fprintf(stderr,"[PATCH_TIMING] since the last line: choice + build %.3f s | patch: %.0f evaluations, geometry %.3f s, rates %.3f s | whole: %.0f evaluations, geometry %.3f s, rates %.3f s\n",
                    v3_tm[0],v3_tm[5],v3_tm[1],v3_tm[2],v3_tm[6],v3_tm[3],v3_tm[4]);
                memset(v3_tm,0,sizeof(v3_tm));}}
    }
    for(int i=0;i<n&&ok;i++){
        out[i]=cur[i];out[i].W=Wst[i];out[i].U=Ust[i];
        for(int d=0;d<3;d++)out[i].v[d]=vh[i][d];
        if(!(out[i].U>0)||!isfinite(out[i].U)||!isfinite(out[i].W)||!isfinite(out[i].v[0])||!isfinite(out[i].v[1])||!isfinite(out[i].v[2]))ok=0;
    }
    #undef V3HELD
    free(Ust);free(Wst);free(eprev);free(wfresh);free(pend);free(vh);free(ah);free(held);free(slow);
    if(ok)*Hout=H;
    return ok;
}
static long double v3_energy(const GfsVarPressureState*u,int n){
    long double en=0;for(int i=0;i<n;i++)en+=u[i].U+.5L*u[i].m*v3_dot(u[i].v,u[i].v);return en;
}
#include "gfs_variational3d_checkpoint.inc"
#include "gfs_variational3d_energy_audit.inc"
/* ADOPTED CONFIGURATION AS THE DEFAULT (user decision 2026-11-30: local ticks + metric split, on top of the unified
 * rules of 2026-11-29). A switch that the environment does not set takes the adopted value, so the program without
 * any of these variables runs the adopted algorithm in three dimensions. A variable that is set wins: an earlier configuration is
 * reproduced by setting its switches explicitly (for example GFS_VAR_BLOCK_REGION=0, GFS_VAR_METRIC_SPLIT=0,
 * GFS_VAR_BLOCK_KDK=0). GFS_VAR_ARCHIVED_DEFAULTS=1 installs nothing (the archived behaviour of unset switches).
 * The same three new switches and values in the 1D, 2D and 3D codes. Since 2026-12-03 (user: adopted) the head-on
 * repulsion GFS_VAR_AV_SQUEEZE=2 is part of the default in the three codes, and so is the vertex-ball candidate search
 * of the cell construction in 2D and 3D (with the distance-resolved weight bound in 3D); the search does not change
 * the cells beyond round-off. */
static void gfs_var_adopted_defaults(void){
 static int done=0;if(done)return;done=1;
 const char*a=getenv("GFS_VAR_ARCHIVED_DEFAULTS");if(a&&!strcmp(a,"1"))return;
 static const char*kv[][2]={
  {"LAG3D_VAR_EXTENSIVE_ENERGY","1"},{"LAG3D_VAR_REUSE_ENDPOINT","1"},{"LAG3D_EARLY_PLANES","1"},
  {"LAG3D_MEASURED_ACOUSTIC_RETRY","1"},{"LAG3D_PREDICT_ACOUSTIC_STAGE","1"},{"LAG_VAR_GRAPH_PCG","1"},
  {"LAG3D_CONTACT_PCG","1"},{"LAG_VAR_GRAPH_AMG","1"},{"LAG3D_VAR_AV_SYMMETRIC","1"},
  {"LAG3D_VAR_FACE_BOUND_HESSIAN","1"},{"LAG3D_VAR_AV_BOUND_IMPEDANCE","1"},{"LAG3D_CONTACT_DISCRETE","1"},
  {"LAG3D_VAR_PARALLEL_PREPARE","1"},{"LAG3D_SUPPORT_SAME_DT","1"},{"GFS_VAR_AV_FIT","1"},
  {"GFS_VAR_AV_IMPEDANCE_SPLIT","1"},{"GFS_VAR_AV_NATIVE_FLOOR","0"},{"GFS_VAR_AV_PAIR_SIGNAL","1"},
  {"GFS_VAR_AV_STRAIN_SWITCH","0"},{"GFS_VAR_BOUND_COUPLED","1"},{"GFS_VAR_OWNERSHIP_SCALE","1e9"},
  {"GFS_VAR_PAIR_BLOCK","1"},{"GFS_VAR_VOLUME_MATCH","2"},{"GFS_VAR_WALL_APPROACH","0"},
  {"GFS_VAR_WEIGHT_LOCAL","8"},{"GFS_VAR_WEIGHT_PAIR_IMPEDANCE","1"},
  {"GFS_VAR_METRIC_SPLIT","2"},{"GFS_VAR_BLOCK_KDK","6"},{"GFS_VAR_BLOCK_REGION","3"},{"GFS_VAR_BLOCK_REJECT","1"},{"GFS_VAR_KIN_GEOM","1"},{"GFS_VAR_HEAT_EXACT","1"},
  {"GFS_VAR_AV_SQUEEZE","2"},{"LAG3D_TESS_BALL","1"},{"LAG3D_TESS_LOCALW","1"}};
 for(size_t q=0;q<sizeof(kv)/sizeof(kv[0]);q++)setenv(kv[q][0],kv[q][1],0);
}
static int v3_run(g3sim*s,const lag3d_header*header){
    gfs_var_adopted_defaults();
    if(s->gravity||s->pm_on||s->acc_on||s->n>INT_MAX||s->kappa!=0||s->time!=0||
       !(s->dumpdt>0&&s->courant>0)||s->bc[0]||s->bc[1]||s->bc[2])return 2;
    int checkpoint=g3_env_on("LAG3D_CHECKPOINT");
    if((!checkpoint && access("variational.chk",F_OK)==0) || g3_env_on("LAG3D_GPU_WEIGHT") || access("material.chk",F_OK)==0){
        fprintf(stderr,"[var3d] incompatible checkpoint or device selection for the CPU variational operator\n");return 2;
    }
    /* Reuse the strict unjittered weighted native geometry for both models. */
    s->material=1;
    s->early_planes=g3_env_on("LAG3D_EARLY_PLANES");
    int n=s->n;Var3 b={0};
    b.profile=g3_env_on("LAG_VAR_GRAPH_PROFILE");
    b.extensive_energy=g3_env_on("LAG3D_VAR_EXTENSIVE_ENERGY");
    if(!b.extensive_energy || g3_env_on("LAG3D_ENERGY_AUDIT"))return 2;
    GfsVarPressureWorkspace*w=&b.w;
    s->material_radius=g3_alloc(n*sizeof(double));w->c=(Var3Config){.n=n,.gamma=s->gamma};memcpy(w->c.L,s->L,sizeof(w->c.L));
    w->cap=g3_alloc(n*sizeof(double));w->row=g3_alloc((n+1)*sizeof(int));w->near_row=g3_alloc((n+1)*sizeof(int));
    w->mesh.geometry=g3_alloc(n*sizeof(*w->mesh.geometry));b.shape=g3_alloc(n*sizeof(*b.shape));b.dual=g3_alloc(n*sizeof(*b.dual));
    b.cell_bound=g3_alloc(n*sizeof(double));b.cell_sig=g3_alloc(n*sizeof(double));
    b.kin_last=g3_alloc(n*sizeof(double));b.y_last=g3_alloc(n*sizeof(double));b.ys_last=g3_alloc(n*sizeof(double));
    GfsVarPressureState*u=g3_alloc(n*sizeof(*u)),*a=g3_alloc(n*sizeof(*u)),*next=g3_alloc(n*sizeof(*u));
    Var3Rate*r=g3_alloc(n*sizeof(*r));
    if(g3_env_on("LAG3D_VAR_REUSE_ENDPOINT")){
        b.endpoint.rates=g3_alloc(n*sizeof(*r));
        b.endpoint.dual=g3_alloc(n*sizeof(*b.dual));
        b.endpoint.volume_work=g3_alloc(n*sizeof(*b.endpoint.volume_work));
    }
    const int audit=g3_env_on("LAG3D_ENERGY_AUDIT");
    Var3Rate *stage_rates=audit?g3_alloc(2*(size_t)n*sizeof(*r)):NULL;
    double audit_ceiling=INFINITY;
    if(audit && getenv("LAG3D_AUDIT_DT")){
        char *tail=NULL;
        audit_ceiling=strtod(getenv("LAG3D_AUDIT_DT"),&tail);
        if(*tail || !(audit_ceiling>0 && isfinite(audit_ceiling)))return 2;
    }
    for(int i=0;i<n;i++){
        u[i].m=s->m[i];u[i].x[0]=s->x[i];u[i].x[1]=s->y[i];u[i].x[2]=s->z[i];
        u[i].v[0]=s->vx[i];u[i].v[1]=s->vy[i];u[i].v[2]=s->vz[i];
    }
    Var3Checkpoint meta={UINT64_C(0x5641523343484b01),(uint64_t)n,0,0,0,0,0,0};
    /* The terminal time may be extended. Other controls and initial data remain authenticated. */
    if(b.extensive_energy)meta.magic=UINT64_C(0x5641523343484b03);
    const int predict_acoustic=g3_env_on("LAG3D_PREDICT_ACOUSTIC_STAGE");
    double acoustic_slope=0;
    if(predict_acoustic)meta.magic|=V3_SAVED_CFL_SLOPE;
    if(checkpoint)meta.initial_hash=m3_initial_hash(s,0.0);
    if(g3_env_on("LAG3D_VAR_CENTERED_WORK")){
        if(!g3_env_on("LAG3D_VAR_FIXED_WEIGHT")||!b.extensive_energy){fprintf(stderr,"[var3d] LAG3D_VAR_CENTERED_WORK needs LAG3D_VAR_FIXED_WEIGHT=1 and LAG3D_VAR_EXTENSIVE_ENERGY=1\n");return 2;}
        v3_centered=&b;printf("[var3d] LAG3D_VAR_CENTERED_WORK=1: thermal work on the time-centred velocity\n");
    }
    if(!v3_geometry(s,&b,u,1))return 4;
    int snap=0;double output=fmin(s->tend,s->dumpdt),last=0;
    long double e0=v3_energy(u,n);
    int restored=checkpoint?v3_restore(s,&b,u,&meta,&acoustic_slope):0;
    if(restored<0){fprintf(stderr,"[var3d] checkpoint integrity, IC/settings or restored cell volume failed\n");return 8;}
    if(restored){
        s->time=meta.time;s->step=meta.step;snap=(int)meta.snapshot;last=meta.previous_dt;
        output=m3_following_output(s->time,s->dumpdt,s->tend);
        printf("[var3d] restored step=%ld t=%.17g\n",s->step,s->time);
    }else if(g3_write_snap(s,snap++,header))return 7;
    const long first_step=s->step;
    const int measured_retry=g3_env_on("LAG3D_MEASURED_ACOUSTIC_RETRY");
    const int support_same_dt=g3_env_on("LAG3D_SUPPORT_SAME_DT");
    long chunk_steps=getenv("LAG3D_CHUNK_STEPS")?atol(getenv("LAG3D_CHUNK_STEPS")):0;
    double chunk_seconds=getenv("LAG3D_CHUNK_SECONDS")?atof(getenv("LAG3D_CHUNK_SECONDS")):0;
    double started=m3_wall(),saved_at=started;
    printf("[var3d] LAGEUNHA_3D_DYNAMIC_VARIATIONAL_V1 shared-face variational midpoint n=%d cap=dij*nearest CFL=%g\n",n,s->courant);fflush(stdout);
    if(b.extensive_energy)printf("[var3d] integrate fixed-mass momentum and extensive energy\n");
    double endpoint_bound=0,endpoint_defect=0;int endpoint_active=0;
    if(!v3_rhs(s,&b,u,r,0,&endpoint_bound,&endpoint_defect,&endpoint_active))return 5;
    while(s->time<s->tend && s->step<s->maxsteps){
        double step_begin=m3_wall(),h=fmin(output-s->time,s->material_dt_max),bound=0,defect=0,worst=0;
        int active=0;
        if(last>0)h=fmin(h,2*last);
        h=fmin(h,endpoint_bound);
        /* Same shrinking-bound predictor used by the 3D dynamic Riemann driver. */
        if(predict_acoustic && acoustic_slope<0)h=fmin(h,endpoint_bound/(1-acoustic_slope));
        if(audit)h=fmin(h,audit_ceiling);
        long start_geometries=b.geometries;
        double start_geom_seconds=b.geometry_seconds,start_linear_seconds=w->linear_seconds;
        int accepted=0,retry,base_cfl_retries=0,stage_cfl_retries=0,directed=0;
        int halvings=0;const double proposed_bound=endpoint_bound;
        int same_dt_repeats=0;
        const int kdk=v3_block_levels();
        static Var3Rate*kr0=NULL;
        if(kdk>=0){
            if(!kr0)kr0=g3_alloc(n*sizeof(*kr0));
            memcpy(kr0,r,n*sizeof(*r));      /* rates of the committed state (closing evaluation of the last step) */
            const double cap=fmin(output-s->time,s->material_dt_max);
            for(retry=0;retry<20;retry++){
                double H=0;
                if(retry&&!(v3_geometry(s,&b,u,0)&&v3_rhs(s,&b,u,kr0,0,&bound,&defect,&active)))return 4;
                w->blend_base=NULL;
                static int cont=-1;
                if(cont<0){const char*e=getenv("GFS_VAR_BLOCK_CONTINUE");cont=!(e&&!strcmp(e,"0"));}
                double tick_bound=0;
                const int opened=v3_lazy&&retry==0;v3_lazy=0;
                /* GFS_VAR_BLOCK_REJECT=1 (same rule as 2D and 1D; switch, not the default): a macro step in which a cell
                 * used more than half of its linear stability limit is repeated with half the steps */
                static int v3_rej=-1;if(v3_rej<0){const char*e=getenv("GFS_VAR_BLOCK_REJECT");v3_rej=e&&!strcmp(e,"1");}
                int v3_ok=v3_kdk(s,&b,u,kr0,ldexp(endpoint_bound,-retry),cap,kdk,a,r,next,&H,&worst,opened,&tick_bound);
                if(v3_ok&&v3_rej&&retry<9&&v3_step_worst>1/(2*s->courant)){
                    static long nrej=0;if(nrej++<20||nrej%100==0)fprintf(stderr,"[BLOCK_REJECT] t=%.9g H=%.6g step/bound %.3f (rejected macro steps so far %ld)\n",s->time,H,v3_step_worst,nrej);
                    v3_ok=0;}
                if(v3_ok){
                    /* closing evaluation of the corrected state only at an output time (or with checkpoints) */
                    /* ... and not after a step that used more than half of the linear stability limit of a bound
                     * measured at one of its ticks, (tick)/(bound) > 1/(2 Courant) (as in 2D) */
                    if(cont&&H<(output-s->time)*(1-1e-12)&&v3_step_worst<=1/(2*s->courant)){endpoint_bound=tick_bound;v3_lazy=1;h=H;accepted=1;break;}
                    if(v3_geometry(s,&b,next,0)&&v3_rhs(s,&b,next,r,0,&endpoint_bound,&endpoint_defect,&endpoint_active)){
                        h=H;worst=fmax(worst,endpoint_defect);accepted=1;break;}
                }
                ++halvings;
            }
        }else
        for(retry=0;retry<20;retry++){
            const int cuts_before=w->cut_count;
            if(retry&&!v3_geometry(s,&b,u,0))return 4;
            w->blend_base=NULL;
            if(!v3_rhs(s,&b,u,r,.5*h,&bound,&defect,&active)){h*=.5;++halvings;continue;}
            worst=fmax(worst,defect);
            if(h>bound*(1+1e-12)){++base_cfl_retries;h=bound;continue;}
            const double base_bound=bound;
            if(audit)memcpy(stage_rates,r,n*sizeof(*r));
            w->blend_base=u;
            if(v3_step(s,u,u,r,.5*h,b.extensive_energy,a)&&v3_geometry(s,&b,a,0)&&v3_rhs(s,&b,a,r,h,&bound,&defect,&active)){
                worst=fmax(worst,defect);
                if(audit)memcpy(stage_rates+n,r,n*sizeof(*r));
                /* LAG3D_NO_CFL_RETRY=1 (same rule as 2D GFS_VAR_NO_CFL_RETRY): a step chosen from the bound
                 * of its start state is not repeated when the half-step bound is smaller; the largest
                 * ratio is reported. Real failures still halve the step. */
                static int no_cfl_retry=-1;static double worst_ratio=1;static long exceeded=0;
                if(no_cfl_retry<0)no_cfl_retry=g3_env_on("LAG3D_NO_CFL_RETRY");
                if(no_cfl_retry&&h>bound*(1+1e-12)){
                    ++exceeded;
                    if(h/bound>worst_ratio){worst_ratio=h/bound;fprintf(stderr,"[var3d] stage bound exceeded: h/bound=%.4g (count %ld)\n",worst_ratio,exceeded);}
                }
                if(!no_cfl_retry&&h>bound*(1+1e-12)){
                    ++stage_cfl_retries;
                    /* The provisional state supplies the actual CFL bound for the first retry.
                     * Both SSPRK2 stages and the endpoint are checked again at the new time step. */
                    if(measured_retry && !directed && isfinite(bound) && bound>0){
                        h=bound;directed=1;continue;
                    }
                }else if((w->blend_base=NULL,v3_step(s,u,a,r,h,b.extensive_energy,next))&&v3_geometry(s,&b,next,0)&&
                   v3_rhs(s,&b,next,r,0,&endpoint_bound,&endpoint_defect,&endpoint_active)){
                    if(predict_acoustic){
                        double slope=(bound-base_bound)/h;
                        acoustic_slope=isfinite(slope)?slope:0;
                    }
                    worst=fmax(worst,endpoint_defect);accepted=1;break;
                }
            }
            /* LAG3D_SUPPORT_SAME_DT=1: a trial that failed while registering new support cuts
             * (support3d.h: lazily generated ownership constraints, kept for the rest of the run)
             * is repeated at the same h with the completed constraint set, as the 2D forward
             * support prediction does before its solve. Halve only when no cut was added. */
            if(support_same_dt && w->cut_count>cuts_before && same_dt_repeats<3){++same_dt_repeats;continue;}
            same_dt_repeats=0;
            h*=.5;++halvings;
        }
        /* Controlled stop on a collapsed step (safeguard, no physics; LAG3D_MIN_DT_RATIO, default 1e-4,
         * LAG3D_MIN_DT_STEPS, default 8): a step that had to be halved and still ends below that ratio of
         * the stability bound of its own start state is not limited by stability but by a state the update
         * cannot leave (empty or cold cell, coincident generators). After that many such steps in a row
         * the run is treated like an exhausted trial instead of creeping on with ever smaller steps. */
        {static double ratio=-1;static int need=-1;static int collapsed=0;
         if(ratio<0){const char*e=getenv("LAG3D_MIN_DT_RATIO");ratio=e?atof(e):1e-4;e=getenv("LAG3D_MIN_DT_STEPS");need=e?atoi(e):8;}
         if(accepted&&halvings>0&&h<ratio*proposed_bound)collapsed++;else if(accepted)collapsed=0;
         if(collapsed>=need){fprintf(stderr,"[var3d] step collapse: %d consecutive halved steps below %.3g of the stability bound (h=%.9g, bound=%.9g)\n",collapsed,ratio,h,proposed_bound);accepted=0;}}
        if(!accepted||s->time+h==s->time){
            /* Trial stages live in a/next. Only u represents the committed state. */
            if(checkpoint && s->step>0 && !v3_lazy){
                meta.step=s->step;meta.time=s->time;meta.snapshot=snap;meta.previous_dt=last;
                if(!v3_save_checkpoint(meta,u,acoustic_slope))return 8;
            }
            /* Diagnostic of the committed state at a controlled stop (no physics): which cell is closest
             * to an empty or cold state and how far the weights are from containment. */
            {int iv=0,iu=0;double wr=0;
             for(int i=0;i<n;i++){if(u[i].V<u[iv].V)iv=i;if(u[i].U<u[iu].U)iu=i;
                const GfsFvGeometry*g=w->mesh.geometry+i;
                for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;wr=fmax(wr,fabs(s->w2[i]-s->w2[f->j])/(f->distance*f->distance));}}
             fprintf(stderr,"[var3d] trial exhausted at t=%.17g step=%ld after %d retries, last h=%.9g: min V=%.6g (cell %d at %.6g %.6g %.6g), min U=%.6g (cell %d), max |dW|/d^2=%.4g; checkpoint %s\n",
                s->time,s->step,retry,h,u[iv].V,iv,u[iv].x[0],u[iv].x[1],u[iv].x[2],u[iu].U,iu,wr,checkpoint&&s->step>0?"written (variational.chk)":"not written (step 0 or checkpoints off)");}
            return 6;
        }
        if(audit)v3_energy_audit(s,u,a,next,stage_rates,stage_rates+n,h,e0);
        GfsVarPressureState*tmp=u;u=next;next=tmp;s->time+=h;s->step++;last=h;
        double eta=0,wmax=0;for(int i=0;i<n;i++){eta=fmax(eta,u[i].fraction);wmax=fmax(wmax,s->w2[i]);}
        printf("[var3d] step=%ld t=%.17g dt=%.9g retries=%d dE/E0=%.8Lg raw_W_max=%.9g W_max=%.9g active=%d work_defect=%.4g step_s=%.4g geometry=%ld base_cfl_retry=%d stage_cfl_retry=%d measured_retry=%d\n",s->step,s->time,h,retry,(v3_energy(u,n)-e0)/e0,eta,wmax,active,worst,m3_wall()-step_begin,b.geometries-start_geometries,base_cfl_retries,stage_cfl_retries,directed);
        fflush(stdout);
        if(b.profile)printf("[var3d costs] step=%ld geometry_s=%.9g linear_s=%.9g\n",s->step,b.geometry_seconds-start_geom_seconds,w->linear_seconds-start_linear_seconds);
        int wrote_output=s->time>=output;
        if(wrote_output){
            if(g3_write_snap(s,snap++,header))return 7;
            output=m3_following_output(s->time,s->dumpdt,s->tend);
        }
        if(checkpoint){
            double now=m3_wall();
            int stop=(chunk_steps>0 && s->step-first_step>=chunk_steps) ||
                     (chunk_seconds>0 && now-started>=chunk_seconds);
            /* with continuous ticks a checkpoint is written only at states that have their closing evaluation
             * (outputs), or after one made for a requested stop, so the trajectory does not depend on wall time */
            if((stop || s->step==s->maxsteps) && v3_lazy){
                if(!(v3_geometry(s,&b,u,0)&&v3_rhs(s,&b,u,r,0,&endpoint_bound,&endpoint_defect,&endpoint_active)))return 4;
                v3_lazy=0;
            }
            if(!v3_lazy && (wrote_output || stop || s->step==1 || now-saved_at>=600 || s->step==s->maxsteps)){
                meta.step=s->step;meta.time=s->time;meta.snapshot=snap;meta.previous_dt=h;
                if(!v3_save_checkpoint(meta,u,acoustic_slope))return 8;
                saved_at=now;
                if(stop && s->time<s->tend){
                    printf("[var3d] checkpoint for continuation step=%ld t=%.17g\n",s->step,s->time);
                    return 75;
                }
            }
        }
    }
    int result=s->time==s->tend?0:6;
    if(b.endpoint.rates)printf("[var3d endpoint] reused=%ld steps=%ld\n",b.endpoint.hits,s->step-first_step);
    shared_free(&b.endpoint.graph);
    free(b.endpoint.rates);free(b.endpoint.dual);free(b.endpoint.volume_work);
    contact_cache_destroy(w->contact_cache);free(w->ordering);free(w->support_cuts);
    shared_history_free(w->face_history);free(b.shape);free(b.dual);free(b.faces);free(w->near);
    free(w->mesh.geometry);free(w->cap);free(w->row);free(w->near_row);free(u);free(a);free(next);free(r);free(stage_rates);
    return result;
}
