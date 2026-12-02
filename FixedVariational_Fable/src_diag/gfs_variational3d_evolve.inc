static double v3_omega_max=0;
static double dg_pmin=1e300;static int dg_pi=-1,dg_pj=-1;
static double dg_b[4]={1e300,1e300,1e300,1e300};static int dg_i[4],dg_j[4];static double dg_d[4],dg_dv[4],dg_h[4],dg_A[4];
#define DGSET(K,VAL,I,J,D,DV,H,A_) do{double _v=(VAL);if(_v<dg_b[K]){dg_b[K]=_v;dg_i[K]=(I);dg_j[K]=(J);dg_d[K]=(D);dg_dv[K]=(DV);dg_h[K]=(H);dg_A[K]=(A_);}}while(0)

/* Pressure force is the transpose of the same velocity/weight map used for
 * pressure work. Apply the LSQ transpose after the face integrals. */
static int v3_prepare_rates(g3sim*s,Var3*b,GfsVarPressureState*u,Var3Rate*r,double *bound){
    GfsVarPressureWorkspace*w=&b->w;int n=w->c.n;
    memset(b->shape,0,n*sizeof(*b->shape));memset(r,0,n*sizeof(*r));memset(b->dual,0,n*sizeof(*b->dual));
    if(!v3_shapes(b,u)){fprintf(stderr,"[var3d] rank-deficient fit\n");return 0;}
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
    for(int i=0;i<n;i++){
        GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=b->shape+i;double av_bound=0,rot_om2=0,h=cbrt(u[i].V);
        if(hess)rot_om2+=s->gamma*u[i].P/u[i].V*hs_self[i]*hs_S[i]/sqrt(u[i].m);
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;int j=f->j;
            const double A=f->area,d=f->distance,dp=v3_dp(g,f,c);
            double g0=0,mu=0;
            /* Assemble both pressure traces on ONE oriented face. This is the
             * same transpose as two directed loads, with the common pressure
             * cancelled before multiplication, including at a density contact. */
            if(j>i){
                {static int pi=-2,pj=-2;if(pi==-2){const char*e=getenv("LAG3D_DIAG_PAIR");pi=pj=-1;if(e)sscanf(e,"%d,%d",&pi,&pj);}
                 const double hh=.5*(h+cbrt(u[j].V));if(d/hh<dg_pmin){dg_pmin=d/hh;dg_pi=i;dg_pj=j;}
                 if((i==pi&&j==pj)||(i==pj&&j==pi)){double nn[3],mid[3],lt[3],ln=0,vt=0,vn=0;
                    for(int a=0;a<3;a++){nn[a]=(f->r[a])/d;}
                    /* f->r is the neighbour generator offset (periodic image) relative to x_i */
                    double cn=0;for(int a=0;a<3;a++){mid[a]=.5*f->r[a];cn+=(f->centroid[a]-mid[a])*nn[a];}
                    for(int a=0;a<3;a++){lt[a]=f->centroid[a]-mid[a]-cn*nn[a];ln+=lt[a]*lt[a];}ln=sqrt(ln);
                    for(int a=0;a<3;a++){double dv=u[j].v[a]-u[i].v[a];vn+=dv*nn[a];if(ln>0)vt+=dv*lt[a]/ln;}
                    const double V=.5*(u[i].V+u[j].V),cs=.5*(s->cs[i]+s->cs[j]),om=2*cs*A*ln/(V*d);
                    fprintf(stderr,"[PAIRTRK] t=%.9g d/h=%.5g A/h2=%.4g lt/h=%.4g vrel_t=%.5g vrel_n=%.5g dP=%.4g omega=%.5g rotorKE=%.4g\n",s->time,d/hh,A/(hh*hh),ln/hh,vt,vn,u[i].P-u[j].P,om,.25*u[i].m*vt*vt);}}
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
                r[i].force[a]-=A*dp*nt;
                g0+=(f->r[a]-z)*(u[j].v[a]-u[i].v[a])/d;mu+=(u[j].v[a]-u[i].v[a])*nt;
            }
            r[i].Vdot+=A*g0;c->cov_work+=A*dp*g0;
            double comp=fmax(0.,-mu),av=v3_viscosity(s,b,u,i,f,comp);
            if(v3_av_symmetric()&&mu>0){
                const double q=v3_viscosity_open(s,b,u,i,f,mu);
                for(int a=0;a<3;a++)r[i].force[a]+=q*A*f->normal[a];
                r[i].heat+=.5*q*A*mu;
            }
            for(int a=0;a<3;a++)r[i].force[a]-=av*A*f->normal[a];
            r[i].heat+=.5*av*A*comp;
            double scale=.5*(h+cbrt(u[j].V))/d,cs=.5*(s->cs[i]+s->cs[j]);
            /* LAG3D_VAR_AV_BOUND_IMPEDANCE=1: the (h/d) factor belongs to the 1D/2D pair law
             * q=rho(c+2mu)mu with mu=(h/d)*closing (gfs_variational_pair_pressure). v3_viscosity is
             * the impedance law q=delta*Zi*Zj/(Zi+Zj) with no 1/d, so its derivative bound is the
             * scale=1 branch. Measured M^-1 dF/dv stays well inside this bound (runs/debug_avjac). */
            {static int imp=-1;if(imp<0){const char*e=getenv("LAG3D_VAR_AV_BOUND_IMPEDANCE");imp=e&&!strcmp(e,"1");}
             if(imp)scale=fmin(scale,1.);}
            av_bound+=.5*(s->den[i]+s->den[j])*A*fmax(cs+4*comp,scale*(cs+4*scale*comp))*
                      (1/u[i].m+1/sqrt(u[i].m*u[j].m));
            {static int rot=-1;if(rot<0){const char*e=getenv("LAG3D_VAR_FACE_BOUND_ROTATION");rot=e&&!strcmp(e,"1");}
             if(hess){
                double cn=0,dvn=0,dpj=0;
                for(int a=0;a<3;a++){cn+=f->centroid[a]*f->centroid[a];double q=u[j].v[a]-u[i].v[a];dvn+=q*q;
                    dpj+=b->shape[j].gradp[a]*(f->centroid[a]-f->r[a]-w->mesh.geometry[j].centroid[a]);}
                rot_om2+=s->gamma*u[j].P/u[j].V*f->area*sqrt(cn)/d*hs_S[j]/sqrt(u[i].m);
                rot_om2+=(fabs(u[i].P+dp-u[j].P-dpj)+av)*A/d*(1/u[i].m+1/sqrt(u[i].m*u[j].m));
                {static int dc=-2;if(dc==-2){const char*e=getenv("LAG3D_DIAG_CELL");dc=e?atoi(e):-1;}
                 if(i==dc)fprintf(stderr,"[ROW] i=%d j=%d d/h=%.4g A/h2=%.4g |c|/h=%.4g nb=%.4g curv=%.4g (dP=%.4g av=%.4g) Sj=%.4g hself_j=%.4g mj/mi=%.4g Vj/Vi=%.4g\n",i,j,d/h,A/(h*h),sqrt(cn)/h,
                   s->gamma*u[j].P/u[j].V*f->area*sqrt(cn)/d*hs_S[j]/sqrt(u[i].m),(fabs(u[i].P+dp-u[j].P-dpj)+av)*A/d*(1/u[i].m+1/sqrt(u[i].m*u[j].m)),u[i].P+dp-u[j].P-dpj,av,hs_S[j],hs_self[j],u[j].m/u[i].m,u[j].V/u[i].V);}
                const double hb=.5*(h+cbrt(u[j].V));
                *bound=fmin(*bound,s->courant*hb/(2*cs+4*comp));DGSET(0,s->courant*hb/(2*cs+4*comp),i,j,d,comp,h,A);
                /* face turning rate |dv|/d: generators may not pass or turn a face within a step */
                if(dvn>0){*bound=fmin(*bound,s->courant*d/sqrt(dvn));DGSET(1,s->courant*d/sqrt(dvn),i,j,d,sqrt(dvn),h,A);}
             }else
             if(!rot)*bound=fmin(*bound,s->courant*d/(2*cs+4*comp+fabs(mu)));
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
                *bound=fmin(*bound,s->courant*hb/(2*cs+4*comp));
                if(mu<0)*bound=fmin(*bound,s->courant*d/(-mu));
             }}
        }
        {static int dc=-2;if(dc==-2){const char*e=getenv("LAG3D_DIAG_CELL");dc=e?atoi(e):-1;}
         if(i==dc)fprintf(stderr,"[ROW] i=%d total=%.4g self=%.4g hself=%.4g S=%.4g faces=%d m=%.4g V/h3=%.4g\n",i,rot_om2,s->gamma*u[i].P/u[i].V*hs_self[i]*hs_S[i]/sqrt(u[i].m),hs_self[i],hs_S[i],g->faces,u[i].m,u[i].V/(h*h*h));}
        if(rot_om2>0){double om=sqrt(rot_om2);*bound=fmin(*bound,2*s->courant/om);DGSET(2,2*s->courant/om,i,-1,0,om,h,0);if(om>v3_omega_max)v3_omega_max=om;}
        if(av_bound>0){*bound=fmin(*bound,1/av_bound);DGSET(3,1/av_bound,i,-1,0,av_bound,h,0);}
    }
    if(getenv("LAG3D_VAR_BOUND_AUDIT")){fprintf(stderr,"[FACEBOUND] max omega_f=%.6g 2/omega=%.6g\n",v3_omega_max,2/v3_omega_max);
        const char*nm[4]={"acoustic","kinematic","hessian","av"};
        for(int K=0;K<4;K++){int I=dg_i[K];fprintf(stderr,"[DIAG] %s bound=%.4g i=%d j=%d d=%.4g d/h=%.4g dv_or_om=%.4g A/h2=%.4g x=(%.4f %.4f %.4f) rho=%.4g P=%.4g\n",nm[K],dg_b[K],I,dg_j[K],dg_d[K],dg_d[K]/dg_h[K],dg_dv[K],dg_A[K]/(dg_h[K]*dg_h[K]),u[I].x[0],u[I].x[1],u[I].x[2],u[I].m/u[I].V,u[I].P);dg_b[K]=1e300;}}
    if(getenv("LAG3D_DIAG_PAIRMIN"))fprintf(stderr,"[PAIRMIN] t=%.9g min_d/h=%.5g i=%d j=%d\n",s->time,dg_pmin,dg_pi,dg_pj);
    dg_pmin=1e300;
    v3_omega_max=0;
    return 1;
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
        if(!v3_prepare_rates(s,b,u,r,bound))goto done;
        if(!shared_make(w,u,b->shape,&graph)){fprintf(stderr,"[var3d] graph assembly failed\n");goto done;}
        if(saved->rates && horizon==0){
            memcpy(saved->rates,r,n*sizeof(*r));
            memcpy(saved->dual,b->dual,n*sizeof(*b->dual));
            for(int i=0;i<n;i++)saved->volume_work[i]=b->shape[i].cov_work;
            saved->bound=*bound;
        }
    }
    if(!shared_constrained(w,&graph,&audit,&factors)){fprintf(stderr,"[var3d] active set failed h=%.9g factors=%d\n",horizon,factors);goto done;}
    double *heat=calloc(n,sizeof(*heat));
    if(!heat)goto done;
    int contact=contact_average(w,u,b->shape,&graph,&audit,heat,&factors);
    if(contact<0){free(heat);goto done;}
    for(int i=0;i<n;i++){
        r[i].heat+=heat[i];
        for(int a=0;a<3;a++)r[i].force[a]+=b->shape[i].contact_force[a];
    }
    free(heat);
    *active=audit.active;
    for(int k=0;k<graph.nf;k++){
        SharedEdge e=graph.edge[k];int i=e.i,j=e.j;const GfsFvNativeFace*f=e.f;
        double z=.5*(graph.rate[i]-graph.rate[j]-(graph.kin[i]-graph.kin[j]))/f->distance;
        double force=f->area*(e.left_z+e.right_z)*z;
        if(!contact){r[i].heat+=f->area*e.left_z*z*z;r[j].heat+=f->area*e.right_z*z*z;}
        for(int a=0;a<3;a++){
            r[i].force[a]+=force*(.5*f->normal[a]-f->centroid[a]/f->distance);
            r[j].force[a]+=force*(.5*f->normal[a]-(f->r[a]-f->centroid[a])/f->distance);
            for(int d=0;d<3;d++){
                double v=.5*force*f->normal[a];
                b->dual[i][a][d]+=v*f->centroid[d];b->dual[j][a][d]+=v*(f->centroid[d]-f->r[d]);
            }
        }
    }
    double residual=0,row_scale=0,gap=0;
    shared_L(&graph,graph.rate,graph.sol);
    for(int i=0;i<n;i++){
        GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=b->shape+i;
        double lambda=graph.lambda[i];r[i].etadot=graph.rate[i];
        residual=fmax(residual,fabs(graph.drive[i]-lambda-graph.sol[i]));
        row_scale=fmax(row_scale,fabs(graph.drive[i])+fabs(lambda)+graph.diag[i]*fabs(graph.rate[i]));
        gap=fmax(gap,fmax(graph.lower[i]-graph.rate[i],graph.rate[i]-graph.upper[i]));
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;int j=f->j;
            double wt=f->area/(f->distance*f->distance),t[3];
            for(int a=0;a<3;a++)t[a]=wt*v3_dot(c->inv[a],f->r);
            for(int a=0;a<3;a++){
                double adj=v3_dot(b->dual[i][a],t);r[i].force[a]-=adj;r[j].force[a]+=adj;
            }
            double flow=.5*f->area/f->distance*(graph.rate[i]-graph.rate[j]);
            r[i].Vdot+=flow;c->cov_work+=flow*v3_dp(g,f,c);
        }
        r[i].Kdot=(r[i].heat-c->cov_work)*u[i].K/u[i].U;
        double h=cbrt(u[i].V);
        *bound=fmin(*bound,s->courant*h/(s->cs[i]+h*fabs(r[i].Vdot)/u[i].V));
    }
    if(residual>2e-10*fmax(row_scale,1e-24)||gap>1e-12*fmax(1.,row_scale)){
        fprintf(stderr,"[var3d] graph residual=%g scale=%g gap=%g horizon=%g\n",residual,row_scale,gap,horizon);goto done;
    }
    long double work=0,sum=0;
    for(int i=0;i<n;i++){
        double thermal=-u[i].P*r[i].Vdot+r[i].heat-b->shape[i].cov_work;
        work+=thermal;sum+=fabs(thermal);
        for(int d=0;d<3;d++){double mech=u[i].v[d]*r[i].force[d];work+=mech;sum+=fabs(mech);}
        if(!isfinite(r[i].Kdot)||!(r[i].heat>=0))goto done;
    }
    *defect=(double)(fabsl(work)/fmaxl(sum,1e-25L));
    ok=isfinite(*defect)&&*defect<=2e-9&&*bound>0;
    if(!ok)fprintf(stderr,"[var3d] pressure-work defect=%g bound=%g\n",*defect,*bound);
done:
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
            if(comp>0){double hf=.5*v3_viscosity(s,b,a,i,f,comp)*A*(-mu);heat+=hf;if(hf<0)negf++;}
            else if(v3_av_symmetric()&&mu_stage>0){double hf=.5*v3_viscosity_open(s,b,a,i,f,mu_stage)*A*mu;heat+=hf;if(hf<0)negf++;}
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
static long double v3_energy(const GfsVarPressureState*u,int n){
    long double en=0;for(int i=0;i<n;i++)en+=u[i].U+.5L*u[i].m*v3_dot(u[i].v,u[i].v);return en;
}
#include "gfs_variational3d_checkpoint.inc"
#include "gfs_variational3d_energy_audit.inc"
static int v3_run(g3sim*s,const lag3d_header*header){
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
    {const char*e=getenv("LAG3D_DIAG_COURANT_SCALE");if(e){s->courant*=atof(e);fprintf(stderr,"[var3d] DIAG courant scaled to %g after restore\n",s->courant);}}
    if(restored){
        s->time=meta.time;s->step=meta.step;snap=(int)meta.snapshot;last=meta.previous_dt;
        output=m3_following_output(s->time,s->dumpdt,s->tend);
        printf("[var3d] restored step=%ld t=%.17g\n",s->step,s->time);
    }else if(g3_write_snap(s,snap++,header))return 7;
    const long first_step=s->step;
    const int measured_retry=g3_env_on("LAG3D_MEASURED_ACOUSTIC_RETRY");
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
        for(retry=0;retry<20;retry++){
            if(retry&&!v3_geometry(s,&b,u,0))return 4;
            w->blend_base=NULL;
            if(!v3_rhs(s,&b,u,r,.5*h,&bound,&defect,&active)){h*=.5;continue;}
            worst=fmax(worst,defect);
            if(h>bound*(1+1e-12)){++base_cfl_retries;h=bound;continue;}
            const double base_bound=bound;
            if(audit)memcpy(stage_rates,r,n*sizeof(*r));
            w->blend_base=u;
            if(v3_step(s,u,u,r,.5*h,b.extensive_energy,a)&&v3_geometry(s,&b,a,0)&&v3_rhs(s,&b,a,r,h,&bound,&defect,&active)){
                worst=fmax(worst,defect);
                if(audit)memcpy(stage_rates+n,r,n*sizeof(*r));
                if(h>bound*(1+1e-12)){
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
            h*=.5;
        }
        if(!accepted||s->time+h==s->time){
            /* Trial stages live in a/next. Only u represents the committed state. */
            if(checkpoint && s->step>0){
                meta.step=s->step;meta.time=s->time;meta.snapshot=snap;meta.previous_dt=last;
                if(!v3_save_checkpoint(meta,u,acoustic_slope))return 8;
            }
            fprintf(stderr,"[var3d] trial exhausted at %.17g\n",s->time);return 6;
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
            if(wrote_output || stop || s->step==1 || now-saved_at>=600 || s->step==s->maxsteps){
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
