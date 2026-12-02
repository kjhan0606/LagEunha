static double v3_audit_face=INFINITY,v3_audit_av=INFINITY,v3_audit_face_d,v3_audit_face_h,v3_audit_face_cs,v3_audit_face_comp,v3_audit_face_mu;
static int v3_audit_face_i,v3_audit_face_j,v3_audit_av_i;
static double v3_audit_vol=INFINITY;static int v3_audit_vol_i;
static double (*v3_fp)[3]=NULL,(*v3_fa)[3]=NULL;
/* Pressure force is the transpose of the same velocity/weight map used for
 * pressure work. Apply the LSQ transpose after the face integrals. */
static int v3_prepare_rates(g3sim*s,Var3*b,GfsVarPressureState*u,Var3Rate*r,double *bound){
    GfsVarPressureWorkspace*w=&b->w;int n=w->c.n;
    memset(b->shape,0,n*sizeof(*b->shape));memset(r,0,n*sizeof(*r));memset(b->dual,0,n*sizeof(*b->dual));
    if(!v3_shapes(b,u)){fprintf(stderr,"[var3d] rank-deficient fit\n");return 0;}
    *bound=INFINITY;
    if(getenv("LAG3D_VAR_BOUND_AUDIT")){
        if(!v3_fp){v3_fp=calloc(n,sizeof(*v3_fp));v3_fa=calloc(n,sizeof(*v3_fa));}
        memset(v3_fp,0,n*sizeof(*v3_fp));memset(v3_fa,0,n*sizeof(*v3_fa));
    }
    for(int i=0;i<n;i++){
        GfsFvGeometry*g=w->mesh.geometry+i;FaceShapeCell*c=b->shape+i;double av_bound=0,h=cbrt(u[i].V);
        for(int k=0;k<g->faces;k++){
            const GfsFvNativeFace*f=g->face+k;int j=f->j;
            const double A=f->area,d=f->distance,dp=v3_dp(g,f,c);
            double g0=0,mu=0;
            /* Assemble both pressure traces on ONE oriented face. This is the
             * same transpose as two directed loads, with the common pressure
             * cancelled before multiplication, including at a density contact. */
            if(j>i){
                double dpj=0;
                for(int t=0;t<3;t++)dpj+=b->shape[j].gradp[t]*
                    (f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
                double load=(A/d)*((u[i].P-u[j].P)+(dp-dpj));
                c->drive+=.5*load;b->shape[j].drive-=.5*load;
                for(int a=0;a<3;a++){
                    r[i].force[a]+=load*f->centroid[a];r[j].force[a]+=load*(f->r[a]-f->centroid[a]);
                    if(v3_fp){v3_fp[i][a]+=load*f->centroid[a];v3_fp[j][a]+=load*(f->r[a]-f->centroid[a]);}
                }
            }
            for(int a=0;a<3;a++){
                double z=f->centroid[a],nt=f->normal[a];
                r[i].force[a]-=A*dp*nt;if(v3_fp)v3_fp[i][a]-=A*dp*nt;
                g0+=(f->r[a]-z)*(u[j].v[a]-u[i].v[a])/d;mu+=(u[j].v[a]-u[i].v[a])*nt;
            }
            r[i].Vdot+=A*g0;c->cov_work+=A*dp*g0;
            double comp=fmax(0.,-mu),av=v3_viscosity(s,b,u,i,f,comp);
            for(int a=0;a<3;a++){r[i].force[a]-=av*A*f->normal[a];if(v3_fa)v3_fa[i][a]-=av*A*f->normal[a];}
            r[i].heat+=.5*av*A*comp;
            double scale=.5*(h+cbrt(u[j].V))/d,cs=.5*(s->cs[i]+s->cs[j]);
            av_bound+=.5*(s->den[i]+s->den[j])*A*fmax(cs+4*comp,scale*(cs+4*scale*comp))*
                      (1/u[i].m+1/sqrt(u[i].m*u[j].m));
            {double fb=s->courant*d/(2*cs+4*comp+fabs(mu));
             if(fb<v3_audit_face){v3_audit_face=fb;v3_audit_face_i=i;v3_audit_face_j=j;v3_audit_face_d=d;v3_audit_face_h=h;v3_audit_face_cs=cs;v3_audit_face_comp=comp;v3_audit_face_mu=mu;}}
            *bound=fmin(*bound,s->courant*d/(2*cs+4*comp+fabs(mu)));
        }
        if(av_bound>0){if(1/av_bound<v3_audit_av){v3_audit_av=1/av_bound;v3_audit_av_i=i;}
            *bound=fmin(*bound,1/av_bound);}
    }
    if(getenv("LAG3D_VAR_BOUND_AUDIT")){
        int i=v3_audit_av_i;const GfsFvGeometry*g=w->mesh.geometry+i;double dmin=INFINITY,cmax=0;int jm=-1;
        for(int k=0;k<g->faces;k++){const GfsFvNativeFace*f=g->face+k;double mu=0;for(int a=0;a<3;a++)mu+=(u[f->j].v[a]-u[i].v[a])*f->normal[a];
            if(f->distance<dmin){dmin=f->distance;jm=f->j;}cmax=fmax(cmax,-mu);}
        fprintf(stderr,"[BOUND] face=%.4g (i=%d j=%d d=%.4g d/h=%.3f cs=%.4g comp=%.4g mu=%.4g) | av=%.4g (i=%d h=%.4g nearest d/h=%.3f j=%d max closing=%.4g cs=%.4g rho=%.4g)\n",
            v3_audit_face,v3_audit_face_i,v3_audit_face_j,v3_audit_face_d,v3_audit_face_d/v3_audit_face_h,v3_audit_face_cs,v3_audit_face_comp,v3_audit_face_mu,
            v3_audit_av,i,cbrt(u[i].V),dmin/cbrt(u[i].V),jm,cmax,s->cs[i],u[i].m/u[i].V);
    }
    if(v3_fp){
        int i=v3_audit_av_i;const GfsFvGeometry*g=w->mesh.geometry+i;const GfsFvNativeFace*fm=NULL;
        for(int k=0;k<g->faces;k++)if(!fm||g->face[k].distance<fm->distance)fm=g->face+k;
        int j=fm->j;const GfsFvGeometry*gj=w->mesh.geometry+j;double nrm[3],dv[3],mu=0,ap=0,aa=0,dc[3],dcn=0,vt2=0,pav=0;
        for(int a=0;a<3;a++){nrm[a]=fm->normal[a];dv[a]=u[j].v[a]-u[i].v[a];mu+=dv[a]*nrm[a];
            ap+=nrm[a]*(v3_fp[j][a]/u[j].m-v3_fp[i][a]/u[i].m);aa+=nrm[a]*(v3_fa[j][a]/u[j].m-v3_fa[i][a]/u[i].m);
            dc[a]=fm->r[a]+gj->centroid[a]-g->centroid[a];dcn+=dc[a]*dc[a];}
        for(int a=0;a<3;a++)vt2+=(dv[a]-mu*nrm[a])*(dv[a]-mu*nrm[a]);
        double comp=fmax(0.,-mu);pav=v3_viscosity(s,b,u,i,fm,comp);
        double hh=cbrt(u[i].V),ci=0,cj=0;for(int a=0;a<3;a++){ci+=g->centroid[a]*g->centroid[a];cj+=gj->centroid[a]*gj->centroid[a];}
        fprintf(stderr,"[PAIR] i=%d j=%d d=%.6g d/h=%.4f centroid_sep/h=%.4f |gen-centroid|/h=(%.3f,%.3f) faces=(%d,%d) shared_area/h2=%.4f\n",i,j,fm->distance,fm->distance/hh,sqrt(dcn)/hh,sqrt(ci)/hh,sqrt(cj)/hh,g->faces,gj->faces,fm->area/(hh*hh));
        fprintf(stderr,"[PAIR] closing mu=%.5g tangential=%.5g | rel.accel along axis: pressure=%.6g viscosity=%.6g total=%.6g (positive separates) | time to contact d/|mu|=%.4g | pair AV pressure=%.5g\n",mu,sqrt(vt2),ap,aa,ap+aa,fm->distance/fmax(1e-300,-mu),pav);
        for(int q=0;q<2;q++){int c=q?j:i;double rho=u[c].m/u[c].V;
            fprintf(stderr,"[PAIR] cell %d: rho=%.5g P=%.6g K=%.6g cs=%.5g V/h0^3=%.4f |v|=%.5g x=(%.5f %.5f %.5f) r_from_centre=%.5f v_radial=%.5g\n",c,rho,u[c].P,u[c].K,s->cs[c],u[c].V*n,sqrt(v3_dot(u[c].v,u[c].v)),u[c].x[0],u[c].x[1],u[c].x[2],
                sqrt((u[c].x[0]-.5)*(u[c].x[0]-.5)+(u[c].x[1]-.5)*(u[c].x[1]-.5)+(u[c].x[2]-.5)*(u[c].x[2]-.5)),
                ((u[c].x[0]-.5)*u[c].v[0]+(u[c].x[1]-.5)*u[c].v[1]+(u[c].x[2]-.5)*u[c].v[2])/sqrt((u[c].x[0]-.5)*(u[c].x[0]-.5)+(u[c].x[1]-.5)*(u[c].x[1]-.5)+(u[c].x[2]-.5)*(u[c].x[2]-.5)));}
        fprintf(stderr,"[PAIR] axis n=(%.4f %.4f %.4f) radial_cos=%.4f\n",nrm[0],nrm[1],nrm[2],((u[i].x[0]-.5)*nrm[0]+(u[i].x[1]-.5)*nrm[1]+(u[i].x[2]-.5)*nrm[2])/sqrt((u[i].x[0]-.5)*(u[i].x[0]-.5)+(u[i].x[1]-.5)*(u[i].x[1]-.5)+(u[i].x[2]-.5)*(u[i].x[2]-.5)));
    }
    {static int ti=-2,tj=-2;if(ti==-2){const char*e=getenv("LAG3D_VAR_TRACK_PAIR");ti=tj=-1;if(e)sscanf(e,"%d,%d",&ti,&tj);}
     if(ti>=0&&tj>=0){double dx[3],dd=0,mu=0,vt=0,dv[3];
      for(int a=0;a<3;a++){dx[a]=u[tj].x[a]-u[ti].x[a];dx[a]-=s->L[a]*nearbyint(dx[a]/s->L[a]);dd+=dx[a]*dx[a];dv[a]=u[tj].v[a]-u[ti].v[a];}
      dd=sqrt(dd);for(int a=0;a<3;a++)mu+=dv[a]*dx[a]/dd;for(int a=0;a<3;a++){double q=dv[a]-mu*dx[a]/dd;vt+=q*q;}
      fprintf(stderr,"[TRACK] t=%.10g d=%.6g d/h=%.4f mu=%.5g vt=%.5g\n",s->time,dd,dd/cbrt(u[ti].V),mu,sqrt(vt));}}
    v3_audit_face=v3_audit_av=INFINITY;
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
        {double vb=s->courant*h/(s->cs[i]+h*fabs(r[i].Vdot)/u[i].V);if(vb<v3_audit_vol){v3_audit_vol=vb;v3_audit_vol_i=i;}}
        *bound=fmin(*bound,s->courant*h/(s->cs[i]+h*fabs(r[i].Vdot)/u[i].V));
    }
    if(getenv("LAG3D_VAR_BOUND_AUDIT")){int i=v3_audit_vol_i;fprintf(stderr,"[BOUND] volume=%.4g (i=%d h=%.4g cs=%.4g Vdot/V=%.4g) final=%.4g\n",v3_audit_vol,i,cbrt(u[i].V),s->cs[i],r[i].Vdot/u[i].V,*bound);}
    v3_audit_vol=INFINITY;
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
static double v3_centered_worst=0;
static int v3_centered_power(const g3sim*s,Var3*b,const GfsVarPressureState*base,const GfsVarPressureState*a,
                             const Var3Rate*r,double h,double *power){
    GfsVarPressureWorkspace*w=&b->w;const int n=w->c.n;
    double (*vc)[3]=malloc((size_t)n*sizeof(*vc));if(!vc)return 0;
    for(int i=0;i<n;i++)for(int d=0;d<3;d++)vc[i][d]=base[i].v[d]+.5*h*r[i].force[d]/base[i].m;
    long double work=0,sum=0;
#pragma omp parallel for schedule(static) reduction(+:work,sum)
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
            if(comp>0)heat+=.5*v3_viscosity(s,b,a,i,f,comp)*A*(-mu);
        }
        power[i]=-a[i].P*vdot-cov+heat;
        double mech=0;for(int t=0;t<3;t++)mech+=r[i].force[t]*vc[i][t];
        work+=power[i]+mech;sum+=fabs(power[i])+fabs(mech);
    }
    free(vc);
    const double defect=(double)(fabsl(work)/fmaxl(sum,1e-25L));
    v3_centered_worst=fmax(v3_centered_worst,defect);
    if(!(defect<=2e-9)){fprintf(stderr,"[var3d] centred-work defect=%g h=%g\n",defect,h);return 0;}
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
    if(restored){
        s->time=meta.time;s->step=meta.step;snap=(int)meta.snapshot;last=meta.previous_dt;
        output=m3_following_output(s->time,s->dumpdt,s->tend);
        printf("[var3d] restored step=%ld t=%.17g\n",s->step,s->time);
    }else if(g3_write_snap(s,snap++,header))return 7;
    if(getenv("LAG3D_VAR_FORCE_SPLIT")){
        /* Diagnostic: pressure force of the variational operator vs the central normal traction
         * -sum_f A*0.5*(p_i,f + p_j,f) n on the same state; decomposition in a radial shell
         * around (cx,cy,cz)=LAG3D_SPLIT_CENTER, radii LAG3D_SPLIT_SHELL=r0,r1. */
        Var3Rate*r0=g3_alloc((size_t)n*sizeof(*r0));double b0=0;
        setenv("LAG3D_VAR_BOUND_AUDIT","1",1);
        v3_prepare_rates(s,&b,u,r0,&b0);
        double cx=.5,cy=.5,cz=.5,ra=0,rb=1;sscanf(getenv("LAG3D_SPLIT_CENTER")?getenv("LAG3D_SPLIT_CENTER"):"0.5,0.5,0.5","%lf,%lf,%lf",&cx,&cy,&cz);
        if(getenv("LAG3D_SPLIT_SHELL"))sscanf(getenv("LAG3D_SPLIT_SHELL"),"%lf,%lf",&ra,&rb);
        double sv[2]={0},sn[2]={0},sd[2]={0},pv=0,pn=0,pd=0,ms=0,kt=0,dvar=0,dnor=0;long cnt=0;
        for(int i=0;i<n;i++){
            double x[3]={u[i].x[0]-cx,u[i].x[1]-cy,u[i].x[2]-cz},R=sqrt(v3_dot(x,x));
            if(R<ra||R>rb)continue;
            const GfsFvGeometry*g=w->mesh.geometry+i;const FaceShapeCell*c=b.shape+i;double fn[3]={0,0,0};
            for(int k=0;k<g->faces;k++){
                const GfsFvNativeFace*f=g->face+k;int j=f->j;double dpj=0;
                for(int t=0;t<3;t++)dpj+=b.shape[j].gradp[t]*(f->centroid[t]-f->r[t]-w->mesh.geometry[j].centroid[t]);
                double pf=.5*(u[i].P+v3_dp(g,f,c)+u[j].P+dpj);
                for(int t=0;t<3;t++)fn[t]-=f->area*pf*f->normal[t];
            }
            double e[3];for(int t=0;t<3;t++)e[t]=x[t]/R;
            double fv[3],fd[3];for(int t=0;t<3;t++){fv[t]=v3_fp[i][t];fd[t]=fv[t]-fn[t];}
            double vr=v3_dot(u[i].v,e),vt[3];for(int t=0;t<3;t++)vt[t]=u[i].v[t]-vr*e[t];
            double *F[3]={fv,fn,fd};double *acc[3]={sv,sn,sd};double *pw[3]={&pv,&pn,&pd};
            for(int q=0;q<3;q++){double fr=v3_dot(F[q],e),ft[3];for(int t=0;t<3;t++)ft[t]=F[q][t]-fr*e[t];
                acc[q][0]+=fr*fr/u[i].m;acc[q][1]+=v3_dot(ft,ft)/u[i].m;*pw[q]+=v3_dot(ft,vt);}
            /* divergence-free check: variational sum over faces should vanish for uniform P */
            ms+=u[i].m;kt+=.5*u[i].m*v3_dot(vt,vt);cnt++;
            dvar+=v3_dot(fv,fv);dnor+=v3_dot(fd,fd);
        }
        fprintf(stderr,"[SPLIT] t=%.6g shell=[%.4f,%.4f] cells=%ld mass=%.4g transverse KE=%.4g\n",s->time,ra,rb,cnt,ms,kt);
        const char*nm[3]={"variational","central-normal","difference"};double *acc[3]={sv,sn,sd};double pw[3]={pv,pn,pd};
        for(int q=0;q<3;q++)fprintf(stderr,"[SPLIT] %-15s rms accel radial=%.5g transverse=%.5g  transverse power sum F_t.v_t=%.5g\n",nm[q],sqrt(acc[q][0]/ms),sqrt(acc[q][1]/ms),pw[q]);
        fprintf(stderr,"[SPLIT] |F_var - F_normal|/|F_var| (rms over shell) = %.4f\n",sqrt(dnor/dvar));
        return 0;
    }
    if(getenv("LAG3D_VAR_POS_JACOBIAN")){
        /* Diagnostic only: largest |eigenvalue| of M^-1 dF/dx at fixed entropy K (adiabatic
         * geometry response, the acoustic/pair stiffness), by power iteration with geometry
         * rebuilt for each finite-difference evaluation. Velocities are not changed. */
        Var3Rate*r0=g3_alloc((size_t)n*sizeof(*r0)),*r1=g3_alloc((size_t)n*sizeof(*r1));
        double (*x0)[3]=g3_alloc((size_t)n*sizeof(*x0)),(*x)[3]=g3_alloc((size_t)n*sizeof(*x)),b0=0,b1=0,lam=0;
        const int ext=b.extensive_energy;b.extensive_energy=0;
        for(int i=0;i<n;i++)for(int d=0;d<3;d++)x0[i][d]=u[i].x[d];
        if(!v3_geometry(s,&b,u,0))return 4;
        v3_prepare_rates(s,&b,u,r0,&b0);
        double hmean=cbrt(s->L[0]*s->L[1]*s->L[2]/n);
        unsigned long long z=88172645463325252ULL;double nx=0;
        for(int i=0;i<n;i++)for(int d=0;d<3;d++){z^=z<<13;z^=z>>7;z^=z<<17;x[i][d]=(double)(z>>11)/9007199254740992.0-.5;nx+=u[i].m*x[i][d]*x[i][d];}
        nx=sqrt(nx);for(int i=0;i<n;i++)for(int d=0;d<3;d++)x[i][d]/=nx;
        double msum=0;for(int i=0;i<n;i++)msum+=u[i].m;
        const double eps=1e-7*hmean*sqrt(msum);int imax=-1;
        for(int it=0;it<40;it++){
            for(int i=0;i<n;i++)for(int d=0;d<3;d++)u[i].x[d]=x0[i][d]+eps*x[i][d];
            if(!v3_geometry(s,&b,u,0)){fprintf(stderr,"[POSJAC] geometry failed\n");break;}
            v3_prepare_rates(s,&b,u,r1,&b1);
            double ny=0,ym=0;
            for(int i=0;i<n;i++){double yi=0;for(int d=0;d<3;d++){double y=(r1[i].force[d]-r0[i].force[d])/(eps*u[i].m);x[i][d]=y;ny+=u[i].m*y*y;yi+=y*y;}
                if(yi>ym){ym=yi;imax=i;}}
            ny=sqrt(ny);double prev=lam;lam=ny;for(int i=0;i<n;i++)for(int d=0;d<3;d++)x[i][d]/=ny;
            if(it%5==4)fprintf(stderr,"[POSJAC] it=%d |lambda|=%.6g omega=%.6g 2/omega=%.6g dominant_cell=%d solver_bound=%.6g\n",it,lam,sqrt(lam),2/sqrt(lam),imax,b0);
            if(it>10&&fabs(lam-prev)<1e-4*lam)break;
        }
        fprintf(stderr,"[POSJAC] final omega=%.6g stable_dt(2/omega)=%.6g solver_bound=%.6g ratio=%.3g dominant_cell=%d\n",sqrt(lam),2/sqrt(lam),b0,(2/sqrt(lam))/b0,imax);
        b.extensive_energy=ext;return 0;
    }
    if(getenv("LAG3D_VAR_AV_JACOBIAN")){
        /* Diagnostic only: largest eigenvalue magnitude of M^-1 dF/dv for the velocity-dependent
         * force (pair viscosity incl. its velocity fits) on the frozen current geometry, by
         * power iteration with finite differences. Pressure parts cancel in the difference. */
        Var3Rate*r0=g3_alloc((size_t)n*sizeof(*r0)),*r1=g3_alloc((size_t)n*sizeof(*r1));
        double (*v0)[3]=g3_alloc((size_t)n*sizeof(*v0)),(*x)[3]=g3_alloc((size_t)n*sizeof(*x)),b0=0,b1=0,vmax=0,lam=0;
        for(int i=0;i<n;i++)for(int d=0;d<3;d++){v0[i][d]=u[i].v[d];vmax=fmax(vmax,fabs(u[i].v[d]));}
        v3_prepare_rates(s,&b,u,r0,&b0);
        unsigned long long z=88172645463325252ULL;double nx=0;
        for(int i=0;i<n;i++)for(int d=0;d<3;d++){z^=z<<13;z^=z>>7;z^=z<<17;x[i][d]=(double)(z>>11)/9007199254740992.0-.5;nx+=u[i].m*x[i][d]*x[i][d];}
        nx=sqrt(nx);for(int i=0;i<n;i++)for(int d=0;d<3;d++)x[i][d]/=nx;
        const double eps=1e-7*vmax*sqrt(n*u[0].m);int imax=-1;
        for(int it=0;it<60;it++){
            for(int i=0;i<n;i++)for(int d=0;d<3;d++)u[i].v[d]=v0[i][d]+eps*x[i][d];
            v3_prepare_rates(s,&b,u,r1,&b1);
            double ny=0,ym=0;
            for(int i=0;i<n;i++){double yi=0;for(int d=0;d<3;d++){double y=(r1[i].force[d]-r0[i].force[d])/(eps*u[i].m);x[i][d]=y;ny+=u[i].m*y*y;yi+=y*y;}
                if(yi>ym){ym=yi;imax=i;}}
            ny=sqrt(ny);double prev=lam;lam=ny;for(int i=0;i<n;i++)for(int d=0;d<3;d++)x[i][d]/=ny;
            if(it%5==4||it==59)fprintf(stderr,"[AVJAC] it=%d |lambda|=%.6g 2/|lambda|=%.6g dominant_cell=%d (av_bound used by solver=%.6g, face CFL part separate)\n",it,lam,2/lam,imax,b0);
            if(it>10&&fabs(lam-prev)<1e-4*lam)break;
        }
        for(int i=0;i<n;i++)for(int d=0;d<3;d++)u[i].v[d]=v0[i][d];
        fprintf(stderr,"[AVJAC] final |lambda|=%.6g stable_dt_estimate(2/lambda)=%.6g solver_bound=%.6g ratio=%.3g dominant_cell=%d\n",lam,2/lam,b0,(2/lam)/b0,imax);
        return 0;
    }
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
