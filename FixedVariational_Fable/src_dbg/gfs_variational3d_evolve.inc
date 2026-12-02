/* Pressure force is the transpose of the same velocity/weight map used for
 * pressure work. Apply the LSQ transpose after the face integrals. */
static int v3_prepare_rates(g3sim*s,Var3*b,GfsVarPressureState*u,Var3Rate*r,double *bound){
    GfsVarPressureWorkspace*w=&b->w;int n=w->c.n;
    memset(b->shape,0,n*sizeof(*b->shape));memset(r,0,n*sizeof(*r));memset(b->dual,0,n*sizeof(*b->dual));
    if(!v3_shapes(b,u)){fprintf(stderr,"[var3d] rank-deficient fit\n");return 0;}
    *bound=INFINITY;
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
                }
            }
            for(int a=0;a<3;a++){
                double z=f->centroid[a],nt=f->normal[a];
                r[i].force[a]-=A*dp*nt;
                g0+=(f->r[a]-z)*(u[j].v[a]-u[i].v[a])/d;mu+=(u[j].v[a]-u[i].v[a])*nt;
            }
            r[i].Vdot+=A*g0;c->cov_work+=A*dp*g0;
            double comp=fmax(0.,-mu),av=v3_viscosity(s,b,u,i,f,comp);
            for(int a=0;a<3;a++)r[i].force[a]-=av*A*f->normal[a];
            r[i].heat+=.5*av*A*comp;
            double scale=.5*(h+cbrt(u[j].V))/d,cs=.5*(s->cs[i]+s->cs[j]);
            av_bound+=.5*(s->den[i]+s->den[j])*A*fmax(cs+4*comp,scale*(cs+4*scale*comp))*
                      (1/u[i].m+1/sqrt(u[i].m*u[j].m));
            *bound=fmin(*bound,s->courant*d/(2*cs+4*comp+fabs(mu)));
        }
        if(av_bound>0)*bound=fmin(*bound,1/av_bound);
    }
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
static int v3_step(const g3sim*s,const GfsVarPressureState*base,const GfsVarPressureState*a,
                   const Var3Rate*r,double h,int extensive,GfsVarPressureState*out){
    if(!extensive)return 0;
    for(int i=0;i<s->n;i++){
        out[i]=base[i];double power=a[i].U/a[i].K*r[i].Kdot-a[i].P*r[i].Vdot;
        for(int d=0;d<3;d++){
            double shift=h*a[i].v[d],kick=h*r[i].force[d]/base[i].m;
            if(!isfinite(shift)||fabs(shift)>=.5*s->L[d])return 0;
            double x=base[i].x[d]+shift;
            out[i].x[d]=x-s->L[d]*floor((x-s->lo[d])/s->L[d]);
            out[i].v[d]=base[i].v[d]+kick;
            power+=(a[i].v[d]-base[i].v[d]-.5*kick)*r[i].force[d];
            if(!isfinite(out[i].v[d]))return 0;
        }
        out[i].W=base[i].W+h*r[i].etadot;out[i].U=base[i].U+h*power;
        if(!(out[i].U>0 && isfinite(out[i].U) && isfinite(out[i].W))){
            double kin=0,fv=0;for(int d=0;d<3;d++){double kick=h*r[i].force[d]/base[i].m;kin+=(a[i].v[d]-base[i].v[d]-.5*kick)*r[i].force[d];fv+=r[i].force[d]*r[i].force[d];}
            fprintf(stderr,"[DBG_U] cell=%d h=%.6g Ubase=%.6g Ustage=%.6g Unew=%.6g nonadiabatic(heat-cov)=%.6g heat=%.6g minusPVdot=%.6g kinetic_residual=%.6g P=%.6g V=%.6g m=%.6g |F|=%.6g x=(%.4f %.4f %.4f)\n",
                i,h,base[i].U,a[i].U,out[i].U,a[i].U/a[i].K*r[i].Kdot,r[i].heat,-a[i].P*r[i].Vdot,kin,a[i].P,a[i].V,base[i].m,sqrt(fv),a[i].x[0],a[i].x[1],a[i].x[2]);
            return 0;}
    }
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
            if(!v3_rhs(s,&b,u,r,.5*h,&bound,&defect,&active)){fprintf(stderr,"[DBG_RETRY] base rhs failed h=%.6g\n",h);h*=.5;continue;}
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
            fprintf(stderr,"[DBG_RETRY] trial rejected h=%.6g bound=%.6g defect=%.3g\n",h,bound,defect);h*=.5;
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
