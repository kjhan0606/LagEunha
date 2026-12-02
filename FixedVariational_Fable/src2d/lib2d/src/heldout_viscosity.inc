/* Read-only periodic face diagnostic. Columns record native, held-out and
 * reconstruction-only force/heat, followed by heat on rank-fallback faces. */
static _Thread_local double (*heldout_output)[10];
void gfs_heldout_av_output(double *data){heldout_output=(double(*)[10])data;}

#ifdef GFS_HELDOUT_FAST_TEST
static _Thread_local GfsFaceExcludedFit *heldout_cache;
static _Thread_local int heldout_capacity;
static _Thread_local int heldout_use_refit;
void gfs_heldout_av_force_refit(int value){heldout_use_refit=value;}

static GfsFaceExcludedFit *heldout_shared;   /* same cache, readable from every thread of the force loop */
static GfsFaceExcludedFit *heldout_prepare(int n){
#ifndef GFS_HELDOUT_EVOLVE
    if(!heldout_output)return NULL;
#endif
    if(n>heldout_capacity){
        void *memory=realloc(heldout_cache,(size_t)n*sizeof(*heldout_cache));
        if(!memory)abort();
        heldout_cache=memory;
        heldout_capacity=n;
    }
    memset(heldout_cache,0,(size_t)n*sizeof(*heldout_cache));
    heldout_shared=heldout_cache;
    return heldout_cache;
}

static int heldout_fast_projection(GfsVarPressureWorkspace *w,const GfsVarPressureState *s,
        int i,int excluded,const GfsFvNativeFace *tested,double *value){
    const GfsFvGeometry *geom=w->mesh.geometry+i;
    const GfsFvNativeFace *sample=NULL;
    for(int k=0;k<geom->faces;k++){
        const GfsFvNativeFace *face=geom->face+k;
        if(vp_box_face(face))continue;
        if(face->j<0 || face->j>=w->c.n || face->mirror)return 0;
        if(face->j==excluded){
            if(sample)return 0;
            sample=face;
        }
    }
    if(!sample||!heldout_cache[i].count)return 0;
    const double area=vp_box_contact_geometry(w,sample,NULL);
    const double jump[3]={s[excluded].v[0]-s[i].v[0],s[excluded].v[1]-s[i].v[1],0.};
    double projection[3];
    if(!gfs_velocity_fit_exclude_face_project(heldout_cache+i,w->velocity_gradient[i],
            sample->r,jump,area,tested->r,projection))return 0;
    *value=tested->normal[0]*projection[0]+tested->normal[1]*projection[1];
    return 1;
}
#endif

static int heldout_velocity_gradient(GfsVarPressureWorkspace *w,
        const GfsVarPressureState *s,int i,int excluded,double gradient[3][3]){
    GfsVelocityFit fit;
    gfs_velocity_fit_init(&fit,2);
    const GfsFvGeometry *geom=w->mesh.geometry+i;
    for(int k=0;k<geom->faces;k++){
        const GfsFvNativeFace *face=geom->face+k;
        if(vp_box_face(face) || face->j==excluded)continue;
        const double area=vp_box_contact_geometry(w,face,NULL);
        if(area<=0)continue;
        if(face->j<0 || face->j>=w->c.n || face->mirror)return 0;
        const double jump[3]={s[face->j].v[0]-s[i].v[0],
                              s[face->j].v[1]-s[i].v[1],0.};
        if(!gfs_velocity_fit_add_face(&fit,face->r,jump,area))return 0;
    }
    return gfs_velocity_fit_solve(&fit,gradient,NULL);
}

static double heldout_pressure(double delta,double gamma,double rhoi,double rhoj,
        double ci,double cj,double zi,double zj){
    const double bi=.25*(gamma+1)*delta*zj/(zi+zj),bj=.25*(gamma+1)*delta*zi/(zi+zj);
    const double Zi=rhoi*(hypot(ci,bi)+bi),Zj=rhoj*(hypot(cj,bj)+bj);
    return delta*(Zi/(Zi+Zj))*Zj;
}

#ifdef GFS_HELDOUT_OUTER_TEST
static int heldout_outward_owner(const GfsVarPressureWorkspace *w,int owner,int excluded,
                                const double normal[3],int orientation){
    const GfsFvGeometry *geom=w->mesh.geometry+owner;
    double best=0.;
    int selected=-1;
    for(int k=0;k<geom->faces;k++){
        const GfsFvNativeFace *face=geom->face+k;
        if(vp_box_face(face)||face->j<0||face->j>=w->c.n||face->j==excluded||face->mirror)continue;
        const double projection=orientation*(normal[0]*face->r[0]+normal[1]*face->r[1]);
        if(projection<=0 || !(face->distance>0))continue;
        const double alignment=projection/face->distance;
        if(alignment>best || (alignment==best && face->j<selected)){
            best=alignment;
            selected=face->j;
        }
    }
    return selected;
}
#endif

static int heldout_test_projection(GfsVarPressureWorkspace *w,const GfsVarPressureState *s,
        int owner,int omitted,const GfsFvNativeFace *face,double closing,double *deficit){
#ifdef GFS_HELDOUT_FAST_TEST
    double fast;
    if(!heldout_use_refit && heldout_fast_projection(w,s,owner,omitted,face,&fast)){
        *deficit=closing+fast;
        return 1;
    }
#endif
    double G[3][3];
    if(!heldout_velocity_gradient(w,s,owner,omitted,G))return 0;
    for(int d=0;d<2;d++)
        closing+=face->normal[d]*(G[d][0]*face->r[0]+G[d][1]*face->r[1]);
    *deficit=closing;
    return 1;
}

/* GFS_VAR_AV_ONESIDED=1 (same law as 3D v3_onesided_prepare; identical to the 1D law): prediction of the
 * normal velocity difference toward a neighbour from a ONE-SIDED fit of the cell, its neighbours in the half
 * space away from that neighbour (r_q.n <= 0), A*d weights. Returns 0 when that half space has no full-rank fit. */
static int vp_av_onesided(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_ONESIDED");v=e&&!strcmp(e,"1");}return v;}
static int vp_av_robust_fraction(void){static int v=-1;if(v<0){const char*e=getenv("GFS_VAR_AV_ROBUST_FRACTION");v=e&&!strcmp(e,"1");}return v;}
static _Thread_local double vp_onesided_curl;   /* curl of the last one-sided fit */
static int vp_onesided_prediction(GfsVarPressureWorkspace *w,const GfsVarPressureState *s,int cell,
                                  const double n[2],const double r[2],double *pred){
    const GfsFvGeometry *g=w->mesh.geometry+cell;
    GfsVelocityFit fit;gfs_velocity_fit_init(&fit,2);
    for(int q=0;q<g->faces;q++){
        GfsFvNativeFace *h=g->face+q;
        if(vp_box_face(h))continue;
        if(h->r[0]*n[0]+h->r[1]*n[1]>0)continue;
        const double length=vp_box_contact_geometry(w,h,NULL);
        if(length<=0)continue;
        double image[3]={0},dv[3]={0};
        if(h->j<0){double vi[3]={s[cell].v[0],s[cell].v[1],0};vp_cyl_reflect(h->normal,vi,image);}
        else{const GfsVarPressureState*sj=vp_cyl_state(w,s,h->j);image[0]=vp_sign(h->mirror,0)*sj->v[0];image[1]=vp_sign(h->mirror,1)*sj->v[1];}
        for(int d=0;d<2;d++)dv[d]=image[d]-s[cell].v[d];
        if(!gfs_velocity_fit_add_weight(&fit,h->r,dv,length*hypot(h->r[0],h->r[1])))return 0;
    }
    double G[3][3];
    if(!gfs_velocity_fit_solve(&fit,G,NULL))return 0;
    *pred=n[0]*(G[0][0]*r[0]+G[0][1]*r[1])+n[1]*(G[1][0]*r[0]+G[1][1]*r[1]);
    vp_onesided_curl=fabs(G[1][0]-G[0][1]);
    return 1;
}
static double heldout_delta(GfsVarPressureWorkspace *w,const GfsVarPressureState *s,
        int i,const GfsFvNativeFace *f,double c,double reconstructed,double fraction,int *fallback){
    int j=f->j,valid=0;
    double extra=0.;
    /* GFS_VAR_AV_NO_FRACTION=1 (same switch as 3D): no compression/rotation factor on the held-out floor */
    {static int nofrac=-1;if(nofrac<0){const char*e=getenv("GFS_VAR_AV_NO_FRACTION");nofrac=e&&!strcmp(e,"1");}
     if(nofrac)fraction=1;}
#ifdef GFS_HELDOUT_FAST_TEST
    /* GFS_VAR_AV_FIT=1: the same formula as 3D (v3_heldout_deficit) and 1D: leave-one-out residual of the
     * A*d-weighted viscosity fit of either cell, e/(1-h), h = w n^T M^-1 n, w = A*d. (The archived
     * projection below assumes the A/d weight of gfs_velocity_fit_add_face and tests an outer cell too.) */
    {static int avfit=-1;if(avfit<0){const char*e=getenv("GFS_VAR_AV_FIT");avfit=e&&!strcmp(e,"1");}
     /* GFS_VAR_AV_ROBUST_FRACTION=1 (same law as 3D): rotation of the factor from the one-sided fits */
     if(avfit&&vp_av_robust_fraction()&&j>=0&&j<w->c.n&&!f->mirror){
        double pi,pj,ci,cj;const double nn[2]={-f->normal[0],-f->normal[1]},rr[2]={-f->r[0],-f->r[1]};
        if(vp_onesided_prediction(w,s,i,f->normal,f->r,&pi)&&(ci=vp_onesided_curl,vp_onesided_prediction(w,s,j,nn,rr,&pj))){
            cj=vp_onesided_curl;
            const double (*a)[3]=w->velocity_gradient[i],(*l)[3]=w->velocity_gradient[j];
            const double comp=fmax(0.,-(a[0][0]+a[1][1]))+fmax(0.,-(l[0][0]+l[1][1])),rot=ci+cj;
            fraction=comp+rot>0?comp/(comp+rot):0;
        }
     }
     if(avfit&&vp_av_onesided()&&j>=0&&j<w->c.n&&!f->mirror){
        /* deficit = closing + n.(G^- r) from either cell (for j: its outward normal is -n and r' = -r) */
        double pi,pj;const double nn[2]={-f->normal[0],-f->normal[1]},rr[2]={-f->r[0],-f->r[1]};
        if(vp_onesided_prediction(w,s,i,f->normal,f->r,&pi)){extra=fmax(extra,c+pi);valid++;}
        if(vp_onesided_prediction(w,s,j,nn,rr,&pj)){extra=fmax(extra,c+pj);valid++;}
        const double rec1=fmin(c,fmax(0.,reconstructed)),b1=valid?fmin(c,extra):c;
        if(fallback)*fallback=!valid;
        return fmin(c,fmax(rec1,fmin(1.,fmax(0.,fraction))*b1));
     }
     if(avfit&&heldout_shared&&j>=0&&j<w->c.n&&!f->mirror){
        const double wf=vp_box_contact_geometry(w,f,NULL)*f->distance;
        for(int side=0;side<2;side++){
            const int cidx=side?j:i;const GfsFaceExcludedFit*st=heldout_shared+cidx;
            if(st->count<=st->dim)continue;
            double q[2],h=0,en=0;
            for(int t=0;t<2;t++){q[t]=st->inverse[t][0]*f->normal[0]+st->inverse[t][1]*f->normal[1];h+=f->normal[t]*q[t];}
            h*=wf;const double margin=1-h;
            if(!(h>=0&&margin>64*DBL_EPSILON*(1+h)))continue;
            for(int t=0;t<2;t++){
                double e=s[j].v[t]-s[i].v[t];
                for(int d=0;d<2;d++)e-=w->velocity_gradient[cidx][t][d]*f->r[d];
                en+=f->normal[t]*e;
            }
            {   /* GFS_VAR_AV_MC=1 (same law as 3D v3_mc_deficit): P = minmod(P_central, 2 P_onesided) */
                static int mc=-1;if(mc<0){const char*e=getenv("GFS_VAR_AV_MC");mc=e&&!strcmp(e,"1");}
                double P=c+en/margin,po;
                if(mc){
                    const double nn[2]={side?-f->normal[0]:f->normal[0],side?-f->normal[1]:f->normal[1]},rr[2]={side?-f->r[0]:f->r[0],side?-f->r[1]:f->r[1]};
                    if(vp_onesided_prediction(w,s,cidx,nn,rr,&po)){const double Po=-po;P=(P>0&&Po>0)?fmin(P,2*Po):(P<0&&Po<0)?fmax(P,2*Po):0;}
                    extra=fmax(extra,c-P);valid++;continue;
                }
            }
            extra=fmax(extra,-en/margin);valid++;
        }
        const double rec0=fmin(c,fmax(0.,reconstructed)),b0=valid?fmin(c,extra):c;
        {static int mach=-1;if(mach<0){const char*e=getenv("GFS_VAR_AV_MACH_FACTOR");mach=e&&!strcmp(e,"1");}
         if(mach&&b0>0){const double ci=sqrt(w->c.gamma*s[i].P*s[i].V/s[i].m),cj=sqrt(w->c.gamma*s[j].P*s[j].V/s[j].m);fraction=fmax(fraction,b0/(b0+fmin(ci,cj)));}}
        if(fallback)*fallback=!valid;
        return fmin(c,fmax(rec0,fmin(1.,fmax(0.,fraction))*b0));
     }}
#endif
    if(j>=0 && j<w->c.n && !f->mirror){
        const int owner[]={i,j}, omitted[]={j,i};
        for(int side=0;side<2;side++){
            double deficit;
            if(heldout_test_projection(w,s,owner[side],omitted[side],f,c,&deficit)){
                extra=fmax(extra,deficit);
                valid++;
            }
#ifdef GFS_HELDOUT_OUTER_TEST
            const int outer=heldout_outward_owner(w,owner[side],omitted[side],f->normal,2*side-1);
            if(outer>=0 && heldout_test_projection(w,s,outer,owner[side],f,c,&deficit)){
                extra=fmax(extra,deficit);
                valid++;
            }
#endif
        }
    }
    const double rec=fmin(c,fmax(0.,reconstructed)),b=valid?fmin(c,extra):c;
    if(fallback)*fallback=!valid;
    return fmin(c,fmax(rec,fraction*b));
}

static void heldout_viscosity_measure(GfsVarPressureWorkspace *w,
        const GfsVarPressureState *s,int i,const GfsFvNativeFace *f,double area,
        double c,double reconstructed,double fraction,double native,double ci,double cj){
    int fallback;
    const double delta=heldout_delta(w,s,i,f,c,reconstructed,fraction,&fallback);
    const GfsVarPressureState *sj=f->j<0?s+i:vp_cyl_state(w,s,f->j);
    const double rhoi=s[i].m/s[i].V,rhoj=sj->m/sj->V,rec=fmin(c,fmax(0.,reconstructed));
    const double pressure[]={native,heldout_pressure(delta,w->c.gamma,rhoi,rhoj,ci,cj,rhoi*ci,rhoj*cj),
        heldout_pressure(rec,w->c.gamma,rhoi,rhoj,ci,cj,rhoi*ci,rhoj*cj)};
    for(int k=0;k<3;k++){
        for(int d=0;d<2;d++)heldout_output[i][3*k+d]-=area*pressure[k]*f->normal[d];
        heldout_output[i][3*k+2]+=.5*pressure[k]*area*c;
    }
    if(fallback)heldout_output[i][9]+=.5*native*area*c;
}
