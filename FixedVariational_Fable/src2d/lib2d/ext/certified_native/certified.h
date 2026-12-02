/* Re-intersect the preceding face planes. Accept them only if no other
 * power half-space can cut the polygon; otherwise use the native tessellator. */
static int certified_previous_faces(GfsFvMesh *m,int i,const int nc[3],const double cw[3],
        const int *head,const int *next,const double (*pos)[3],double wmax){
    GfsFvGeometry *g=m->geometry+i;
    int nf=g->faces;
    if(nf<3 || nf>32)return 0;  /* work buffer size only; fallback is unrestricted */
    struct plane {int id;double a,b,c,d;} p[32];
    double v[32][2],len[32],R2=0,wi=m->cell[i].W;
    for(int k=0;k<nf;k++){
        const GfsFvNativeFace *f=g->face+k;int j=f->j;
        if(f->mirror || j==i || j<0 || j>=m->n)return 0;
        double dx=pos[j][0]-pos[i][0],dy=pos[j][1]-pos[i][1];
        if(m->bc[0]==GFS_FV_PERIODIC)dx-=nearbyint(dx/m->L[0])*m->L[0];
        if(m->bc[1]==GFS_FV_PERIODIC)dy-=nearbyint(dy/m->L[1])*m->L[1];
        double d2=dx*dx+dy*dy;
        if(!(d2>0))return 0;
        p[k]=(struct plane){j,dx,dy,.5*(d2+wi-m->cell[j].W),sqrt(d2)};
    }
    int orientation=0; double vertex_error=0;
    for(int k=0;k<nf;k++){
        struct plane a=p[k?k-1:nf-1],b=p[k]; double det=a.a*b.b-a.b*b.a;
        if(fabs(det)<1e-8*a.d*b.d)return 0;
        int s=det>0?1:-1;if(orientation && s!=orientation)return 0;orientation=s;
        v[k][0]=(a.c*b.b-a.b*b.c)/det;v[k][1]=(a.a*b.c-a.c*b.a)/det;
        double r2=v[k][0]*v[k][0]+v[k][1]*v[k][1];
        R2=fmax(R2,r2);
        /* A nearly parallel intersection can magnify input roundoff.
         * Expand the exclusion radius by that position uncertainty and
         * fall back on any indecisive incident/nonincident half-space. */
        double box=fmax(m->L[0],m->L[1]),r=sqrt(r2);
        double ea=fabs(wi)+fabs(m->cell[a.id].W)+a.d*a.d+box*(a.d+r);
        double eb=fabs(wi)+fabs(m->cell[b.id].W)+b.d*b.d+box*(b.d+r);
        vertex_error=fmax(vertex_error,64*DBL_EPSILON*(ea*b.d+eb*a.d)/fabs(det));
    }
    double R=sqrt(R2)+vertex_error;R2=R*R; double radius=R+sqrt(R2+fmax(0.,wmax-wi));
    double margin=256*DBL_EPSILON;radius=nextafter(radius*(1+margin),HUGE_VAL);
    int center[2],reach[2];
    for(int dim=0;dim<2;dim++){
        double L=m->L[dim];if(!(radius<.45*L))return 0;
        if(m->bc[dim]!=GFS_FV_PERIODIC && (pos[i][dim]-m->lo[dim]<=radius || m->lo[dim]+L-pos[i][dim]<=radius))return 0;
        center[dim]=fmax(0,fmin(nc[dim]-1,floor((pos[i][dim]-m->lo[dim])/cw[dim])));
        reach[dim]=(int)ceil(radius/cw[dim]);
    }
    for(int k=0;k<nf;k++){
        int n=k+1==nf?0:k+1;
        double dx=v[n][0]-v[k][0],dy=v[n][1]-v[k][1];len[k]=hypot(dx,dy);
        if(!(len[k]>2*vertex_error))return 0;
        if(!(orientation*(p[k].a*dy-p[k].b*dx)>margin*p[k].d*R))return 0;
        for(int l=0;l<nf;l++){
            if(l==k || l==(k?k-1:nf-1))continue;
            if(p[l].c-p[l].a*v[k][0]-p[l].b*v[k][1]<=p[l].d*vertex_error+margin*(fabs(p[l].c)+p[l].d*R+fabs(wi)+fabs(m->cell[p[l].id].W)))return 0;
        }
    }
    for(int by=center[1]-reach[1];by<=center[1]+reach[1];by++)for(int bx=center[0]-reach[0];bx<=center[0]+reach[0];bx++){
        int ix=bx,iy=by;
        if(m->bc[0]==GFS_FV_PERIODIC)ix=(ix+nc[0])%nc[0];
        if(m->bc[1]==GFS_FV_PERIODIC)iy=(iy+nc[1])%nc[1];
        if(ix<0||ix>=nc[0]||iy<0||iy>=nc[1])continue;
        for(int j=head[iy*nc[0]+ix];j>=0;j=next[j]){
            if(i==j)continue;
            double dx=pos[j][0]-pos[i][0],dy=pos[j][1]-pos[i][1];
            if(m->bc[0]==GFS_FV_PERIODIC)dx-=nearbyint(dx/m->L[0])*m->L[0];
            if(m->bc[1]==GFS_FV_PERIODIC)dy-=nearbyint(dy/m->L[1])*m->L[1];
            double d2=dx*dx+dy*dy,wj=m->cell[j].W;
            if(d2>radius*radius)continue;
            double c=.5*(d2+wi-wj),safe=c-vertex_error*(fabs(dx)+fabs(dy))-margin*(d2+fabs(wi)+fabs(wj)+R2);
            if(safe>0 && safe*safe>d2*R2)continue;
            int k=0;while(k<nf && p[k].id!=j)k++;
            if(k<nf)continue;
            for(int l=0;l<nf;l++)if(safe<=dx*v[l][0]+dy*v[l][1])return 0;
        }
    }
    const double nodes[3]={-sqrt(.6),0,sqrt(.6)},weights[3]={5./9,8./9,5./9};
    g->faces=0;g->points=0;
    for(int k=0;k<nf;k++){
        int n=k+1==nf?0:k+1;GfsFvNativeFace *f=fv_face(g);f->j=p[k].id;
        f->r[0]=p[k].a;f->r[1]=p[k].b;
        for(int q=0;q<3;q++){
            double pt[3]={.5*((1-nodes[q])*v[k][0]+(1+nodes[q])*v[n][0]),
                          .5*((1-nodes[q])*v[k][1]+(1+nodes[q])*v[n][1]),0};
            fv_point(g,f,pt,.5*len[k]*weights[q]);
        }
        fv_finish_face(g,f,2);
    }
    return fv_cell_moments(g,2)==0;
}

