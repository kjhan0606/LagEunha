/* Equality constraints use the accepted endpoint coordinates in the same way
   as the closed-form single-face solver. The support graph is a forest.
   Roundoff-free differences are reconstructed in long double and the mean
   weight of each component is kept. This does not project an inactive row. */
static void store_line_endpoint(GfsVarPressureWorkspace*w,int donor,int other){
    int k=w->line_end_count++;
    w->line_end[k][0]=donor;w->line_end[k][1]=other;
}
static void close_line_endpoint(GfsVarPressureWorkspace*w,GfsVarPressureState*u) {
    int n=w->c.n;
    if(!w->line_end_count)return;
    int head[n],queue[n],seen[n],m=0;
    int link[2*n],dst[2*n];long double difference[2*n],offset[n];
    for(int i=0;i<n;i++){head[i]=-1;seen[i]=0;}
    for(int k=0;k<w->line_end_count;k++){
        int a=w->line_end[k][0],b=w->line_end[k][1];
        long double x=u[a].x[0],l=HUGE_VALL,r=HUGE_VALL;
        if(a)l=x-u[a-1].x[0];
        else if(gfs_fv_boundary_type(w->c.bc[0],0)==GFS_FV_REFLECT)l=2*x;
        if(a+1<n)r=(long double)u[a+1].x[0]-x;
        else if(gfs_fv_boundary_type(w->c.bc[0],1)==GFS_FV_REFLECT)r=2*((long double)w->c.L[0]-x);
        long double drop=fabsl(x-u[b].x[0])*fminl(l,r);
        dst[m]=b;difference[m]=-drop;link[m]=head[a];head[a]=m++;
        dst[m]=a;difference[m]=drop;link[m]=head[b];head[b]=m++;
    }
    for(int i=0;i<n;i++){
        if(seen[i]||head[i]<0)continue;
        int count=1;queue[0]=i;seen[i]=1;offset[i]=0;long double gauge=0;
        for(int j=0;j<count;j++){
            int a=queue[j];gauge+=(long double)u[a].W-offset[a];
            for(int k=head[a];k>=0;k=link[k]){
                int b=dst[k];if(seen[b])continue;
                seen[b]=1;offset[b]=offset[a]+difference[k];queue[count++]=b;
            }
        }
        gauge/=count;
        for(int j=0;j<count;j++){int a=queue[j];u[a].fraction=u[a].W=(double)(gauge+offset[a]);}
    }
}
