/* IMPORT OF AN EVALUATION DONE ELSEWHERE (2026-12-05, MPI blocks). The whole mesh is evaluated as blocks by several
 * MPI ranks; the runner on rank 0 keeps its whole-mesh workspace only as the holder of what it reads after an
 * evaluation: the per-cell step bounds and signal bounds, the dye rate, the viscous bound and the face lists (patch
 * construction, level limit). These setters put the gathered values there. Nothing here is used by a run on one rank. */
int gfs_var_pressure_set_dye_rate(GfsVarPressureWorkspace*w,const double*r){
 if(!w||!r||!w->dye_rate)return 0;memcpy(w->dye_rate,r,(size_t)w->c.n*sizeof(double));return 1;
}
int gfs_var_cell_arrays_import(const GfsVarPressureWorkspace*w,const double*dt,const double*sig){
 if(!w||!dt||!sig)return 0;const int n=w->c.n;
 if(vp_cell_dt_n<n){free(vp_cell_dt);free(vp_cell_sig);vp_cell_dt=malloc((size_t)n*sizeof(double));vp_cell_sig=malloc((size_t)n*sizeof(double));vp_cell_dt_n=vp_cell_dt&&vp_cell_sig?n:0;}
 if(vp_cell_dt_n<n)return 0;
 memcpy(vp_cell_dt,dt,(size_t)n*sizeof(double));memcpy(vp_cell_sig,sig,(size_t)n*sizeof(double));return 1;
}
void gfs_var_slow_bound_set(double dt){vp_slow_dt=dt;}
double gfs_var_face_horizon_get(const GfsVarPressureWorkspace*w){return w?w->face_horizon:0;}
/* face lists of all cells: off[n+1], neighbour cell j and separation vector r of every face; off == NULL removes them */
int gfs_var_adjacency_import(GfsVarPressureWorkspace*w,const long*off,const int*j,const double(*r)[2]){
 if(!w)return 0;
 free(w->adj_off);free(w->adj_j);free(w->adj_r);w->adj_off=NULL;w->adj_j=NULL;w->adj_r=NULL;
 if(!off)return 1;
 const int n=w->c.n;const long nf=off[n];
 w->adj_off=malloc((size_t)(n+1)*sizeof(long));w->adj_j=malloc((size_t)(nf>0?nf:1)*sizeof(int));w->adj_r=malloc((size_t)(nf>0?nf:1)*sizeof(*w->adj_r));
 if(!w->adj_off||!w->adj_j||!w->adj_r){free(w->adj_off);free(w->adj_j);free(w->adj_r);w->adj_off=NULL;w->adj_j=NULL;w->adj_r=NULL;return 0;}
 memcpy(w->adj_off,off,(size_t)(n+1)*sizeof(long));memcpy(w->adj_j,j,(size_t)nf*sizeof(int));memcpy(w->adj_r,r,(size_t)nf*sizeof(*w->adj_r));
 return 1;
}
