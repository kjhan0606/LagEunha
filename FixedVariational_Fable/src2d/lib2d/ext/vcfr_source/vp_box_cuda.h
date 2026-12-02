#ifndef VP_BOX_CUDA_H
#define VP_BOX_CUDA_H
#ifdef __cplusplus
extern "C" {
#endif
void gfs_vp_box_cuda_destroy(void*);
int gfs_vp_box_cuda_solve(void**,int,int,const int*,const int*,const double*,
 const int*,const int*,const double*,unsigned long long,const double*,
 const double*,const double*,double*,int*,int);
#ifdef __cplusplus
}
#endif
#endif
