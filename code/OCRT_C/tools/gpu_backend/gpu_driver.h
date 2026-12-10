#ifndef OCRT_GPU_DRIVER_H
#define OCRT_GPU_DRIVER_H
#include <stddef.h>
void ocrt_gpu_invalidate_pack(void);
void ocrt_gpu_apply(int n,int levels,int skip,int cacheable,const double *pack,size_t count,
        const double *weights,const double *xdel,const double *ydel,const double *I,
        const double *Q,const double *U,double *JI,double *JQ,double *JU);
#endif
