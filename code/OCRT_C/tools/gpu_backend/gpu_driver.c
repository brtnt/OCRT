/* Minimal CUDA Driver API interface. An executable uses one retained primary context.
 * Synchronous copies and an OpenMP critical section keep independent CPU calls isolated.
 * Only scratch allocation and the current immutable Fourier pack survive between calls.
 */
#include "gpu_driver.h"
#include "sos_ptx.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>
#include <errno.h>
#include <time.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <process.h>
#define process_id _getpid
#define CUDA_CALL __stdcall
static HMODULE library;
static void *symbol(const char *name) {return (void *)GetProcAddress(library,name);}
#else
#include <unistd.h>
#include <dlfcn.h>
#define process_id getpid
#define CUDA_CALL
static void *library;
static void *symbol(const char *name) {return dlsym(library,name);}
#endif

typedef unsigned long long devptr;
#define ROUTINES(X) \
 X(cuInit,(unsigned)) X(cuDeviceGet,(int*,int)) X(cuDeviceGetName,(char*,int,int)) \
 X(cuDevicePrimaryCtxRetain,(void**,int)) X(cuCtxPushCurrent_v2,(void*)) \
 X(cuCtxPopCurrent_v2,(void**)) X(cuModuleLoadData,(void**,const void*)) \
 X(cuModuleGetFunction,(void**,void*,const char*)) X(cuMemAlloc_v2,(devptr*,size_t)) \
 X(cuMemFree_v2,(devptr)) X(cuMemcpyHtoD_v2,(devptr,const void*,size_t)) \
 X(cuMemcpyDtoH_v2,(void*,devptr,size_t)) X(cuGetErrorString,(int,const char**)) \
 X(cuLaunchKernel,(void*,unsigned,unsigned,unsigned,unsigned,unsigned,unsigned, \
                  unsigned,void*,void**,void**))
#define DECLARE(name,args) static int (CUDA_CALL *name) args;
ROUTINES(DECLARE)
#undef DECLARE

static void fail(const char *where, int rc) {
    const char *why=NULL;
    if (cuGetErrorString && rc>=0) cuGetErrorString(rc,&why);
    fprintf(stderr,"OCRT CUDA error: %s (%d%s%s)\n",where,rc,why ? ", " : "",why ? why : "");
    fflush(stderr);
    exit(EXIT_FAILURE);
}
#define CHECK(expr) do {int err=(expr); if (err!=0) fail(#expr,err);} while(0)
static void *ctx, *module, *vector_fn, *scalar_fn;
static char device_name[128];
static unsigned long long scalar_calls,vector_calls;
static const double *cached_pack;
typedef struct {devptr ptr; size_t capacity;} buffer_t;
static buffer_t dev_pack,weights_x_y,fields;

static void report(void) {
    const char *stats=getenv("OCRT_GPU_STATS");
    if (stats && *stats && strcmp(stats,"0"))
        fprintf(stderr,"OCRT_GPU_STATS device=\"%s\" vector_launches=%llu scalar_launches=%llu\n",
                device_name,vector_calls,scalar_calls);
    const char *dir=getenv("OCRT_GPU_TRACE_DIR");
    if (dir && *dir) {
        char path[4096];
        struct timespec stamp;
        timespec_get(&stamp,TIME_UTC);
        int len=snprintf(path,sizeof(path),"%s/sos-%ld-%lld-%ld.json",dir,
                         (long)process_id(),(long long)stamp.tv_sec,stamp.tv_nsec);
        FILE *fp=(len>=0 && (size_t)len<sizeof(path)) ? fopen(path,"w") : NULL;
        if (fp) {
            fprintf(fp,"{\"device\":\"%s\",\"vector_launches\":%llu,\"scalar_launches\":%llu}\n",
                    device_name,vector_calls,scalar_calls);
            fclose(fp);
        }
    }
}

static void init(void) {
#ifdef _WIN32
    library=LoadLibraryExW(L"nvcuda.dll",NULL,LOAD_LIBRARY_SEARCH_SYSTEM32);
#else
    library=dlopen("libcuda.so.1",RTLD_NOW|RTLD_LOCAL);
#endif
    if (!library) fail("loading NVIDIA CUDA driver",-1);
#define BIND(name,args) name=(int (CUDA_CALL *) args)symbol(#name); if (!name) fail(#name,-1);
    ROUTINES(BIND)
#undef BIND
    long ordinal=0;
    const char *value=getenv("OCRT_GPU_DEVICE");
    if (value && *value) {
        char *end=NULL;
        errno=0; ordinal=strtol(value,&end,10);
        if (errno || *end || ordinal<0 || ordinal>INT_MAX) fail("invalid OCRT_GPU_DEVICE",-1);
    }
    int device;
    CHECK(cuInit(0)); CHECK(cuDeviceGet(&device,(int)ordinal));
    CHECK(cuDeviceGetName(device_name,sizeof(device_name),device));
    CHECK(cuDevicePrimaryCtxRetain(&ctx,device));
    CHECK(cuCtxPushCurrent_v2(ctx));
    CHECK(cuModuleLoadData(&module,ocrt_sos_ptx));
    CHECK(cuModuleGetFunction(&vector_fn,module,"sos_vector"));
    CHECK(cuModuleGetFunction(&scalar_fn,module,"sos_scalar"));
    void *prior;
    CHECK(cuCtxPopCurrent_v2(&prior));
    atexit(report);
}

static devptr reserve(buffer_t *buffer,size_t count) {
    if (buffer->capacity<count) {
        if (count>SIZE_MAX/sizeof(double)) fail("buffer overflow",-1);
        if (buffer->ptr) CHECK(cuMemFree_v2(buffer->ptr));
        CHECK(cuMemAlloc_v2(&buffer->ptr,count*sizeof(double)));
        buffer->capacity=count;
    }
    return buffer->ptr;
}

void ocrt_gpu_invalidate_pack(void) {
#pragma omp critical(ocrt_cuda_sos)
    {cached_pack=NULL;}
}

void ocrt_gpu_apply(int n,int levels,int skip,int cacheable,const double *pack,size_t count,
        const double *weights,const double *xdel,const double *ydel,const double *I,
        const double *Q,const double *U,double *JI,double *JQ,double *JU) {
    if (n<=0 || levels<=0 || n>INT_MAX/levels) fail("unsupported dimension",-1);
#pragma omp critical(ocrt_cuda_sos)
    {
        if (!ctx) init();
        CHECK(cuCtxPushCurrent_v2(ctx));
        devptr phase=reserve(&dev_pack,count);
        if (!cacheable || cached_pack!=pack) {
            CHECK(cuMemcpyHtoD_v2(phase,pack,count*sizeof(double)));
            cached_pack=cacheable ? pack : NULL;
        }
        size_t w=(size_t)n+1, field=((size_t)2*n+1)*levels, bytes=field*sizeof(double);
        devptr wg=reserve(&weights_x_y,w+(size_t)2*levels), x=wg+w*sizeof(double),
               y=x+(size_t)levels*sizeof(double);
        CHECK(cuMemcpyHtoD_v2(wg,weights,w*sizeof(double)));
        CHECK(cuMemcpyHtoD_v2(x,xdel,(size_t)levels*sizeof(double)));
        CHECK(cuMemcpyHtoD_v2(y,ydel,(size_t)levels*sizeof(double)));
        devptr i=reserve(&fields,field*(Q ? 6 : 2)), q=i+bytes,u=q+bytes;
        devptr ji=Q ? u+bytes : q, jq=ji+bytes,ju=jq+bytes;
        CHECK(cuMemcpyHtoD_v2(i,I,bytes));
        if (Q) {
            CHECK(cuMemcpyHtoD_v2(q,Q,bytes)); CHECK(cuMemcpyHtoD_v2(u,U,bytes));
        }
        void *vargs[]={&n,&levels,&skip,&phase,&wg,&x,&y,&i,&q,&u,&ji,&jq,&ju};
        void *sargs[]={&n,&levels,&skip,&phase,&wg,&x,&y,&i,&ji};
        unsigned blocks=((unsigned)n*levels+127u)/128u;
        CHECK(cuLaunchKernel(Q ? vector_fn : scalar_fn,blocks,1,1,128,1,1,
                             0,NULL,Q ? vargs : sargs,NULL));
        CHECK(cuMemcpyDtoH_v2(JI,ji,bytes));
        if (Q) {
            CHECK(cuMemcpyDtoH_v2(JQ,jq,bytes)); CHECK(cuMemcpyDtoH_v2(JU,ju,bytes));
            ++vector_calls;
        } else ++scalar_calls;
        void *prior;
        CHECK(cuCtxPopCurrent_v2(&prior));
    }
}
