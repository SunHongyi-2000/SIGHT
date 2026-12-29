// 120 transitions, 112 complete windows, center + nine contexts.
// Each warp keeps a sliding window in registers. A step is one original minibatch.
#include <cuda_runtime.h>
#include <cmath>
#include <stdint.h>

__device__ __forceinline__ float dot4(float4 a,float4 b){
    return a.x*b.x+a.y*b.y+a.z*b.z+a.w*b.w;
}
__device__ __forceinline__ void axpy(float4 &x,float d,float4 v){
    x.x+=d*v.x; x.y+=d*v.y;x.z+=d*v.z;x.w+=d*v.w;
}
__device__ __forceinline__ void add4(float4 *a,float4 d){
    atomicAdd(&a->x,d.x);atomicAdd(&a->y,d.y);atomicAdd(&a->z,d.z);atomicAdd(&a->w,d.w);
}
__global__ void gradkernel(const int *walks, int np, const float4 *w, float4 *grad,
                           int *active, float *loss,int dummy){
    int tid=blockIdx.x*blockDim.x+threadIdx.x;
    int lane=tid%32, chunk=(tid/32)%4, row=tid/128;
    if(row>=np*6)return;
    bool pos=row<np;
    float norm=1.f/(np*112*9*(pos?1.f:5.f));
    const int *start=walks+row*121+chunk*28;
    int id[10];float4 e[10],g[10];float err=0.f;
    #pragma unroll
    for(int i=0;i<9;++i){
        id[i]=start[i];e[i]=w[id[i]*32+lane];g[i]=make_float4(0,0,0,0);
    }
    #pragma unroll 1
    for(int c=0;c<28;++c){
        id[9]=start[c+9];e[9]=w[id[9]*32+lane];g[9]=make_float4(0,0,0,0);
        #pragma unroll
        for(int j=1;j<=9;++j){
            float v=dot4(e[0],e[j]);
            #pragma unroll
            for(int l=16;l>0;l/=2)v+=__shfl_xor_sync(0xffffffff,v,l);
            float s=1.f/(1.f+__expf(-v));
            float p=(pos?s:1.f-s)+1e-15f;
            float d=(pos?-norm:norm)*s*(1.f-s)/p;
            axpy(g[0],d,e[j]);axpy(g[j],d,e[0]);err-=__logf(p);
        }
        if(id[0]!=dummy){
            add4(grad+id[0]*32+lane,g[0]);
            if(!lane)active[id[0]]=1;
        }
        #pragma unroll
        for(int i=0;i<9;++i){id[i]=id[i+1];e[i]=e[i+1];g[i]=g[i+1];}
    }
    #pragma unroll
    for(int i=0;i<9;++i){
        if(id[i]!=dummy){
            add4(grad+id[i]*32+lane,g[i]);
            if(!lane)active[id[i]]=1;
        }
    }
    if(!lane)loss[row*4+chunk]=err*norm;
}
__global__ void update(float* w, float* m, float* v, const float* g, const int* active, int rows, float scale){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=rows*128 || !active[i/128])return;
    float a=g[i];
    float mm=m[i]+.1f*(a-m[i]);
    float vv=v[i]+.001f*(a*a-v[i]);
    m[i]=mm;v[i]=vv;
    w[i]-=scale*mm/(sqrtf(vv)+1e-8f);
}
extern "C" int step(cudaStream_t st,int* walks, int np, int n, float* w, float* m, float* v,
                    float* g, int* active, float* loss, float scale){
    cudaMemsetAsync(g,0,(size_t)n*128*sizeof(float),st);
    cudaMemsetAsync(active,0,n*sizeof(int),st);
    gradkernel<<<np*6,128,0,st>>>(walks,np,(float4*)w,(float4*)g,active,loss,n);
    update<<<(n+1)/2,256,0,st>>>(w,m,v,g,active,n,scale);
    return (int)cudaGetLastError();
}
__device__ __forceinline__ uint32_t nextrand(uint32_t &state){
    state=state*747796405u+2891336453u;
    uint32_t v=((state>>((state>>28u)+4u))^state)*277803737u;
    return (v>>22u)^v;
}
__device__ __forceinline__ bool linked(int prev,int candidate,const int* row,const int* col){
    int a=row[prev],b=row[prev+1],end=b;
    while(a<b){int m=(a+b)>>1; if(col[m]<candidate)a=m+1;else b=m;}
    return a<end && col[a]==candidate;
}
// Upper/lower CSR indices are pre-offset, one row pointer array per directed relation.
// For p=1, q=2, rejection sampling is exact: accept return/near always, others with prob 1/2.
__global__ void sample_walks(int* out,const int* starts, int count, const int* r,const int* col,
                            const int* types,int period,int n,uint32_t seed,int biased){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count)return;
    uint32_t state=i*0x9e3779b9u+seed;
    int prev=-1,x=starts[i];out[i*121]=x;
    for(int k=0;k<120;++k){
        const int *rr=r+types[k%period]*(n+2);
        int a=rr[x],deg=rr[x+1]-a;int y=n;
        if(deg){
            do {y=col[a+__umulhi(nextrand(state),(uint32_t)deg)];}
            while(biased && prev>=0 && y!=prev && (nextrand(state)&1u) && !linked(prev,y,r,col));
        }
        out[i*121+k+1]=y;prev=x;x=y;
    }
}
extern "C" int walks(cudaStream_t st,int* out,int* starts,int count,int* rows,int* cols,int* types,int period,int n,int seed,int biased){
    sample_walks<<<(count+127)/128,128,0,st>>>(out,starts,count,rows,cols,types,period,n,(uint32_t)seed,biased);
    return (int)cudaGetLastError();
}
