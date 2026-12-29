// Vectorized maximum selection, adapted from ../full/fold.cpp. Assumes counts are integers.
// Fast folding with independent missing-data weights. Each level doubles the
// number of folded cycles and interleaves the two possible integer drifts.
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstring>
using namespace std;
extern "C" int fold(int n, int lo, int hi, float* y, float* w, double* out){
    int z=0;
    vector<float> vals(hi), v(12*n+12*hi), s(hi*2), count(hi*2);
    for(int p=lo;p<=hi;p++){
        int m=1;
        while(m*p<n)m*=2;
        int b=p*m;
        float *a=v.data(), *c=a+b,*e=c+b,*g=e+b;
        copy(y,y+n,a); fill(a+n,a+b,0);
        copy(w,w+n,c); fill(c+n,c+b,0);
        for(int l=2;l<=m;l*=2){
            for(int j=0;j<m;j+=l) for(int i=0;i<l;i++){
                int u=(j+i/2)*p, r=u+l/2*p, k=(j+i)*p;
                int off=(i+1)/2%p;
                for(int t=0;t<p-off;t++){
                    e[k+t]=a[u+t]+a[r+off+t];
                    g[k+t]=c[u+t]+c[r+off+t];
                }
                for(int t=p-off;t<p;t++){
                    e[k+t]=a[u+t]+a[r+off+t-p];
                    g[k+t]=c[u+t]+c[r+off+t-p];
                }
            }
            swap(a,e);swap(c,g);
        }
        for(int j=0;j<m-1;j++){
            double *row=out+7*z++;
            // Drift is in phase bins per p input samples, including wraps.
            row[0]=p/(1.0-double(j)/((m-1)*p));
            row[1]=row[4]=0;
            s[0]=count[0]=0;
            int last=min(p/6,14);
            for(int i=0;i<p+last;i++){
                int ix=p*j+(i<p?i:i-p);
                s[i+1]=s[i]+a[ix];
                count[i+1]=count[i]+c[ix];
            }
            for(int d:{2,3,5,8,11,14}){
                if(d>last)break;
                float floorN=.35f*n*d/p;
                float hpos=0, hneg=0;
                #pragma omp simd reduction(max:hpos,hneg)
                for (int t=0;t<p;t++) {
                    float nn=count[t+d]-count[t];
                    float z=(s[t]-s[t+d])/sqrtf(max(nn,1.f));
                    z=nn<floorN ? 0.f:z;
                    vals[t]=z;
                    hpos=max(hpos,z);
                    hneg=max(hneg,-z);
                }
                if(hpos>row[1]){
                    int t=0;
                    while(t<p && vals[t]!=hpos)t++;
                    row[1]=hpos;row[2]=(t+(d-1)*.5)*row[0]/p;row[3]=d;
                }
                if(hneg>row[4]){
                    int t=0;
                    while(t<p && vals[t]!=-hneg)t++;
                    row[4]=hneg;row[5]=(t+(d-1)*.5)*row[0]/p;row[6]=d;
                }
            }
        }
    }
    return z;
}
