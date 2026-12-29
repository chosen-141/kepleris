// Compare local transit contrasts on a shared period/phase grid, irrespective of sign.
// The model is a fixed exposure-integrated trapezoid with one straight baseline per event.
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
static inline double primitive(double x,double half,double edge){
    double u=min(abs(x),half);
    double r=max(u-(half-edge),0.);
    return copysign(u-r*r/(2*edge),x);
}
extern "C" void templates(int n,double *t,double *y,double *s,double cadence,double h,
    int l,double *centers,double *num,double *den){
    int a=0,b=0;
    for(int j=0;j<l;j++){
        double c=centers[j],tot=0,xt=0,xx=0,y0=0,xy=0;
        double v0=0,vx=0,vv=0,vy=0,wt=0;
        int left=0,right=0,inside=0;
        while(a<n&&t[a]<c-.60)a++;
        while(b<n&&t[b]<=c+.60)b++;
        num[j]=den[j]=0;
        for(int k=a;k<b;k++){
            double x=t[k]-c;
            left+=x<-.16;right+=x>.16;inside+=abs(x)<h*.5;
            double q=1/(s[k]*s[k]),f=y[k];
            tot+=q;xt+=q*x;xx+=q*x*x;y0+=q*f;xy+=q*x*f;
            if(abs(x)<(h+cadence)*.5){
                double v=(primitive(x+.5*cadence,.5*h,.04*h)-primitive(x-.5*cadence,.5*h,.04*h))/cadence;
                v0+=v*q;vx+=v*q*x;vv+=q*v*v;vy+=q*f*v;
            }
        }
        if(left<2||right<2||inside<1)continue;
        double inv=1/(tot*xx-xt*xt),a0=(xx*v0-xt*vx)*inv,a1=(tot*vx-xt*v0)*inv;
        num[j]=-vy+a0*y0+a1*xy;den[j]=max(0.,vv-a0*v0-a1*vx);
    }
}
extern "C" void surface(int n,double *num,double *den,double *ok,double step,int np,double *periods,double *out){
    vector<double> u(n),v(n),w(n),z(n);
    for(int j=0;j<np;j++){
        double p=periods[j]/step;
        int m=int(p+.5);
        fill_n(u.begin(),m,0);fill_n(v.begin(),m,0);fill_n(w.begin(),m,0);
        for(int e=0;;e++){
            int a=int(p*e+.5);
            if(a>=n)break;
            int b=min(m,n-a);
            #pragma omp simd
            for(int i=0;i<b;i++){
                u[i]+=num[a+i];v[i]+=den[a+i];w[i]+=ok[a+i];
            }
        }
        double best=0,worst=0;
        int keep=0;
        #pragma omp simd reduction(max:best) reduction(min:worst) reduction(+:keep)
        for(int i=0;i<m;i++){
            bool use=w[i]>=18;
            z[i]=use?u[i]/sqrt(max(v[i],1.e-18)):0.;
            keep+=use;
            best=max(best,z[i]);worst=min(worst,z[i]);
        }
        double *r=out+7*j;
        int positive=0,negative=0;
        for(int i=0;i<m;i++){
            if(z[i]==best)positive=i;
            if(z[i]==worst)negative=i;
        }
        r[0]=keep;
        r[1]=best;r[2]=positive;r[3]=w[positive];
        r[4]=worst;r[5]=negative;r[6]=w[negative];
    }
}
