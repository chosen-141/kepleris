// Local exposure-integrated matched filter. Median noise calibration is in scan.py.
#include <cmath>
#include <algorithm>
#include <array>
#include <vector>
using namespace std;

inline double primitive(double x) {
    const double a = min(abs(x), .5);
    const double b = max(a-.40,0.);
    return copysign(a-5*b*b,x);
}

extern "C" void local(
    int n, double *t, double *f, double *g, double step, double duration,
    int m, double *centres, double *ans) {
    int a=0,b=0;
    const double k=duration/step, hw=.5/k;
    for (int i=0;i<m;i++) {
        double c=centres[i];
        while(a<n && t[a]<c-1.8*duration) a++;
        while(b<n && t[b]<=c+1.8*duration) b++;
        if(b-a<1.85*k) continue;
        int nc=0,nl=0,nr=0;
        double w0=b-a,w1=0,w2=0,w3=0,w4=0;
        double p0=0,p1=0,p2=0,s0=0,s1=0,s2=0;
        double v0=0,v1=0,v2=0,vv=0,vp=0,vs=0;
        for(int j=a;j<b;j++) {
            double x=(t[j]-c)/duration,x2=x*x;
            w1+=x; w2+=x2; w3+=x*x2; w4+=x2*x2;
            p0+=f[j];p1+=x*f[j];p2+=x2*f[j];
            s0+=g[j];s1+=x*g[j];s2+=x2*g[j];
            nc+=abs(x)<.5;
            nl+=x<-.67;
            nr+=x>.67;
            if(abs(x)<=.5+hw) {
                double w=(primitive(x+hw)-primitive(x-hw))*k;
                v0+=w;v1+=x*w;v2+=x2*w;vv+=w*w;
                vp+=w*f[j];vs+=w*g[j];
            }
        }
        if(nc<.55*k || nl<.40*k || nr<.40*k) continue;
        // Eliminate the columns [1, x, x^2].
        const double aa=w2*w4-w3*w3,ab=w2*w3-w1*w4,ac=w1*w3-w2*w2;
        const double bb=w0*w4-w2*w2,bc=w1*w2-w0*w3,cc=w0*w2-w1*w1;
        const double inv=1/(w0*aa+w1*ab+w2*ac);
        double r0=(aa*v0+ab*v1+ac*v2)*inv;
        double r1=(ab*v0+bb*v1+bc*v2)*inv;
        double r2=(ac*v0+bc*v1+cc*v2)*inv;
        double den=vv-r0*v0-r1*v1-r2*v2;
        if(den<.10*k)continue;
        ans[3*i]=(r0*p0+r1*p1+r2*p2-vp)/den;
        ans[3*i+1]=(r0*s0+r1*s1+r2*s2-vs)/den;
        ans[3*i+2]=sqrt(den);
    }
}

struct Score {
    int n=0,positive=0;
    double numerator=0,denom=0,peak=0,pwt=0,ap=0;
    inline void add(double z,double sap,double weight){
        n++;
        positive+=z>0;
        numerator+=z*weight;
        ap+=sap*weight*weight;
        denom+=weight*weight;
        if(z>peak){peak=z;pwt=weight;}
    }
    double total() const{return n ? numerator/sqrt(denom):0.;}
    double drop() const{return n>=2 && denom>pwt*pwt ? (numerator-peak*pwt)/sqrt(denom-pwt*pwt) : 0.;}
    double rank() const{return min(total(),drop()+2.5);}
    void record(double *x){
        x[0]=n;x[1]=positive;x[2]=total();x[3]=drop();x[4]=peak;
        x[5]=n?numerator/denom:0;
        x[6]=n?ap/denom:0;
    }
};

struct Result{
    double rank=0,t=0,p=0;
    Score tr,test;
};
extern "C" long long pairs(
    int n,double *t,double *z,double *s,double *wt,int m,int *ids,int sign,
    double dt, double cut,int keep,double *result) {
    // Each seed pair determines spacing for every admissible integer cycle count.
    const double t0=t[0];
    long long ntried=0;
    vector<Result> top(keep);
    double low=2.;
    for(int i=0;i<m;i++) {
        const double u=t[ids[i]];
        if(u>=cut)break;
        for(int j=i+1;j<m;j++){
            const double v=t[ids[j]];
            if(v>=cut)break;
            const double diff=v-u;
            for(int cycles=1;cycles*40.<=diff;cycles++){
                const double p=diff/cycles;
                if(p>1350.)continue;
                ntried++;
                Score a,b;
                double start=u-p*floor((u-t0+.5*dt)/p);
                for(double tx=start;tx<=t[n-1]+dt*.5;tx+=p){
                    int id=int((tx-t0)/dt+.5);
                    if(id<0 || id>=n || wt[id]==0)continue;
                    (tx<cut?a:b).add(sign*z[id],sign*s[id],wt[id]);
                }
                if(a.n<2)continue;
                double q=a.rank();
                if(q<=low)continue;
                int d=keep-1;
                for(int x=0;x<keep;x++){
                    if(abs(p-top[x].p)<.002*p){d=x;break;}
                }
                if(top[d].rank>=q)continue;
                top[d]={q,u,p,a,b};
                while(d>0 && top[d].rank>top[d-1].rank) {swap(top[d],top[d-1]);d--;}
                low=max(2.,top.back().rank);
            }
        }
    }
    for(int i=0;i<keep;i++){
        double *r=result+17*i;
        Result &a=top[i];r[0]=a.rank;r[1]=a.t;r[2]=a.p;a.tr.record(r+3);a.test.record(r+10);
    }
    return ntried;
}
