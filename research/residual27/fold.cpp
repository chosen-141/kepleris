// Candidate phases are optimized only on the earlier observations.
#include <vector>
#include <algorithm>
#include <cmath>
extern "C" void search(int n,double *s,double *w,double dt,int np,double *per,double *out) {
 std::vector<double> a(4000),b(4000);
 for(int h=0;h<np;h++){
   double p=per[h]/dt;
   int bins=int(p);
   std::fill(a.begin(),a.begin()+bins,0.); std::fill(b.begin(),b.begin()+bins,0.);
   for(double t=0;t<n;t+=p){
     int i=int(t+.5),len=std::min(bins,n-i);
     for(int j=0;j<len;j++){a[j]+=s[i+j]; b[j]+=w[i+j];}
   }
   for(int k:{3,5,8}){
    double sum=0,wt=0;
    for(int j=0;j<bins+k-1;j++){
      int m=j>=bins?j-bins:j;
      sum+=a[m];wt+=b[m];
      if(j>=k){sum-=a[j-k];wt-=b[j-k];}
      if(j<k-1||wt<0.5*k*n/p)continue;
      double z=sum/std::sqrt(wt);
      int side=(z>0)?0:3;
      double *u=out+6*h+side;
      if(std::abs(z)>u[0]){u[0]=std::abs(z);u[1]=dt*(j-.5*(k-1));u[2]=dt*k;}
    }
   }
 }
}
