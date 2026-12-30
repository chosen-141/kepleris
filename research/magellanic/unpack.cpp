// One-pass reader for the published OGLE data tarballs. Emit compact records and offsets.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <zlib.h>
#include <stdexcept>
#include <vector>
#include <cmath>
using namespace std;
struct Point{int32_t t;int16_t m;int16_t s;};
static_assert(sizeof(Point)==8);
int main(int argc,char**argv){
 if(argc!=3)return 2;
 gzFile g=gzopen(argv[1],"rb"); if(!g)return 2;
 gzbuffer(g,1<<20);string out=argv[2];
 FILE* index=fopen((out+".csv").c_str(),"w");FILE* data=fopen((out+".bin").c_str(),"wb");
 if(!index||!data)return 2;
 fprintf(index,"band,name,start,n,minimum,maximum\n");
 long start=0;int nfiles=0;char h[513]={};vector<char> buf;
 vector<Point> entries;
 while(true){
    int n=gzread(g,h,512);if(n==0||!h[0])break;if(n!=512)throw runtime_error("truncated tar");
    string name(h);int size=strtol(h+124,nullptr,8),len=(size+511)&~511;
    if(size==0)continue;
    buf.resize(len+1);
    if(gzread(g,buf.data(),len)!=len)throw runtime_error("truncated file "+name);
    auto k=name.find("OGLE-");auto z=name.find(".dat",k);
    if(k==string::npos||z==string::npos)continue;
    char band=name[k-2];if(band!='I'&&band!='V')throw runtime_error(name);
    auto star=name.substr(k,z-k);
    buf[size]=0; char* p=buf.data();char* end=p+size;
    entries.clear();double lo=1e9,hi=-1e9;
    while(p<end){
        char* fin=(char*)memchr(p,'\n',end-p);if(!fin)fin=end;*fin=0;
        if(*p&&*p!='#'){
            char* e; double t=strtod(p,&e),m=strtod(e,&e),s=strtod(e,&e);
            if(t>2400000)t-=2450000;
            // Store times to 0.00001 d, magnitudes in mmag.
            if(!isfinite(t+m+s)||fabs(t)>21000||fabs(m)>32||fabs(s)>32||e==p){fprintf(stderr,"skipped %s %s\n",name.c_str(),p);p=fin+1;continue;}
            entries.push_back({(int32_t)lround(t*1e5),(int16_t)lround(m*1000),(int16_t)lround(s*1000)});
            lo=min(lo,t);hi=max(hi,t);
        }
        p=fin+1;
    }
    if(fwrite(entries.data(),sizeof(Point),entries.size(),data)!=entries.size())throw runtime_error("write failure");
    fprintf(index,"%c,%s,%ld,%zu,%.5f,%.5f\n",band,star.c_str(),start,entries.size(),lo,hi);
    start+=entries.size();nfiles++;
 }
 if(gzclose(g)!=Z_OK||fclose(data)||fclose(index))return 2;
 printf("%s %d series %ld epochs\n",argv[2],nfiles,start);fflush(stdout);
}
