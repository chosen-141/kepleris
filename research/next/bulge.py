"""Stream all bulge III measurements. Keep bright eclipse candidates for detailed comparisons."""
from collect import *
text=Path('../magellanic/unpack.cpp').read_text()
text='#include <fstream>\n#include <sstream>\n#include <unordered_map>\n'+text
text=text.replace('while(true){','''unordered_map<string,bool> keep;
 ifstream cat(string(getenv("V"))+"/blg_ecl.dat");
 string line;
 while(getline(cat,line)){
    string name,mi,mv,P,E,dep;
    stringstream in(line);in>>name>>mi>>mv>>P>>E>>dep;
    keep[name]=(atof(mi.c_str())>9 && atof(mi.c_str())<16.25 && atof(dep.c_str())>.09);
 }
 FILE* stats=fopen((out+".stats").c_str(),"w");
 fprintf(stats,"name,band,n,mean,rms,first,last\\n");
 while(true){''')
text=text.replace('if(fwrite(entries','''double sum=0,sum2=0;int ok=0;
    for(auto z:entries)if(z.m>9000&&z.m<25000&&z.s>0&&z.s<=300){
      double m=z.m*.001;sum+=m;sum2+=m*m;ok++;
    }
    double v=sum/max(1,ok);
    fprintf(stats,"%s,%c,%d,%.5f,%.5f,%.3f,%.3f\\n",star.c_str(),band,ok,v,sqrt(max(0.,sum2/max(1,ok)-v*v)),lo,hi);
    if(!keep[star]||band!='I'||ok<100)continue;
    if(fwrite(entries''')
(cache/'bulge.cpp').write_text(text)
subprocess.run(['g++','-std=c++17','-O3',cache/'bulge.cpp','-lz','-o',cache/'bulge'],check=True)
exec(Path('collect.py').read_text().split("if __name__")[0].replace("cache/'unpack'","cache/'bulge'"))
get('blg_phot_ogle3.tar.gz')
