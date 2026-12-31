"""Post hoc recovery of off-centre timing solutions."""
from gaps import fit,names,data,clean,cat,np,pd
a=pd.read_csv('gaps.csv')
for n in names:
    c=cat(n)
    for band,t,y,e in data(n):
        t,y,w=clean(t,y,e)
        if len(t)<100:continue
        p=((t-c.E)/c.P)%1
        for j,r in a[(a.target==n)&(a.band==band)&(a.part==0)].iterrows():
            g=fit(t,y,w,p,.5,r.form,True)
            a.loc[j,'success':'sn2']=g
a[a.part==0].to_csv('wide.csv',index=False,float_format='%.8g')
