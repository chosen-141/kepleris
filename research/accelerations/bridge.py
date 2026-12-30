"""Measure third-epoch predictions and eclipse motion across the preliminary sample."""
from refit import *
from inventory import oldcat,xyz
def oldremarks():
    marks={}
    for c in ('lmc','smc'):
        for line in (C/(c+'_3_remarks.txt')).read_text().splitlines():
            if line.startswith('OGLE-'):marks[line.split()[0]]=line[18:].strip()
    return marks
def windowfit(r):
    n=r.Index
    output=[]
    # Re-detect both dips within each time and filter interval.
    for label,d in windows(n):
        if label not in ('early','late') and len(d[0])<85:continue
        p,q=peaks(*d,r.P,r.E)[:,0]
        for k,smooth in ([(2,1),(3,3)] if label in ('early','late') else [(2,1)]):
            g=fit(d,r.P,r.E,p,q,k,smooth)
            good=(g['coverage']>=4 and not g['bound'] and g['ok'] and g['se']<.018 and min(g['loss1'],g['loss2'])>1.3*g['noise'])
            output.append(dict(name=n,block=label,model=k,accept=good,**g))
    return output
def test():
    a,b=summary();marks=oldremarks()
    j=oldcat()
    b=b.join(j,on='old')
    b['dist']=np.linalg.norm(xyz(b.ra,b.dec)-xyz(b.ra0,b.dec0),axis=1)*206264.806
    b['older']=b.old.map(marks).fillna('')
    with mp.get_context('fork').Pool(3)as pool:
        out=sum(pool.map(windowfit,[pd.Series(r._asdict()) for r in b.itertuples()]),[])
    u=pd.DataFrame(out)
    for k in [2,3]:
        for v in sorted(u[u.model==k].block.unique()):
            part=u[(u.model==k)&(u.block==v)]
            part.to_csv('bridge'+str(k)+'_'+v+'.csv',index=False,float_format='%.9g')
    res=[]
    for n,r in b.iterrows():
        x=u[(u.name==n)&u.accept]
        ans=dict(name=n,old=r.old,dist=r.dist,note=r.note,older=r.older,early=r.sep,late=r.sep2,delta=r.change,weight=r.weight,baseline=r.t2-r.t)
        q=x[x.model==3].set_index('block')
        if len(q)==2:
            ans['other']=q.loc['late'].sep-q.loc['early'].sep
        else:ans['other']=np.nan
        ans['stable']=abs(ans['other']-r.change)<=.006
        for tag in ('3I','gap','4V','3V'):
            if tag[0]=='3' and not r.dist<1:continue
            q=x[(x.model==2)&(x.block==tag)]
            if not len(q):continue
            row=q.iloc[0]
            ans[tag]=row.sep
            ans[tag+'err']=row.se
            ans[tag+'pred']=r.sep+r.change*(row.t-r.t)/(r.t2-r.t)
            ans[tag+'better']=abs(row.sep-ans[tag+'pred'])<abs(row.sep-r.sep2)
            if tag=='3I':
                ans['back']=np.sign(r.change)*(r.sep-row.sep)
                ans['backscore']=ans['back']/np.sqrt(row.se**2+r.se**2+.003**2)
                ans['forward']=r.sep+(r.sep-row.sep)*(r.t2-r.t)/(r.t-row.t)
                ans['beats_early']=abs(ans['forward']-r.sep2)<abs(r.change)
        res.append(ans)
    tab=pd.DataFrame(res)
    tab.to_csv(C/'bridge.csv',index=False,float_format='%.9g')
    print(tab.groupby('stable').size())
    for k in ['3I','gap','4V','3V','beats_early']:
        if k not in tab:continue
        use=tab[tab.stable & tab[k].notna()]
        print(k,len(use),(use[k+'better' if k!='beats_early'else k]==True).sum())
    print('extended',sum(tab.stable&(tab.backscore>3)))
if __name__=='__main__':test()
