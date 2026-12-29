"""Historical and cross-night predictions for the faint component at KIC 2569880."""
import pandas as pd,numpy as np
from pathlib import Path
def main():
    a=pd.read_csv('curves.csv')
    rows=[];pp=[]
    for label,s in [('griz',a[a.b!='u']),('gr',a[a.b.isin(['g','r'])]),('all',a)]:
        for v in ['contrast','ap','light']:
            for which in ['all','preKepler','sinceKepler']:
                d=s if which=='all' else s[(s.bk<131) if which=='preKepler' else (s.bk>=131)]
                g=d.groupby('b')
                x=(d.loss-g.loss.transform('mean')).to_numpy()
                y=(d[v]-g[v].transform('mean')).to_numpy()
                rows.append([label,v,which,len(d),d.night.nunique(),-x@y/(x@x),-np.corrcoef(x,y)[0,1]])
            for rule in ['night','chronology']:
                for q in s.night.unique() if rule=='night' else [131]:
                    tr=s[(s.night!=q)if rule=='night' else (s.bk<q)]
                    test=s[(s.night==q)if rule=='night' else (s.bk>=q)]
                    for b,vs in test.groupby('b'):
                        t=tr[tr.b==b]
                        if len(t)<4 or np.ptp(t.loss)<.1:continue
                        fit=np.polyfit(t.loss,t[v],1)
                        rm0=(vs[v]-t[v].mean())**2
                        rm1=(vs[v]-np.polyval(fit,vs.loss))**2
                        for i,u,w in zip(vs.id,rm0,rm1):
                            pp.append([label,v,rule,q,b,i,len(t),fit[0],u,w])
    pd.DataFrame(rows,columns='passbands metric subset n nights loss r'.split()).to_csv('historical.csv',index=False,float_format='%.9g')
    p=pd.DataFrame(pp,columns='passbands metric rule left_out band id ntraining slope base model'.split())
    g=p.groupby(['passbands','metric','rule']).agg(n=('id','size'),blocks=('left_out','nunique'),base=('base','sum'),model=('model','sum'))
    g['gain']=1-g.model/g.base
    g.to_csv('forecast.csv',float_format='%.9g')
    p[p.passbands=='griz'].to_csv('predictions.csv',index=False,float_format='%.9g')
    print(g.loc['griz'].round(5))
if __name__=='__main__':main()
