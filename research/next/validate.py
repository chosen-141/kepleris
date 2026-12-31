from gtiming import run,V
import numpy as np,pandas as pd
from scipy.stats import binomtest
import json
def score():
    a=pd.read_csv('gdsplit.csv',index_col=0).iloc[16:]
    t=pd.read_csv('reserved_time.csv')
    assert set(t.name)<=set(a.index)
    q=pd.read_csv('reserved_quality.csv')
    source=pd.read_csv(V/'used.tsv',sep='\t',names=['file','url','bytes','sha256'])
    source.to_csv('reserved_sources.csv',index=False)
    assert set(q.id+'.fits')==set(source[source.file.str.endswith('.fits')].file)
    summary=[];details=[]
    for ap,k in [(0,2),(0,3),(1,2),(3,2)]:
        b=t[(t.ap==ap)&(t['shape']==k)&t.good].set_index('name')
        for label in ['late','mid','early']:
            u=b[b.key==label]
            d=a[['ta','tb','sepa','sepb','D']].join(u[['time','gap','se','n']])
            d['available']=d.index.isin(t[t.key==label].name)
            d['pred']=d.sepb+(d.time-d.tb)*d.D/(d.tb-d.ta)
            d['trend_error']=abs(d.gap-d.pred);d['const_error']=abs(d.gap-d.sepb)
            d['ap']=ap;d['k']=k;d['window']=label
            details.append(d)
            s=d.dropna()
            if not len(s):continue
            win=(s.trend_error<s.const_error).sum()
            p=binomtest(win,len(s)).pvalue
            summary.append([ap,k,label,len(a),sum(d.available),len(s),win,s.trend_error.median(),s.const_error.median(),p])
        z=b.pivot_table(index='name',columns='key',values='gap').reindex(columns=['early','late']).dropna().join(a[['D']])
        if len(z):
            win=sum((z.late-z.early)*z.D>0)
            summary.append([ap,k,'sign',len(a),np.nan,len(z),win,np.nan,np.nan,binomtest(win,len(z)).pvalue])
    s=pd.DataFrame(summary,columns='ap k window selected available eligible wins median_trend median_static p_sign'.split())
    s.to_csv('reserved_results.csv',index=False,float_format='%.8g')
    pd.concat(details).query('ap==0 and k==2').to_csv('reserved_pairs.csv',float_format='%.8g')
    print(s.round(5).to_string(index=False))
    print(len(q),q.usable.sum(),q[q.usable].name.nunique(),len(t),len(t.name.unique()))
if __name__=='__main__':
    run(True);score()
