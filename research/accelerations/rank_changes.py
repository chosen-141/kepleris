"""Rank future follow-up from a single historical profile. Transfer across Clouds."""
import pandas as pd,numpy as np
from pathlib import Path
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score,roc_auc_score,brier_score_loss
def data():
    a=pd.concat([pd.read_csv(p) for p in sorted(Path('atlas').glob('width*.csv'))],ignore_index=True)
    a=a[~a.reversal].copy()
    a['size']=a.wp+a.wq
    a['ecc']=abs(a.early-.5)
    a['asym']=abs(a.w)
    a['depth']=a.depth1+a.depth2
    a['contrast']=abs(a.depth1-a.depth2)/a.depth
    a['cloud']=a.name.str[5:8]
    a['y']=(abs(a.late-a.early)>=.02).astype(int)
    a['disjoint']=(abs(a.late-a.sep3)>=.02).astype(int)
    a['region']=a.groupby(['cloud',np.floor(np.cos(np.radians(a.groupby('cloud').dec.transform('median')))*a.ra*2),np.floor(a.dec*2)]).ngroup()
    return a
def run():
    z=data()
    cols=['size','ecc','asym','depth','contrast','P']
    out=[];pred=[];drop=[]
    for cloud in ['SMC','LMC']:
        a=z[z.cloud!=cloud];t=z[z.cloud==cloud].copy().sort_values('name')
        scores={'width':t.asym.to_numpy(),'offset':t.ecc.to_numpy()}
        # The physical guide is qualitative. Width is not a calibrated radius.
        scores['tidal_proxy']=(t.asym*t['size']**5/t.P).to_numpy()
        for key,fields in [('profile',cols[:-1]),('full',cols)]:
            fit=HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=8,learning_rate=.055,l2_regularization=2,min_samples_leaf=35,early_stopping=False,random_state=410)
            fit.fit(a[fields],a.y)
            scores[key]=fit.predict_proba(t[fields])[:,1]
            if key=='full':
                rng=np.random.default_rng(9878)
                ap=average_precision_score(t.y,scores[key])
                for f in fields:
                    v=[]
                    for _ in range(16):
                        b=t[fields].copy();b[f]=rng.permutation(b[f].values)
                        v.append(ap-average_precision_score(t.y,fit.predict_proba(b)[:,1]))
                    drop.append(dict(test_cloud=cloud,feature=f,AP_drop=np.mean(v),sd=np.std(v)))
        for col in ('y','disjoint'):
            y=t[col].to_numpy()
            for k,s in scores.items():
                j=np.argsort(-s,kind='stable')
                h=int(np.ceil(len(t)*.1))
                out.append(dict(test_cloud=cloud,label=col,method=k,n=len(t),changes=y.sum(),prevalence=y.mean(),
                           auc=roc_auc_score(y,s),AP=average_precision_score(y,s),top100=int(y[j[:100]].sum()),top_n=h,hits=y[j[:h]].sum(),precision=y[j[:h]].mean(),recall=y[j[:h]].sum()/y.sum(),brier=brier_score_loss(y,s)if k in ('full','profile')else np.nan))
        t['score']=scores['full'];t['shape_score']=scores['profile']
        t['rank']=t.score.rank(method='first',ascending=False).astype(int)
        t['direction_hit']=(t.late-t.early)*t.w<0
        pred.append(t.sort_values('rank')[['name','rank','score','shape_score','y','disjoint','direction_hit','region']])
    r=pd.DataFrame(out)
    r.to_csv('ranking.csv',index=False,float_format='%.9g')
    pd.DataFrame(drop).to_csv('features.csv',index=False,float_format='%.8g')
    for i,x in zip(['SMC','LMC'],pred):
        for j in range(0,len(x),1700):x.iloc[j:j+1700].to_csv('atlas/rank_'+i+str(j//1700+1)+'.csv',index=False,float_format='%.9g')
    print(r[r.label=='y'].round(4).to_string(index=False))
if __name__=='__main__':run()
