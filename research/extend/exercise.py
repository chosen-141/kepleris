"""Anonymize two catalogue examples and keep the unseen seasons out of the lab."""
from stars import curve,cat,np,pd
from plots import panels,save
from glob import glob
rows=[]
for ax,key,tag in zip(panels(),'AB',['194769','268742']):
    name='OGLE-BLG-ECL-'+tag
    r=cat('blg').loc[name]
    t,m,e=curve(name,3)
    y=m-np.median(m)
    p=((t-r.E)/r.P+.17)%1
    a=pd.DataFrame(dict(phase=p,mag=y))
    v=a.groupby((p*160).astype(int)).median().reset_index(drop=True)
    v.insert(0,'sample',key)
    rows.append(v)
    ax.set_title('Sample '+key)
    ax.scatter(v.phase,v.mag,color='#087e79',s=12)
    ax.set_xlabel('Fraction of a cycle');ax.set_ylabel('Magnitude change');ax.invert_yaxis()
    print(tag,r.P,len(t),v.nlargest(4,'mag').round(4).to_string(index=False))
save('practice')
pd.concat(rows).to_csv('practice.csv',float_format='%.6g',index=False)
a=pd.concat([pd.read_csv(p) for p in glob('season_*.csv')])
a=a[(a.name=='OGLE-BLG-ECL-132814')&a.era.isin(['3I','4I'])].sort_values('day')[['day','delay','error']]
a.iloc[:-5].to_csv('blind.csv',index=False);a.iloc[-5:].to_csv('reveal.csv',index=False)
