from epoch import *
for k,p,t0 in [(2075040507634500096,1.24146,132.107),(2076743238839505792,2.84576,134.272),(2102116462505150336,36.9772,133.623)]:
 d=pd.read_csv(C/f'g{k}',sep='\t',comment='#',dtype=str).iloc[2:].apply(pd.to_numeric,errors='coerce')
 d['bk']=d.TimeG+364.5
 d['ph']=((d.bk-t0)/p+.2)%1-.2
 d['other']=d.bk%collect().query('source==@k0',local_dict={'k0':str(k)}).period.iloc[0]
 print(k,len(d),d.Gmag.median())
 print(d.nlargest(8,'Gmag')[['bk','Gmag','e_FG','ph','other','noisyFlag']].round(4).to_string(index=False))
print(d.columns[24:])
