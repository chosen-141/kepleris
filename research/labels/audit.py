"""Audit cycle tags using arithmetic alone. Do not import the fitted orbital models."""
import os,hashlib,requests,csv
from pathlib import Path
import numpy as np
from collections import defaultdict
root=Path(os.environ.get('W','/tmp/clock-labels'))
source='https://content.cld.iop.org/journals/1538-3881/167/1/18/revision2/ajad10aat%d_mrt.txt'
sha={4:'46ff6493c8e20db8a408251eb0aa93d6f3b644aeb1e6ec4a7c588b7cf152e6d0',5:'9697b1ba19728e2a48751e94a5343e7b0da211e486eb1a4758f4dbc248e44682'}
def data(j):
    p=root/f'final{j}'
    if not p.exists():
        root.mkdir(parents=True,exist_ok=True)
        r=requests.get(source%j,timeout=45);r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==sha[j]
        p.write_bytes(r.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha[j]
    groups=defaultdict(list)
    for i,line in enumerate(p.read_text().splitlines(),1):
        if not line.startswith('ECL-'):continue
        offset=0 if j==4 else 3
        d=line.split()
        row=[float(line[11:20]),float(line[28:33+offset]),float(line[34+offset:42+offset]),float(line[43+offset:51+offset])]
        assert row==[float(d[k])for k in [1,3,4,5]]
        groups[line[:10]].append([i,*row])
    return groups

def robust(x,y):
    i,j=np.triu_indices(len(y),1)
    k=x[i]!=x[j]
    slope=np.median((y[i[k]]-y[j[k]])/(x[i[k]]-x[j[k]]))
    return np.median(y-x*slope),slope

def audit():
    summaries=[];flags=[]
    for table in (4,5):
        for name,values in data(table).items():
            row,t,x,r1,r2=np.array(values).T
            y=t-r1;z=t-r2
            c,p=robust(x,y)
            delta=(y-c)/p-x
            good=abs(delta)<.02
            def predict(i):
                use=good.copy();use[i]=False
                q=np.polyfit(x[use],y[use],1)
                v=np.polyfit(x[use],z[use],2)
                shift=np.array([0.,-.5,.5])
                t1=(y[i]-np.polyval(q,x[i]+shift))*86400
                t2=(z[i]-np.polyval(v,x[i]+shift))*86400
                return [shift[abs(t1).argmin()],shift[abs(t2).argmin()],t1[0],t2[0],t1[abs(t1).argmin()],t2[abs(t2).argmin()]]
            out=np.array([predict(i)for i in range(len(y))])
            for i in np.where((np.abs(out[:,0:2])>0).any(axis=1)|(np.abs(out[:,2:4])>20).any(axis=1))[0]:
                flags.append([table,name,int(row[i]),t[i],x[i],*out[i]])
            summaries.append([table,name,len(values),int(np.sum(x%1==.5)),p,int(sum(~good)),sum(out[:,0]!=0),sum(out[:,1]!=0),*np.max(abs(out[:,2:]),axis=0)])
    for file,fields,result in [('summary','table id n halves period rough linear_flags quadratic_flags max_before1_s max_before2_s max_after1_s max_after2_s',summaries),('flags','table id line day cycle shift1 shift2 before1_s before2_s after1_s after2_s',flags)]:
        with open(file+'.csv','w') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow(fields.split())
            for row in result:writer.writerow([round(float(q),10) if isinstance(q,float)else q for q in row])
if __name__=='__main__':audit()
