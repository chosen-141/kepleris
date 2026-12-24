"""Conditional cross-block transfer of specific line combinations."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from modes import ROOT,data,basis,projection,refine


def transfer(train,test,ff,k,alt):
    nuisance=np.delete(ff,k)
    projections=[]
    for table in (train,test):
        X = basis(table[:,0],nuisance)
        columns = np.column_stack([table[:,1],basis(table[:,0],alt)[:,1:]])
        projections.append(columns-X@projection(X,columns))
    y = projections[1][:,0]
    rows=[]
    for j,freq in enumerate(alt):
        design=projections[0][:,[1+j,1+j+len(alt)]]
        beta=projection(design,projections[0][:,0])
        pred=projections[1][:,[1+j,1+j+len(alt)]]@beta
        rows.append(dict(freq=freq,train_amp=np.linalg.norm(beta),
                         no_line_rms=np.std(y),frozen_rms=np.std(y-pred)))
    return rows


def run(cache,out):
    K=data(cache)
    f=pd.read_csv(out/"lines.csv").freq.to_numpy()[:44]
    rows=[]
    for part in (True,False):
        m=(K[:,3]<=9)==part
        train,test=K[m],K[~m]
        ff,_=refine(train[:,0],train[:,1],train[:,3],f)
        for i,j,k in [(35,16,3),(31,33,0)]:
            alt=np.array([ff[k],ff[i]-ff[j]])
            for mode,row in zip(("reference","difference"),transfer(train,test,ff,k,alt)):
                rows.append(dict(train="Q0-9" if part else "Q10-17",k=k,method=mode,**row))
    d=pd.DataFrame(rows)
    print(d.to_string(index=False))
    d.to_csv(out/"forecast.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache",type=Path)
    ap.add_argument("--output",type=Path,default=ROOT)
    a=ap.parse_args()
    run(a.cache,a.output)
