"""Resumable scoring of all published matches, including failed fits."""
from timing import *
from concurrent.futures import ProcessPoolExecutor
def one(args):
    n,r=args
    f=X/(n+'.timing')
    if not f.exists():
        d=pd.DataFrame(bins(n,r),columns=cols)
        d.to_csv(f,index=False,float_format='%.12g')
    d=pd.read_csv(f)
    return len(d),score(d,r) if len(d) else None
def main():
    d=pd.read_csv(X/'solutions.csv',index_col=0)
    items=[(n,r) for n,r in d.iterrows() if (X/(n+'-I.gz')).exists()]
    output=[];audit=[]
    with ProcessPoolExecutor(2)as pool:
        for (n,r),(count,v) in zip(items,pool.map(one,items,chunksize=5)):
            audit.append([n,r['list'],count,v is not None])
            if v:output.append(v)
    a=pd.DataFrame(audit,columns='name group timings scored'.split())
    a.to_csv('coverage.csv',index=False)
    q=pd.DataFrame(output)
    for j in range(0,len(q),280):q.iloc[j:j+280].to_csv('results_%d.csv'%(j//280),index=False,float_format='%.8g')
    print(len(a),a.timings.sum(),len(q))
    for k,b in q.groupby(['group','extra']):
        print(k,len(b),sum(b.orbit<b.line),b[['train_line','train_orbit','line','orbit','reverse']].median().round(2).tolist())
if __name__=='__main__':main()
