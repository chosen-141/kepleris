"""Count distinct catalogue identifiers and instrument series, avoiding repeated fits."""
from stars import *
def run():
    census=[]
    for field in ['gd','blg']:
        total=set();actual=set();fit=set()
        for v in ([2,3,4] if field=='gd' else [2,3]):
            a=diag(field,v)
            full=np.maximum(a.amp0,a.amp1)>0
            fit.update(a.name[full])
            if field=='blg' and v==3:
                b=pd.read_csv(path(field,v)+'.stats');n=b.n
            else:b=a;n=a.n0+a.n1
            k=n>=2
            total.update(b.name);actual.update(b.name[k])
            census.append([field,v,len(b),b.name.nunique(),int(n.sum()),sum(k),b.name[k].nunique(),sum(full),a.name[full].nunique(),len(total),len(actual),len(fit)])
    d=pd.DataFrame(census,columns='sky phase series ids measurements two two_ids periodic periodic_ids cumulative_ids cumulative_two cumulative_periodic'.split())
    print(d.to_string(index=False))
    d.to_csv('census.csv',index=False)
if __name__=='__main__':run()
