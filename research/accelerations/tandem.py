"""Check for compensating delays of the two independent pairs. Exploratory."""
from fourdips import *
def run():
    data=[]
    for k,ell in [(2,True),(2,False),(3,True)]:
        t,y,s=series(NAME)
        for j in [(t>9700)&(t<10100),t>=10100]:
            for parts in (1,3,6):
                for h in np.array_split(np.flatnonzero(j),parts):
                    info=model(int(t[h].mean()),(t[h],y[h],s[h]),k,ell)
                    data.append(dict(parts=parts,**info))
    a=pd.DataFrame(data)
    a.to_csv('tandem.csv',index=False,float_format='%.10g')
    print(a[(a.k==2)&(a.ell==1)].round(4).to_string(index=False))
if __name__=='__main__':run()
