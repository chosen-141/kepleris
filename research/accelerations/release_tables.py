"""Separate survey diagnostics by stage and store compact, reviewable tables."""
from refit import *
def emit(b,name,rows=460):
    for i,j in enumerate(range(0,len(b),rows)):
        b.iloc[j:j+rows].to_csv('atlas/'+name+str(i+1)+'.csv',index=False,float_format='%.9g')
def run():
    Path('atlas').mkdir(exist_ok=True)
    a,b=select()
    x,ok=summary()
    screen=a.reset_index()[['name','n0','n1','dp','dq','rank','weak']].copy()
    screen['status']=np.select([screen.name.isin(ok.index),screen.name.isin(x.index)],['kept','refit'],'screened')
    emit(screen,'screen',1550)
    emit(x.reset_index()[['name','change','weight','strength','strength2','common','coverage','coverage2','bound','bound2','ok','ok2','se','se2']],'fit',850)
    for key in ('bridge','changing'):
        emit(pd.read_csv(C/(key+'.csv')),key,470)
    print('Triage',len(a),len(b),len(ok))
    for z in (a,b,ok):
        print('Known flags',sum(z.note=='apsidal motion'))
    print('OG union',len(set(a.index)|set(pd.read_csv('population.csv').name)|set(pd.read_csv('waveforms.csv').name)))
    print('Kepler',len({9146018}|set(pd.read_csv('../orbits/manifest.csv').kic)|set(pd.read_csv('../k100/inventory.csv').kic)|set(pd.concat([pd.read_csv('../confirm192/inputs/control'+str(i)+'.csv') for i in (0,1)]).kic)))
if __name__=='__main__':run()
