"""Compare archival Gaia measurements with both published Gaia solution and prior OGLE model."""
from analysis import read,calc
from data import *
import sys
sys.path.extend(['../next','../accelerations','../magellanic','../../src'])
from disks import visible

def phase(x,c):return ((x-c+.5)%1)-.5
def model(t,r):
    u=(t+88/86400-5197.5-r.reference_time)*r.frequency
    y=r.geom_model_gaussian1_depth*np.exp(-.5*(phase(u,r.geom_model_gaussian1_phase)/r.geom_model_gaussian1_sigma)**2)
    y+=r.geom_model_gaussian2_depth*np.exp(-.5*(phase(u,r.geom_model_gaussian2_phase)/r.geom_model_gaussian2_sigma)**2)
    # DR3 reports peak-to-peak cosine amplitude
    y+=.5*r.geom_model_cosine_half_period_amplitude*np.cos(4*np.pi*(u-r.geom_model_cosine_half_period_phase))
    return 1-10**(-.4*y)
def make():
    z=pd.read_csv('../next/reversal_models.csv',index_col='mode')
    r=pd.read_csv(W/'5881eb').iloc[0]
    results=[];detail=[]
    for tag in ['5881','near']:
        for band in ['g','bp','rp']:
            t,y,e=read(tag,band)
            x=((t-10000.1698)/1.8191424)%1
            g=model(t,r);cols={'Gaia':g}
            for k in ['base','early','fixed','long','short']:
                a=z.loc[k]
                b=a['b a e w U i R A B quad'.split()].to_numpy(float)
                h=visible(t,x,b,a.ratio,a.limb)
                cols[k]=h
            for name,v in cols.items():
                results.append([tag,band,name,*calc(t,y,[v]),np.corrcoef(y,v)[0,1],np.std(y-v)])
            for name,order in [('add_gaia',['base','Gaia']),('add_ogle',['Gaia','base'])]:
                results.append([tag,band,name,*calc(t,y,[cols[k] for k in order]),np.nan,np.nan])
            for h in zip(t,x,y,e,g,cols['base'],cols['early']):
                detail.append([tag,band,*h])
    names='tag band model n blocks raw_rms rms cv_rms scale se score correlation rms_at_unit_scale'.split()
    a=pd.DataFrame(results,columns=names)
    a.to_csv('reversal_check.csv',index=False,float_format='%.9g')
    pd.DataFrame(detail,columns='tag band time phase loss error gaia ogle early'.split()).to_csv('reversal_detail.csv',index=False,float_format='%.10g')
    print(a.query("band=='g'").round(4).to_string(index=False))
if __name__=='__main__':make()
