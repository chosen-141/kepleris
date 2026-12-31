"""Check the Gaia DR3 fitted inner periods against OGLE timing curves and actual Gaia cadence."""
from pathlib import Path
import os,csv,math
import numpy as np
X=Path(os.environ['X'])
def read(f):return list(csv.DictReader(open(f)))
def run():
 output=[];controls=[]
 for r in read('detail.csv'):
    if r['service']!='vari_eclipsing_binary':continue
    if r['items']!='2':continue
    sid=r['token']
    dr=[z.split(',') for z in r['summary'].split(' | ')]
    a=dict(zip(*dr))
    x=np.array([[float(h[k]) for k in ['g_transit_time','g_transit_mag','g_transit_flux_over_error']]for h in read(X/(sid+'-epoch')) if h['variability_flag_g_reject']=='false' and h['rejected_by_photometry']=='false' and h['g_transit_mag']])
    t,m,sig=x.T
    f=float(a['frequency']);phase=(t-float(a['reference_time']))*f
    def model(p):
        y=0
        for i in [1,2]:
            key='geom_model_gaussian'+str(i)+'_'
            y+=float(a[key+'depth'])*np.exp(-.5*(((p-float(a[key+'phase'])+.5)%1-.5)/float(a[key+'sigma']))**2)
        return y
    y=model(phase)
    d=(model(phase+.00001)-model(phase-.00001))/.00002
    resid=m-y-float(a['geom_model_reference_level'])
    t=t+5197.5-67.184/86400.
    for q in read('../clocktest/cloud_models.csv'):
        if not q['name'].endswith(r['field'][-5:]):continue
        T,P,b,c,h=[float(q[k]) for k in ['T','P','slope','cos','sin']]
        z=(t-6500)/3652.5
        shift=b*z
        if T>0:
            angle=2*np.pi*(t-6500)/T
            shift+=c*np.cos(angle)+h*np.sin(angle)
        if T<0:shift+=c*z*z
        for mode,w in [('uniform',np.ones(len(t))),('gradient',d**2),('weighted',d**2*sig**2)]:
            line=np.polyfit(t-np.mean(t),shift,1,w=np.sqrt(w))
            apparent=1/(1/P-line[0])
            curvature=shift-np.polyval(line,t-np.mean(t))
            delta=model(phase-curvature)-y
            rms=lambda a:np.sqrt(np.mean(a*a))
            if T>0:
                def residuals(ang):
                    delays=b*z+c*np.cos(ang[:,None]+angle)+h*np.sin(ang[:,None]+angle)
                    dt=t-np.average(t,weights=w)
                    rates=delays@(w*dt)/(w@dt**2)
                    return (1/f-1/(1/P-rates))*86400
                drifts=residuals(np.arange(3600)*2*np.pi/3600)
                assert abs(drifts[0]-(1/f-apparent)*86400)<1e-6
                controls.append([r['field'],mode,drifts[0],np.min(drifts),np.max(drifts),len(drifts),sum(abs(drifts)<=abs(drifts[0])+1e-10),sum(abs(drifts)<=float(a['frequency_error'])/f**2*86400)])
            output.append([r['field'],sid,len(t),q['model'],mode,P,1/f,float(a['frequency_error'])/f**2*86400,apparent,(1/f-apparent)*86400,np.corrcoef(y,m)[0,1],rms(resid),rms(resid-delta),np.ptp(curvature)])
 with open('orientations.csv','w',newline='')as g:
    w=csv.writer(g,lineterminator='\n')
    w.writerow('field weights observed_sec minimum_sec maximum_sec total within_observed within_formal'.split())
    w.writerows(controls)
 with open('periods.csv','w',newline='')as g:
    w=csv.writer(g,lineterminator='\n')
    w.writerow('field source_id n model weights OGLE_day Gaia_day Gaia_formal_sec apparent_day residual_sec Gaia_corr Gaia_rms corrected_rms phase_range'.split())
    w.writerows(output)
if __name__=='__main__':run()
