"""Check whether other strong oscillation frequencies explain a residual BLS period."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.signal import find_peaks
from astropy.timeseries import LombScargle
from kepleris.preprocessing.curves import read
from kepleris.validation.nulls import paired

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    root=p.parse_args().root
    data=pd.read_csv(root/'survey.csv')
    focus=paired(data[data.stage=='residual']).id
    rows=[]
    for r in data[(data.stage=='residual')&data.id.isin(focus)].itertuples():
        _,(t,f,*_)=read(root/'catalog'/r.file)
        freq,power=LombScargle(t,f).autopower(minimum_frequency=.1,maximum_frequency=24,samples_per_peak=12)
        peaks=find_peaks(power,distance=18)[0]
        for rank,j in enumerate(peaks[np.argsort(power[peaks])[::-1][:8]],1):
            ratio=freq[j]*r.period
            rows.append(dict(id=r.id,segment=r.segment,rank=rank,period_d=1/freq[j],power=power[j],
                             ratio=ratio,near_integer=abs(ratio-round(ratio))<.01 and ratio>1.5))
    pd.DataFrame(rows).to_csv('results/harmonics.csv',index=False,float_format='%.8g')
if __name__=='__main__':
    main()
