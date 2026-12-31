"""Compare new TESS sectors to frozen fits. Do not reuse the first set for scores."""
from final_space import *

def main():
    first=pd.read_csv('cloud_tess.csv')

    # Identical calculation for both samples.
    import final_space
    final_space.run('all_tess.csv')
    a=pd.read_csv('all_tess.csv')
    f=first.set_index(['name','sector','aperture'])
    b=a.set_index(['name','sector','aperture'])
    assert np.allclose(f,b.loc[f.index],rtol=1.e-5,atol=1.e-7)
    later=b.drop(f.index).reset_index()
    later.to_csv('second_tess.csv',index=False)
    rows=[]
    for label,d in [('initial',first),('additional',later)]:
        for (n,j),g in d.groupby(['name','aperture']):
            rows.append([label,n,j,len(g),g.n.sum(),sum(g.cycle>g.line),sum(g.cycle>g.quad),(g.cycle-g.line).median(),(g.cycle-g.quad).median(),g.cycle.median(),sum(g.peak<22),abs(g.offset).median()])
    z=pd.DataFrame(rows,columns='sample name aperture sectors cadences wins_line wins_quad gain_line gain_quad corr near median_offset'.split())
    z.to_csv('holdout.csv',index=False,float_format='%.9g')
    print(z[z.aperture==0].round(5).to_string(index=False))
if __name__=='__main__':main()
