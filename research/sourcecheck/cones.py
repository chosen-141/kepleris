from retrieve import *
def jobs():
    urls=[]
    for center,ra,dec in [('1749',160.95058,-63.026167),('5881',164.63467,-60.730389)]:
        for size in [.004,.009]:
            q=f"SELECT TOP 150 source_id,ra,dec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,parallax,parallax_error,pmra,pmdec,has_epoch_photometry,phot_variable_flag,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,astrometric_excess_noise,phot_bp_rp_excess_factor,duplicated_source FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{size})) ORDER BY phot_g_mean_mag"
            urls.append((center+'dr'+str(size),gaia(q)))
        for tag,table in [('eb','vari_eclipsing_binary'),('summary','vari_summary')]:
            q=f"SELECT TOP 50 a.* FROM gaiadr3.{table} AS a JOIN gaiadr3.gaia_source AS b USING (source_id) WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{ra},{dec},0.01))"
            urls.append((center+'cone'+tag,gaia(q)))
        q=f"SELECT TOP 50 main_id,ra,dec,otype,nbref FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.012))"
        urls.append((center+'simbad','https://simbad.cds.unistra.fr/simbad/sim-tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))))
    return urls
if __name__=='__main__':run(jobs(),'cone_sources')
