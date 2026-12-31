from prior_blg import *
def lookup(a):
    key,url=a
    p=V/key
    try:
        if not p.exists():
            r=requests.get(url,timeout=25,allow_redirects=False)
            if r.status_code!=200 or (not key.startswith('articles') and r.content.lstrip().startswith(b'<')):return [key,url,r.status_code,0,'']
            p.write_bytes(r.content)
        b=p.read_bytes()
        return [key,url,200,len(b),hashlib.sha256(b).hexdigest()]
    except Exception as e:return [key,url,0,0,'']
if __name__=='__main__':
    jobs=[]
    for fn,tags in [('second','001749 007178 004685 005656 007443 010263'),('bulgetargets','116892 197919 074538 139689')]:
        df=pd.read_csv(fn+'.csv',index_col=0)
        for n in tags.split():
            q=df[df.index.str.endswith(n)].iloc[0];ra=q.ra;dec=q.dec
            for label,catname in [('vsx','B/vsx/vsx'),('asas','II/366/catalog'),('tic','IV/39/tic82'),('eb','I/358/veb')]:
                jobs.append((n+'_cds'+label,'https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urlencode({'-source':catname,'-c':f'{ra} {dec:+}','-c.rs':35,'-out.max':40})))
            for name,baseurl,query in [
              ('gaia','https://gea.esac.esa.int/tap-server/tap/sync',f"SELECT TOP 100 source_id,ra,dec,phot_g_mean_mag,phot_variable_flag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.013)) ORDER BY phot_g_mean_mag"),
              ('sim','https://simbad.cds.unistra.fr/simbad/sim-tap/sync',f"SELECT TOP 40 main_id,ra,dec,otype,nbref FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.009))")]:
                jobs.append((n+'_db'+name,baseurl+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))))
    with ThreadPoolExecutor(3)as ex:
        u=list(ex.map(lookup,jobs))
    pd.DataFrame(u,columns='key url status bytes sha256'.split()).to_csv('db.csv',index=False)
