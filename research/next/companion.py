"""Gaia DR3 and independent catalogue queries on the two follow-up fields."""
from db import *
def run():
    jobs=[]
    for key,ra,dec in [('005881',164.63467,-60.730389),('001749',160.95058,-63.026167)]:
        for tag,src in [('gaia','I/355/gaiadr3'),('vsx','B/vsx/vsx'),('gaiaeb','I/358/veb'),('tic','IV/39/tic82')]:
            opts={'-source':src,'-c':f'{ra} {dec:+}','-c.rs':23,'-out.max':100,'-sort':'_r','-out.add':'_r'}
            jobs.append((key+'_'+tag+'_followup','https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urlencode(opts)))
        query=f"SELECT TOP 150 Source,RA_ICRS,DE_ICRS,Gmag FROM \"I/355/gaiadr3\" WHERE 1=CONTAINS(POINT('ICRS',RA_ICRS,DE_ICRS),CIRCLE('ICRS',{ra},{dec},0.006))"
        jobs.append((key+'_viztap','https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))))
    with ThreadPoolExecutor(2) as workers:
        data=list(workers.map(lookup,jobs))
    pd.DataFrame(data,columns='key url status bytes sha256'.split()).to_csv('followup_search.csv',index=False)
if __name__=='__main__':run()
