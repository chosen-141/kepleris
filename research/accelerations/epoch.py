from obtain import *
source='4652155468034535168'
def query():
    for k in ['vari_eclipsing_binary','vari_classifier_result','vari_summary','vari_long_period_variable']:
        q='SELECT * FROM gaiadr3.'+k+' WHERE source_id='+source
        yield k,'https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    for k in ['CSV','VOTABLE']:
        yield k+'ep','https://gea.esac.esa.int/data-server/data?'+urlencode(dict(RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',ID=source,RELEASE='Gaia DR3',DATA_STRUCTURE='INDIVIDUAL',FORMAT=k))
    yield 'cdsepoch','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':'I/355/epphot','Source':source,'-out.max':1000})
if __name__=='__main__':
    for pair in query():
        fetch(pair);time.sleep(1)
