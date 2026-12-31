from retrieve import *
def jobs():
    urls=[]
    for k,v in list(sources.items())[:2]:
        for i,args in enumerate([dict(ID='Gaia DR3 '+v,RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',FORMAT='csv',DATA_STRUCTURE='COMBINED',RELEASE='Gaia DR3',VALID_DATA='true'),dict(ID=v,RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',FORMAT='csv',DATA_STRUCTURE='INDIVIDUAL',RELEASE='Gaia DR3',VALID_DATA='true'),dict(ID='Gaia DR3 '+v,RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',FORMAT='votable',DATA_STRUCTURE='INDIVIDUAL',RELEASE='Gaia DR3',VALID_DATA='true')]):
            urls.append((k+'dl'+str(i),'https://gea.esac.esa.int/data-server/data?'+urlencode(args)))
        urls.append((k+'viz','https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urlencode({'-source':'I/355/epphot','Source':v})))
        urls.append((k+'viza','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':'I/355/epphot','Source':v})))
    return urls
if __name__=='__main__':run(jobs(),'datalink_sources')
