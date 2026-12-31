from retrieve import *
def jobs():
    urls=[]
    for i,fmt in enumerate(['csv','votable','csv']):
        for k,v in sources.items():
            args=dict(ID='Gaia DR3 '+v,RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',FORMAT=fmt,DATA_STRUCTURE=('DATAMODEL_GAIA' if i==2 else 'DATAMODEL_STANDARD'),RELEASE='Gaia DR3',VALID_DATA='false')
            urls.append((k+'std'+str(i),'https://gea.esac.esa.int/data-server/data?'+urlencode(args)))
    return urls
if __name__=='__main__':run(jobs(),'epoch_sources')
