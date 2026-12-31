"""Recover earlier published tables or author material, keeping HTTP evidence."""
import os
os.environ['W']=os.environ['X']
from references import run
if __name__=='__main__':
    jobs=[]
    for j,(key,code,id) in enumerate([('stz592','485/2562','1903.00674'),('stab2931','509/246','2110.02391')]):
        jobs+=[('doi'+str(j),'https://doi.org/10.1093/mnras/'+key),('pre'+str(j),'https://arxiv.org/src/'+id),('index'+str(j),'https://cdsarc.cds.unistra.fr/ftp/J/MNRAS/'+code+'/ReadMe'),('cross'+str(j),'https://api.crossref.org/works/10.1093/mnras/'+key)]
    run(jobs,'publication')
