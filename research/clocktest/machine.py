from sources import run
urls=[]
for num,p in [(1,'ac4e98'),(2,'ad10aa')]:
    for j in range(1,6):
        f=f'aj{p}t{j}_mrt.txt'
        urls.append((f,'https://content.cld.iop.org/journals/1538-3881/'+('163/4/157/' if num==1 else '167/1/23/')+'revision1/'+f))
        urls.append(('alt'+f,'https://iopscience.iop.org/1538-3881/'+('163/4/157/' if num==1 else '167/1/23/')+'/suppdata/'+f))
    urls.append((p,'https://api.crossref.org/works/10.3847/1538-3881/'+p))
    urls.append(('doi'+p,'https://doi.org/10.3847/1538-3881/'+p))
run(urls,'machine')
run([(f'final{j}','https://content.cld.iop.org/journals/1538-3881/167/1/18/revision2/ajad10aat%d_mrt.txt'%j)for j in [4,5]],'kmt')
