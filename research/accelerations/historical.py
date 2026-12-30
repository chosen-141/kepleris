from getmore import *
def hist():
    for k,p in [('sc5.tar.gz','dia/ac/smc_sc5.tar.gz'),('sc5map.gz','maps/smc/smc_sc5.map.gz'),('smc2e','var_stars/smc/ecl/E.table'),('smc2r','var_stars/smc/ecl/README'),('sc5dir','var_stars/smc/ecl/smc_sc5/'),('lmc2d','var_stars/lmc/ecl/'),('smc5table','dia/dc/tables/smc_sc5.DC.DIA.gz')]:
        yield k,base+'ogle2/'+p
if __name__=='__main__':
    with ThreadPoolExecutor(2) as p:list(p.map(probe,hist()))
def extra_files():
    yield ('sc5phot.tar',base+'ogle2/var_stars/smc/ecl/smc_sc5/phot.tar')
    yield ('lmc2e.gz',base+'ogle2/var_stars/lmc/ecl/E.table.gz')
    yield ('lmc2r',base+'ogle2/var_stars/lmc/ecl/README')
    yield ('Zasche.pdf','https://arxiv.org/pdf/1910.07108')
if __name__=='__main__':
    for k,url in extra_files():probe((k,url))
