from survey import *
base='https://www.astrouw.edu.pl/ogle/'
def paths():
    for c in ['smc','lmc']:
        yield c+'-lpv',base+'ogle3/OIII-CVS/'+c+'/lpv/ident.dat'
        for cat in ['cep','dsct','hb','rrlyr','acep','t2cep']:
            yield c+'-'+cat,base+'ogle4/OCVS/'+c+'/'+cat+'/ident.dat'
    for i,q in enumerate(['ogle2/dia/','ogle2/var_stars/','ogle2/var_stars/smc/','ogle2/maps/smc/','ogle2/var_stars/smc/ecl/','ogle3/maps/lmc/']):
        yield 'more'+str(i),base+q
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:list(pool.map(probe,paths()))
