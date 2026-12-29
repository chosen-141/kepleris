from epoch import *
def additional():
    a={}
    for i in (5308419,5308387):
        f=str(i).zfill(9)
        for k in Path('../k192/pixels.txt').read_text().splitlines():
            s=k.split('-')[1].split('_')[0]
            name=f'kplr{f}-{s}_llc.fits'
            a[name]=f'https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/{f[:4]}/{f}/{name}'
    return a
if __name__=='__main__':
    for i in range(15):
        todo=[x for x in additional().items() if not (C/x[0]).exists()]
        if not todo:break
        with ThreadPoolExecutor(3) as pool:
            if any(list(pool.map(get,todo[:2]))):list(pool.map(get,todo[2:]))
        time.sleep(50)
