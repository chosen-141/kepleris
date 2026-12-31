from obtain import *
names=['L14013','L06746','L07352']
if __name__=='__main__':
    with ThreadPoolExecutor(3)as pool:
        list(pool.map(fetch,[next(urls(v)) for v in names]))
        jobs=[list(cuts(v))for v in names]
        list(pool.map(fetch,[a[i] for i in range(150) for a in jobs if i<len(a)]))
