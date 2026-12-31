import csv
def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def run():
    p=read('papers')
    assert len(p)==58 and not any(int(r[k])for r in p for k in ['id','period','joint_radec','decimal'])
    t=read('periods')
    assert len(t)==18 and len(read('orientations'))==6
    for r in t:
        assert abs(float(r['residual_sec'])-(float(r['Gaia_day'])-float(r['apparent_day']))*86400)<1e-7
        assert float(r['Gaia_corr'])>.97
    assert len(read('requests'))==52 and len(read('detail'))==14
    print('Checked aliases, 18 apparent periods and query inventories')
if __name__=='__main__':run()
