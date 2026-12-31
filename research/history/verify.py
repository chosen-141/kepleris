"""Offline checks for the historical measurements."""
import csv
import xml.etree.ElementTree as ET
def read(n):
    with open(n+'.csv')as f:return list(csv.DictReader(f))
def verify():
    counts=read('counts')
    assert sum(int(r['used'])for r in counts)==2626
    d=read('wide')
    assert len(d)==12
    for r in d:
        assert abs(float(r['q'])-float(r['p'])-float(r['measured']))<1.e-6
        if r['target']=='L07352':assert abs(float(r['measured'])-float(r['free']))<.002
        if r['target']=='S02454':assert abs(float(r['measured'])-float(r['free']))<.011
    assert len(read('matches'))==24 and len(read('history_sources'))==16
    assert sum(int(r['trials']) for r in read('rotations'))==9990
    ET.parse('historical.svg')
    print('Historical measurements and source checks passed.')
if __name__=='__main__':verify()
