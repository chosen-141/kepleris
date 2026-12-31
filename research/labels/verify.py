"""Verify the frozen arithmetic checks without fetching remote data."""
import csv
def load(name):
    with open(name+'.csv')as f:return list(csv.DictReader(f))
a=load('summary')
assert len(a)==32 and sum(int(r['n'])for r in a)==1536
assert sum(int(r['linear_flags'])for r in a)==sum(int(r['quadratic_flags'])for r in a)==2
f=load('flags')
assert [int(r['line'])for r in f]==[240,241]
assert all(float(r['shift1'])==float(r['shift2'])==-.5 for r in f)
p=load('precision')
assert [r['id']for r in p if float(r['bound_factor_after'])>1]==['ECL-314826']
b=load('branches')
q=[r for r in b if int(r['n'])==39]
assert len(q)==9 and min(q,key=lambda r:float(r['joint_factor']))==b[0]
assert float(b[-1]['joint_factor'])<1
print('Verified 32 systems, 1536 rows and two proposed half-cycle changes.')
