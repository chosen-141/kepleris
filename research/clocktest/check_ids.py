from fetch import pd,X
import tarfile,re
q=pd.read_csv('cloud_test.csv')
names=q[(q.wave4V<.95*q.linear4V)&(q.wave3I<.95*q.linear3I)].name.tolist()
out=[]
for p in sorted(X.glob('mcsrc*')):
    with tarfile.open(p) as arc:
        for file in arc.getnames():
            if file.endswith(('.tex','.txt','.dat')):
                for l,line in enumerate(arc.extractfile(file).read().decode('latin1').splitlines(),1):
                    for name in names:
                        if re.search(r'(?<![.\d])0*'+str(int(name[-5:]))+r'(?!\d)',line):
                            out.append([p.name[5:],file,l,name])
                            print(p.name[5:],name,line[:94])
pd.DataFrame(out,columns=['arxiv','file','line','name']).to_csv('hits.csv',index=False)
