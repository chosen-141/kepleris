"""Export the intensity samples and instrumental map behind the interactive viewer."""
from figures import *
import base64,json
a=json.loads(Path("atlas.json").read_text())
H=pd.read_csv('hst.csv')
a['images']=[]
for p in H.iloc[:2].itertuples():
    v=np.round(255*np.clip((image(p)+0.3)/5.7,0,1)).astype('uint8')
    a['images'].append(base64.b64encode(v[::-1].tobytes()).decode('ascii'))
m=np.array(a.pop('map'))
a['images'].append(base64.b64encode(np.round(255*np.clip((m+70)/(m.max()+70),0,1)).astype('uint8')[::-1].tobytes()).decode('ascii'))
a['palette']=(mpl.colormaps['inferno'](np.arange(256))[:,:3]*255).astype(int).tolist()
Path('../../docs/resolved.json').write_text(json.dumps(a,separators=(',',':'))+'\n')
