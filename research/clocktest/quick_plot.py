"""Plot additional SMC evidence and prospective velocity difference."""
from figures import panels,save,load,green,rust,blue,navy,np
a,b=panels()
d=load('cloud_shifts')
q=load('cloud_models')
r=q[q.name.str.endswith('03437')&(q.model=='cycle')].iloc[0]
for j,color in enumerate([green,rust]):
    v=d[(d.name==r['name'])&(d.half==j)]
    a.scatter(v.day,v.phase*r.P*1440,color=color,s=17,label=['First half','Second half'][j])
t=np.linspace(2100,10500,1201)
x=(t-6500)/3652.5
p=2*np.pi*(t-6500)/r['T']
y=r.const+r.slope*x+r.cos*np.cos(p)+r.sin*np.sin(p)
a.plot(t,y*r.P*1440,color=navy,lw=1.15)
a.set(title='SMC-03437   /   timing',xlabel='HJD − 2450000 (days)',ylabel='Delay (minutes)')
a.legend(ncol=2,fontsize=8,loc='upper left')
a.set_ylim(-30,36)
v=load('short_velocity')
v=v[v.name.str.endswith('03437')]
h=v[['2027-01-15','2027-02-15','2027-03-15','2027-10-15','2027-11-15','2027-12-15']].values
h-=h[:,[0]]
months=[1,2,3,10,11,12]
b.axhline(0,lw=.8,color=navy)
for i,u in enumerate(h):
    b.scatter(months,u,color=rust if i%2 else green,s=20,alpha=.74,label=('Eccentric' if i else 'Circular')if i<2 else None)
b.set_xticks(months,['Jan','Feb','Mar','Oct','Nov','Dec'])
b.set(title='If the motion is orbital',xlabel='15th of each month in 2027',ylabel='Change since January (km/s)',xlim=(.4,12.6))
b.legend(fontsize=8,loc='upper left')
save('quick')
