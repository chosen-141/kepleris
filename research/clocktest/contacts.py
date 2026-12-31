from sources import run
ids=['2202.07852','2310.03308','2212.02903']
run([('paper%d%s'%(j,k),'https://arxiv.org/'+k+'/'+v) for j,v in enumerate(ids) for k in ['src','pdf']],'contacts')
