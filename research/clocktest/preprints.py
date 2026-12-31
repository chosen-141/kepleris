from sources import run
ids=['1605.07325','1706.06897','1709.08087','2407.01160','1902.04961','1512.04233','1412.0905','1310.2425']
if __name__=='__main__':run([('mcsrc'+k,'https://arxiv.org/src/'+k)for k in ids],'cloud_preprints')
