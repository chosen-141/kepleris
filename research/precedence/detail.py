from look import tap,lookup,ThreadPoolExecutor,csv
def jobs():
 for tag,sid in [('SMC-03437','4689067276019771392'),('LMC-20642','4657654817218732672')]:
  for table in ['vari_eclipsing_binary','vari_classifier_result','nss_acceleration_astro','nss_non_linear_spectro','nss_vim_fl','astrophysical_parameters','vari_epoch_radial_velocity']:
   yield tag,table,sid,tap('https://gea.esac.esa.int/tap-server/tap/sync',f'SELECT * FROM gaiadr3.{table} WHERE source_id={sid}')
if __name__=='__main__':
 with open('detail.csv','w',newline='')as f,ThreadPoolExecutor(2)as pool:
  w=csv.writer(f,lineterminator='\n')
  w.writerow(['field','service','token','url','status','bytes','sha256','items','summary'])
  for row in pool.map(lookup,jobs()):
   w.writerow(row);f.flush()
