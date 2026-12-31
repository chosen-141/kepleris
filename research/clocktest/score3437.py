import final_space
import pandas as pd
final_space.run('tess3437.csv','s3437')
q=pd.read_csv('tess3437.csv').query('aperture==0')
print(q.round(5).to_string(index=False))
