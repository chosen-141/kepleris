from merger import info,download
from stars import extra
d,m=info()
fields=extra('blg',set(m.index))
fields.to_csv('merger_fields.csv')
fields.loc[['OGLE-BLG-ECL-'+n for n in ['314826','264774','224851','218355','169991','218952','151250']],['ra','dec']].to_csv('deep.csv')
download(list(m.index),'merger_v','V')
