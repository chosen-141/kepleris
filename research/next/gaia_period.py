"""Check Gaia variable classifications and published periods in the two follow-up fields."""
from db import lookup,V,urlencode
import pandas as pd
def run():
    data=[]; results=[]
    ids=['5338024091285607168','5338024091269325824','5338024091285604480','5241466285787840000']
    for tag,table,cols in [('eb','vari_eclipsing_binary','source_id,frequency'),('class','vari_classifier_result','source_id,best_class_name,best_class_score')]:
        query='SELECT '+cols+' FROM gaiadr3.'+table+' WHERE source_id IN ('+','.join(ids)+')'
        key='gd_'+tag
        url='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
        row=lookup((key,url))
        data.append(row)
        if row[3]:
            q=pd.read_csv(V/key,dtype={'source_id':str})
            if 'frequency' in q:q['period']=1/q.frequency
            results.append(q.set_index('source_id'))
    pd.DataFrame(data,columns='key url status bytes sha256'.split()).to_csv('period_queries.csv',index=False)
    if results:pd.concat(results,axis=1).to_csv('gaia_periods.csv')
if __name__=='__main__':run()
