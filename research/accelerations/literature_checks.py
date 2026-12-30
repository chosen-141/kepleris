"""Reproduce recorded OpenAlex searches. Results change as indexing advances."""
from targets import *
def record():
    if '--query' in sys.argv:
        queries=pd.read_csv('literature.csv').drop_duplicates('file')
        for g in ['alias','objects']:run(queries.loc[queries.file.str.startswith(g),'search'].tolist(),g)
    a=pd.concat([pd.read_csv(C/(g+'.csv'))for g in ['alias','objects']])
    a.to_csv('literature.csv',index=False)
if __name__=='__main__':record()
