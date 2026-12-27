import sys
from resolution import records,summarize
from pathlib import Path
import pandas as pd
base=Path(sys.argv[1])
out=[]
for db,file,items in [('D','0012','happy relaxed sad angry stressed'),('F','04_transfer/0037','happy angry stressed'),('P','04_transfer/0050','stressed')]:
 d=pd.read_table(next(base.glob(file+'*_ts.tsv'))).dropna(subset=['day','beep'])
 d['hour']=d.beep if db=='D' else d.ema_time if db=='P' else (pd.to_datetime(d.start_time,utc=True,errors='coerce')-pd.Timestamp('2000',tz='UTC'))/pd.Timedelta('1h')
 t=d.melt(['id','day','beep','hour'],items.split(),'item','rating').fillna('').astype(str)
 import numpy as np
 people={}
 for pid,g in t.groupby('id'):
  rec={item:np.array(v[1:]) for item,_,v in records(g.to_dict('records')) if len(v)==3 and None not in v[1]+v[2]}
  if rec:people[pid]=rec
 n=len(people)
 m=np.zeros((3,n,n))
 for item in items.split():
  a=np.array([p.get(item,np.full((2,5),np.nan)) for p in people.values()])
  dif=a[:,None]-a[None,:]
  good=np.triu((abs(dif[:,:,0])>=1e-10).all(-1),1)
  flip=(dif[:,:,0]*dif[:,:,1]<0)&(abs(dif[:,:,1])>=1e-10)
  m[0]+=good
  for j,k in enumerate([1,3],1):m[j]+=good*(flip[:,:,k].astype(int)-flip[:,:,k+1])
 e=pd.read_csv('diagnostics.csv')
 e=e[(e.db==db)&(e['match']=='all')&(e.part=='halves')&(e.item=='total')]
 assert (e.pairs==m[0].sum()).all()
 w=np.random.default_rng(7814+len(out)).multinomial(n,np.ones(n)/n,5000)
 b=np.array([((w@mat)*w).sum(1) for mat in m])
 assert min(b[0])>0
 for j in (1,2):
  assert m[j].sum()==e.flips.iloc[j*2-1]-e.flips.iloc[j*2]
  out.append([db,n,int(m[0].sum()),['anchor','equal'][j-1],100*m[j].sum()/m[0].sum(),*np.percentile(100*b[j]/b[0],[2.5,97.5])])
tab=pd.DataFrame(out,columns='db people pairs rule delta low high'.split())
tab.to_csv('intervals.csv',index=False)
print(tab)
