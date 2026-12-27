"""Independent raw-file analysis. Run from this directory after staging package inputs."""
from pathlib import Path
import numpy as np,pandas as pd
from itertools import combinations
from statistics import correlation
base=Path(__file__).resolve().parent
ref=lambda name:pd.read_csv(base/'expected'/(name+'.csv'))
rng=np.random.default_rng(6267)
res=[]
def score(g):
 out=[]
 for h in [0,25,12.5]:
  x,y=g[['before','after']].values.T
  if h:x,y=[np.searchsorted(np.arange(h/2,100,h),z,side='right') for z in (x,y)]
  out.append(correlation(x.tolist(),y.tolist()) if np.ptp(x) and np.ptp(y) else np.nan)
 return out
for db,file,items in [('D','0012','happy relaxed sad angry stressed'),('F','04_transfer/0037','happy angry stressed'),('P','04_transfer/0050','stressed')]:
 d=pd.read_table(next(base.glob(file+'*_ts.tsv'))).dropna(subset=['day','beep'])
 day=d.groupby('id').day
 d['first']=2*d.day<=day.transform('min')+day.transform('max')
 d['time']=d.beep if db=='D' else d.ema_time if db=='P' else (pd.to_datetime(d.start_time,utc=True,errors='coerce')-pd.Timestamp('2000',tz='UTC'))/pd.Timedelta('1h')
 t=d.melt(['id','day','beep','time','first'],items.split(),'item','after').dropna()
 u=t.assign(beep=t.beep+1).rename(columns={'after':'before','time':'prev'}).drop(columns='first')
 g=t.merge(u,on=['id','day','beep','item'],validate='1:1').query('0 < time-prev < 24')
 groups={(item,p):a for (item,p),a in g.groupby(['item','id']) if len(a)>=20}
 for split in ['full','half8','half12','odd8']:
  full=split=='full'
  records={};edges=[];only9=0
  for key,a in groups.items():
   if full:r=score(a)
   else:
    m=a.day%2==1 if split=='odd8' else a['first']
    if min(m.sum(),(~m).sum())<(12 if split=='half12' else 8):continue
    r=score(a[m])+score(a[~m])
   records[key]=r
  if full:
   x=np.array(list(records.values()))
   for k,y in zip([5,9],x.T[1:]):
    a=x[:,0];b=a[np.isfinite(y)]
    e=ref('effects').query('db==@db and k==@k').iloc[0]
    np.testing.assert_allclose([np.isfinite(a).sum(),len(b),np.nanmean(a),b.mean(),np.nanmean(y),np.nanmean(y-a),b.mean()-np.nanmean(a)],e.iloc[2:].astype(float),atol=1e-12)
  if split=='half8':
   allraw=[]
   for item in items.split():
    pairs=[(r[0],r[3]) for (it,p),r in records.items() if it==item and np.isfinite([r[0],r[3]]).all()]
    for (x,y),(z,t) in combinations(pairs,2):
     if abs(x-z)>=1e-10:allraw.append(abs(y-t)>=1e-10 and (x-z)*(y-t)<0)
   print(db,'original-only eligible',len(allraw),sum(allraw),np.mean(allraw))
  ids=sorted({p for (item,p),r in records.items() if np.isfinite(r).all()})
  for item in items.split():
   z={ids.index(p):np.array(r) for (it,p),r in records.items() if it==item and np.isfinite(r).all()}
   for i,j in combinations(z,2):
    diff=z[i]-z[j];s=np.sign(diff);s[abs(diff)<1e-10]=0
    if full:
     if not s[0]:continue
     f,n=s[0]*s[1:]<0; only9+=int(n and not f)
     flags=[f,n]
    else:
     if not s[:3].all():continue
     flags=list(s[:3]*s[3:]<0)
    edges.append([i,j,*flags])
  if not edges:continue
  a=np.array(edges,int);i,j=a[:,:2].T
  labels=['five','nine'] if full else ['raw','five','nine']
  vals=dict(zip(labels,a[:,2:].T))
  vals['five-nine']=vals['five']-vals['nine']
  if not full:
   for k in ['five','nine']:
    vals[k+'-raw']=vals[k]-vals['raw']
    if split=='half8':
     e=ref('switches').query('db==@db and levels==@lev',local_dict={'db':db,'lev':5 if k=='five' else 9}).iloc[0]
     assert (sum(vals[k+'-raw']==1),sum(vals[k+'-raw']==-1))==(e.added,e.removed)
  if full:print(db,'nine only',only9)
  # resample IDs explicitly, retain all items for each sampled person
  N=len(ids);B=5000
  w=np.array([np.bincount(rng.choice(N,N),minlength=N) for _ in range(B)],float)
  def draw(v):
   mat=np.zeros((N,N));np.add.at(mat,(i,j),v)
   return np.einsum('bi,ij,bj->b',w,mat,w,optimize=True)
  den=draw(1)
  for stat,v in vals.items():
   e=ref('ranks').query('db==@db and split==@split and stat==@stat').iloc[0]
   assert (N,len(i),v.sum())==(e.people,e.pairs,e['count']),(db,split,stat)
   lo,hi=np.quantile(draw(v)/den,[.025,.975])
   res.append([db,split,stat,N,len(i),v.sum(),v.mean(),lo,hi,e.lo,e.hi])
pd.DataFrame(res,columns='db split stat people pairs count rate low high archivedLow archivedHigh'.split()).to_csv('independent.csv',index=False)
print(len(res),'rank checks and 6 effects passed')

