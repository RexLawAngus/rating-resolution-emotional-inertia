import analysis as a
from analysis import np,pd,Path,r,score,ci
rng=np.random.default_rng(224)
out=[];quality=[];checks=[]
for db,file,items in [('D','0012_dejonckheere','happy relaxed sad angry stressed'),('F','04_transfer/0037_fisher','happy angry stressed'),('P','04_transfer/0050_pronizius','stressed')]:
 df=pd.read_csv('../'+file+'_ts.tsv',sep='\t').dropna(subset=['day','beep'])
 raw=[];n=df.id.nunique()
 for j,item in enumerate(items.split()):
  for pid,(_,g) in enumerate(df.groupby('id')):
   g=g.sort_values(['day','beep'])
   t=pd.to_datetime(g.start_time,utc=True,errors='coerce').diff().dt.total_seconds()/3600 if db=='F' else (g.ema_time.diff() if db=='P' else g.beep.diff())
   p=np.c_[g[item].shift(),g[item]]
   ok=(g.day.diff()==0)&(g.beep.diff()==1)&(t>0)&(t<24)&np.isfinite(p).all(1)
   if ok.sum()<20:continue
   v=p[ok];d=g.day[ok].to_numpy();mid=(g.day.min()+g.day.max())/2
   raw.append((j,pid,v,v[d<=mid],v[d>mid]))
 for k in [5,9]:
  res=[]
  for u,(_,_,v,_,_) in enumerate(raw):
   y=np.floor(v*(k-1)/100+.5)
   if not np.isfinite(r(y)):continue
   z=a.poly(y)
   if u%17==0 or abs(z)>.9949:
    a.nodes,a.weights=a.leggauss(64)
    check=a.poly(y[:,::-1]);checks.append(abs(check-z))
    if abs(check-z)>.001:print(db,k,u,check,z)
    a.nodes,a.weights=a.leggauss(32)
   if abs(z)<.9949:res.append([abs(r(y)-r(v)),abs(z-r(v))])
  quality.append(dict(db=db,k=k,n=len(res),maePearson=np.mean(res,0)[0],maePoly=np.mean(res,0)[1]))
 if db=='P':continue
 # Same persons, items and days of origin across lengths. Start at the beginning of each half.
 x=np.full((len(items.split()),n,3,2,3),np.nan)
 for j,pid,_,l,h in raw:
  if min(len(l),len(h))>=30:
   x[j,pid]=[[score(l[:m],False),score(h[:m],False)] for m in [10,20,30]]
 x[~np.isfinite(x).all((2,3,4))]=np.nan
 for u,m in enumerate([10,20,30]):
  tot=np.zeros((4,n,n))
  for block in x:
   arr=block[:,u]
   z=arr[:,None]-arr[None,:]
   allgap=block[:,None,:,0,:]-block[None,:,:,0,:]
   valid=np.isfinite(z).all((2,3))&(abs(allgap)>1e-10).all((2,3))
   tot[0]+=valid
   for i in range(3):tot[i+1]+=valid&(z[:,:,0,i]*z[:,:,1,i]<0)&(abs(z[:,:,1,i])>1e-10)
  cnt=tot.sum((1,2))/2
  out.append(dict(db=db,length=m,people=np.sum(tot[0].sum(0)>0),pairs=cnt[0],raw=cnt[1]/cnt[0],five=cnt[2]/cnt[0],nine=cnt[3]/cnt[0]))
pd.DataFrame(out).to_csv('length.csv',index=False)
pd.DataFrame(quality).to_csv('interior.csv',index=False)
print(len(checks),max(checks))
assert max(checks)<.001
b=pd.read_csv('ranks.csv')
assert np.array_equal(b.query("split=='full' and stat=='five'")['count'],[2700,535,636])
assert np.array_equal(b.query("split=='full' and stat=='nine'")['count'],[1416,283,463])
assert (b.draws==2000).all()
print('OK')

