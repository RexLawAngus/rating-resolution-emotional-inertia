import numpy as np,pandas as pd, hashlib
from pathlib import Path
from statistics import NormalDist
from numpy.polynomial.legendre import leggauss
nodes,weights=leggauss(32)
def poly(p):
 # Fixed empirical marginal thresholds; integrate the bivariate CDF in arcsin coordinates.
 def marginal(x):
  _,i,n=np.unique(x,return_inverse=True,return_counts=True)
  a=n.cumsum()[:-1]/len(x)
  return i,n/len(x),np.array([NormalDist().inv_cdf(t) for t in a])
 i,a,x=marginal(p[:,0]);j,b,y=marginal(p[:,1])
 if not len(x) or not len(y):return np.nan
 f=np.zeros((len(a),len(b)));np.add.at(f,(i,j),1)
 base=np.outer(a,b);s=(x[:,None]**2+y**2).ravel();q=np.outer(x,y).ravel()
 def ll(r):
  z=np.arcsin(r)/2;u=np.sin((1+nodes)*z)[:,None]
  C=(weights@np.exp((u*q-.5*s)/(1-u*u))*(z/(2*np.pi))).reshape(len(x),len(y))
  prob=base+np.diff(np.diff(np.pad(C,1),axis=0),axis=1)
  return (f*np.log(np.maximum(prob,1e-15))).sum()
 grid=np.linspace(-.995,.995,11);m=np.argmax(list(map(ll,grid)))
 l,h=grid[max(0,m-1)],grid[min(10,m+1)]
 for _ in range(23):
  a1=l+(h-l)/3;b1=h-(h-l)/3
  if ll(a1)<ll(b1):l=a1
  else:h=b1
 best=max([(l+h)/2,grid[m]],key=ll)
 edge=np.copysign(.995,best)
 return edge if ll(edge)>=ll(best)-1e-7 else best
def r(p):
 a=p-p.mean(0);v=np.sum(a*a,0)
 return (a[:,0]@a[:,1])/np.sqrt(v.prod()) if np.ptp(p,axis=0).min()>0 else np.nan
def score(p,full):
 x=np.floor(p/25+.5);y=np.floor(p/12.5+.5)
 return [r(p),r(x),r(y)]+([poly(x),poly(y)] if full else [])
def ci(x):return np.nanquantile(x,[.025,.975])
rng=np.random.default_rng(5012)
def save(a,f):pd.DataFrame(a).to_csv(f+'.csv',index=False)
def analyse():
 switch=[];out=[];flow=[];ords=[];effects=[];gaps=[]
 for db,file,items,md in [('D','0012_dejonckheere','happy relaxed sad angry stressed','34e72297d13b90ae9b2f3c4339cdd1b5'),('F','04_transfer/0037_fisher','happy angry stressed','57bfb2cc5c1fd79f24571ee28653a185'),('P','04_transfer/0050_pronizius','stressed','2406fbc5c09397fd12341f0b3d03cf34')]:
  path=Path('../'+file+'_ts.tsv');assert hashlib.md5(path.read_bytes()).hexdigest()==md
  df=pd.read_csv(path,sep='\t').dropna(subset=['day','beep'])
  assert not df.duplicated(['id','day','beep']).any()
  items=items.split();n=df.id.nunique()
  store={key:np.full((len(items),n,5 if key=='full' else 6),np.nan) for key in ['full','half8','half12','odd8']}
  count={k:np.zeros(len(items),int) for k in store}
  for pid,(_,g) in enumerate(df.groupby('id')):
   g=g.sort_values(['day','beep'])
   dt=pd.to_datetime(g.start_time,utc=True,errors='coerce').diff().dt.total_seconds()/3600 if db=='F' else (g.ema_time.diff() if db=='P' else g.beep.diff())
   ok=(g.day.diff()==0)&(g.beep.diff()==1)&(dt>0)&(dt<24)
   for j,item in enumerate(items):
    p=np.array([g[item].shift(),g[item]]).T
    use=ok.to_numpy()&np.isfinite(p).all(1)
    if use.sum()<20:continue
    store['full'][j,pid]=score(p[use],True);count['full'][j]+=1
    for k in ['half8','half12','odd8']:
     mask=(g.day%2==1 if k=='odd8' else g.day<=(g.day.min()+g.day.max())/2).values
     a,b=p[use&mask],p[use&~mask]
     if min(len(a),len(b))<(12 if k=='half12' else 8):continue
     store[k][j,pid]=score(a,False)+score(b,False);count[k][j]+=1
  np.save(db+'_local.npy',store['full'][:,:,:3])
  for key,t in store.items():
   full=key=='full'; rawcols=[0] if full else [0,3]
   valid=np.isfinite(t).all(2)
   for j,name in enumerate(items):
    flow.append(dict(db=db,split=key,item=name,available=n,enough=count[key][j],raw=np.isfinite(t[j][:,rawcols]).all(1).sum(),common=valid[j].sum()))
   t=t[:,valid.any(0),:];n1=t.shape[1]
   if n1<2:continue
   wt=rng.multinomial(n1,np.ones(n1)/n1,2000)
   def boot(m):return ((wt@m)*wt).sum(1)
   if full:
    for k,l in [(1,5),(2,9)]:
     raw=store[key][:,:,0];x=store[key][:,:,k];z=store[key][:,:,k+2]
     good=np.isfinite(x)
     effects.append(dict(db=db,k=l,rawN=np.isfinite(raw).sum(),kept=good.sum(),rawMean=np.nanmean(raw),sameMean=raw[good].mean(),rounded=np.nanmean(x),change=np.nanmean(x-raw),composition=raw[good].mean()-np.nanmean(raw)))
     assert np.array_equal(good,np.isfinite(z))
     d=np.abs(z-raw)-np.abs(x-raw)
     W=rng.multinomial(n,np.ones(n)/n,2000)
     low,high=ci((W@np.nansum(d,axis=0))/(W@good.sum(0)))
     ords.append(dict(db=db,k=l,kept=good.sum(),boundary=(abs(z)>=.9949).sum(),pearson=np.nanmean(abs(x-raw)),poly=np.nanmean(abs(z-raw)),diff=np.nanmean(d),lo=low,hi=high))
   changed=np.zeros((2,n1,n1))
   m=np.zeros((6,n1,n1));ix=np.triu_indices(n1,1)
   for a in t:
    d=a[:,None,:]-a[None,:,:];s=np.where(abs(d)<1e-10,0,np.sign(d))
    v=np.isfinite(d).all(2)&(s[:,:,0]!=0)
    if full:
     flags=[s[:,:,0]*s[:,:,k]<0 for k in (1,2,3,4)]
     for low,high in [(0,.05),(.05,.1),(.1,.2),(.2,3)]:
      sel=v&(abs(d[:,:,0])>=low)&(abs(d[:,:,0])<high)
      gaps.append(dict(db=db,lower=low,pairs=sel[ix].sum(),flip5=(flags[0]&sel)[ix].sum(),flip9=(flags[1]&sel)[ix].sum()))
    else:
     v&=(s[:,:,1]!=0)&(s[:,:,2]!=0)
     flags=[s[:,:,k]*s[:,:,k+3]<0 for k in range(3)]
     if key=='half8':
      for k in range(2):changed[k]+=v&(flags[0]!=flags[k+1])
    m[0]+=v
    for u,f in enumerate(flags):m[u+1]+=f&v
    m[5]+=v&((s[:,:,(1 if full else 3):]==0).any(2))
   total=boot(m[0])
   if key=='half8':
    for k,grid in enumerate([5,9]):
     different=changed[k]
     delta=m[k+2]-m[1]
     assert (different>=abs(delta)).all()
     added=(different+delta)/2
     removed=(different-delta)/2
     assert np.array_equal(added,added.round()) and np.array_equal(removed,removed.round())
     lo,hi=ci(boot(different)/total)
     switch.append(dict(db=db,levels=grid,pairs=int(m[0].sum()/2),added=int(added.sum()/2),removed=int(removed.sum()/2),rate=different.sum()/m[0].sum(),lo=lo,hi=hi))
   def stat(label,mat):
    with np.errstate(invalid='ignore'):b=boot(mat)/total
    lo,hi=ci(b)
    out.append(dict(db=db,split=key,people=n1,pairs=int(m[0].sum()/2),stat=label,count=int(mat.sum()/2),rate=mat.sum()/m[0].sum(),lo=lo,hi=hi,draws=np.isfinite(b).sum()))
   for u,label in enumerate(['five','nine','poly5','poly9'] if full else ['raw','five','nine']):stat(label,m[u+1])
   stat('anyTie',m[5])
   if full:
    stat('five-nine',m[1]-m[2]);stat('poly5-five',m[3]-m[1]);stat('poly9-nine',m[4]-m[2])
   else:
    stat('five-raw',m[2]-m[1]);stat('nine-raw',m[3]-m[1]);stat('five-nine',m[2]-m[3])
 save(switch,'switches')
 save(out,'ranks');save(flow,'flow');save(ords,'ordinal');save(effects,'effects')
 pd.DataFrame(gaps).groupby(['db','lower']).sum().to_csv('gaps.csv')
def sim():
 assert abs(poly(np.repeat([[0,0],[0,1],[1,0],[1,1]],[4,1,1,4],axis=0))-np.sin(.3*np.pi))<.0001
 out=[];rng=np.random.default_rng(732)
 for phi in (0,.7):
  for sd in (.2,.8):
   for n in (30,100):
    z=rng.normal(size=(300,n))
    for j in range(1,n):z[:,j]=phi*z[:,j-1]+np.sqrt(1-phi**2)*z[:,j]
    for mu in [2,2.5]:
     v=[]
     for x in z:
      y=np.clip(np.floor(x*sd+mu+.5),0,4)
      p=np.c_[y[:-1],y[1:]]
      if np.isfinite(r(p)):v.append([r(p),poly(p)])
     a=np.array(v);e=np.abs(a-phi);d=e[:,1]-e[:,0]
     out.append(dict(phi=phi,sd=sd,n=n,mu=mu,reps=len(z),kept=len(a),boundary=(abs(a[:,1])>=.9949).sum(),maeP=e[:,0].mean(),maeO=e[:,1].mean(),diff=d.mean(),mcse=d.std(ddof=1)/np.sqrt(len(a))))
 save(out,'ordinal_sim')
if __name__=='__main__':analyse();sim()


