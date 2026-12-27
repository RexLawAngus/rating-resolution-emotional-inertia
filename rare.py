import numpy as np
rng=np.random.default_rng(38121)
def lag(y):
 a,b=y[:,:-1],y[:,1:]
 u=a-a.mean(1,keepdims=True);v=b-b.mean(1,keepdims=True)
 with np.errstate(invalid='ignore'):
  return (u*v).sum(1)/np.sqrt((u*u).sum(1)*(v*v).sum(1))
keep=[]
for _ in range(100):
 x=rng.standard_normal((10000,30))
 for j in range(1,30):x[:,j]=.95*x[:,j-1]+np.sqrt(1-.95**2)*x[:,j]
 a,b=[lag(np.clip(np.floor(.15*x+m+.5),0,6)) for m in [3,3.5]]
 d=b-a;keep.extend(d[np.isfinite(d)])
print('K=7 phi=.95 s=.15 n=30 reps=1000000 both mean mcse',len(keep),np.mean(keep),np.std(keep,ddof=1)/np.sqrt(len(keep)))
