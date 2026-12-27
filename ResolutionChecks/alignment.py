"""Repeat the narrow-range, SD 4-6 condition of Study 1b with new period-two means."""
import numpy as np
import pandas as pd
B,N=300,60
i,j=np.triu_indices(N,1)
rows=[]
for center in [.40,.23]:
 rng=np.random.default_rng(392021)
 phi=center+.1*rng.uniform(-1,1,(B,N))
 mu=rng.uniform(25,75,(B,N))
 sd=5*rng.uniform(.8,1.2,(B,N))
 z=rng.normal(size=(2,B,N))
 path=[z]
 for _ in range(99):
  z=z*phi+np.sqrt(1-phi**2)*rng.normal(size=z.shape)
  path.append(z)
 u=sd*np.array(path)
 new=np.random.default_rng(72134).uniform(25,75,(B,N))
 def orders(v):
  x=np.clip(v,0,100)
  for h in [0,25,12.5]:
   y=h*np.floor(x/h+.5) if h else x
   a=y[:-1]-y[:-1].mean(0)
   b=y[1:]-y[1:].mean(0)
   with np.errstate(invalid='ignore'):
    r=(a*b).sum(0)/np.sqrt((a*a).sum(0)*(b*b).sum(0))
   d=r[:,i]-r[:,j]
   yield np.where(abs(d)<1e-10,0,np.sign(d))
 s,t,v=[np.array(list(orders(x))) for x in (u[:,0]+mu,u[:,1]+mu,u[:,1]+new)]
 good=(np.isfinite(s+t+v)&(s!=0)).all(0)
 def rate(a):return (good&a).sum(2)/good.sum(1)
 f=rate(s*t<0)
 g=rate(s*v<0)
 err=rate(s*(phi[:,i]-phi[:,j])<0)
 for k,name in enumerate(['raw','five','nine']):
  rows.append([center,name,good.mean(),err[k].mean(),f[k].mean(),g[k].mean(),(g[k]-f[k]).std(ddof=1)/np.sqrt(B)])
tab=pd.DataFrame(rows,columns='center rule coverage wrong fixed redraw mcse_change'.split())
tab.to_csv('alignment.csv',index=False)
print(tab)
