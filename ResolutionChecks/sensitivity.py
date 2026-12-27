"""Study 1b sensitivity. Adapted from v1.0.0 analysis/extensions.py. Same random streams at both centers."""
import numpy as np
import pandas as pd
import sys
from pathlib import Path

def sign(z):
    return np.where(abs(z)<1e-10,0,np.sign(z))
def sim(center):
    rng=np.random.default_rng(392021)
    contrasts=[]
    # Each replicate is a cohort. Use independent periods conditional on person.
    B,N=300,60
    i,j=np.triu_indices(N,1)
    phi0=rng.uniform(-1,1,(B,N))
    mu=rng.uniform(25,75,(B,N))
    sd0=rng.uniform(.8,1.2,(B,N))
    results=[]
    for width in [.1,.4]:
        phi=center+width*phi0
        truth=sign(phi[:,i]-phi[:,j])
        z=rng.normal(size=(2,B,N))
        innovations=np.sqrt(1-phi**2)
        xs=[z]
        for _ in range(99):
            z=z*phi+innovations*rng.normal(size=z.shape)
            xs.append(z)
        for sd in [5,10]:
            x=mu+sd*sd0*np.array(xs)
            for n in [10,30,100]:
                raw=np.clip(x[:n],0,100)
                order=[]
                latent=x[:n]
                a=latent[:-1]-latent[:-1].mean(0);b=latent[1:]-latent[1:].mean(0)
                r0=(a*b).sum(0)/np.sqrt((a*a).sum(0)*(b*b).sum(0))
                ld=sign(r0[:,:,i]-r0[:,:,j])
                latentCross=(ld[0]*ld[1]<0).mean()
                latentWrong=(ld[0]*truth<0).mean()
                for h in [0,25,12.5]:
                    y=raw if not h else h*np.floor(raw/h+.5)
                    a=y[:-1]-y[:-1].mean(0)
                    b=y[1:]-y[1:].mean(0)
                    den=np.sqrt((a*a).sum(0)*(b*b).sum(0))
                    ok=(np.ptp(y[:-1],axis=0)>0)&(np.ptp(y[1:],axis=0)>0)
                    r=np.divide((a*b).sum(0),den,out=np.full_like(den,np.nan),where=ok)
                    order.append(sign(r[:,:,i]-r[:,:,j]))
                common=np.logical_and.reduce([np.isfinite(s).all(0)&(s[0]!=0) for s in order])
                assert common.any(1).all()
                def avg(q):return (common&q).sum(1)/common.sum(1)
                rates=[]
                for k,s in zip([0,5,9],order):
                    e=avg(truth*s[0]<0)
                    f=avg(s[0]*s[1]<0)
                    rates.append(f)
                    g=avg(s[0]*order[0][0]<0)
                    results.append(dict(width=width,sd=sd,n=n,k=k,coverage=common.mean(),wrong=e.mean(),same=g.mean(),cross=f.mean(),latentCross=latentCross,latentWrong=latentWrong,secondTie=avg(s[1]==0).mean(),allCorrect=(truth*s[0]>0).mean(),mcse=max(v.std(ddof=1) for v in [e,f,g])/np.sqrt(B)))
                delta=rates[1]-rates[2]
                contrasts.append([center,width,sd,n,common.mean(),latentCross,*[x.mean() for x in rates],delta.mean(),delta.std(ddof=1)/np.sqrt(B)])
    return pd.DataFrame(results),contrasts

old,a=sim(.4)
pd.testing.assert_frame_equal(old,pd.read_csv(Path(sys.argv[1])/'expected/cohorts.csv'),atol=1e-10,rtol=1e-10)
new,b=sim(.23)
new.to_csv('cohorts023.csv',index=False)
table=pd.DataFrame(a+b,columns='center width sd n coverage latent raw five nine delta mcse_delta'.split())
table.to_csv('contrast.csv',index=False)
print(table.iloc[12:].round(5).to_string(index=False))
