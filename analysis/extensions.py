"""Post hoc checks. Run from analysis/ after analysis.py. No records exported."""
import numpy as np
import pandas as pd
from analysis import score
from pathlib import Path
rng=np.random.default_rng(392021)
def sign(z):
    return np.where(abs(z)<1e-10,0,np.sign(z))
def sim():
    # Each replicate is a cohort. Use independent periods conditional on person.
    B,N=300,60
    i,j=np.triu_indices(N,1)
    phi0=rng.uniform(-1,1,(B,N))
    mu=rng.uniform(25,75,(B,N))
    sd0=rng.uniform(.8,1.2,(B,N))
    results=[]
    for width in [.1,.4]:
        phi=.4+width*phi0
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
                for k,s in zip([0,5,9],order):
                    e=avg(truth*s[0]<0)
                    f=avg(s[0]*s[1]<0)
                    g=avg(s[0]*order[0][0]<0)
                    results.append(dict(width=width,sd=sd,n=n,k=k,coverage=common.mean(),wrong=e.mean(),same=g.mean(),cross=f.mean(),latentCross=latentCross,latentWrong=latentWrong,secondTie=avg(s[1]==0).mean(),allCorrect=(truth*s[0]>0).mean(),mcse=max(v.std(ddof=1) for v in [e,f,g])/np.sqrt(B)))
    pd.DataFrame(results).to_csv('cohorts.csv',index=False)
def slopes(pairs):
    # Within-person OLS and plug-in normal random-slope working model.
    x,y=[[(p[:,k]-p[:,k].mean()) for p in pairs] for k in [0,1]]
    xx=np.array([u@u for u in x]); xy=np.array([u@v for u,v in zip(x,y)])
    ols=xy/xx
    residual=sum(np.sum((v-u*r)**2) for u,v,r in zip(x,y,ols))
    variance=residual/sum(len(p)-2 for p in pairs)
    assert variance>0
    v=variance/xx
    def obj(t):
        w=1/(t+v);mean=w@ols/w.sum()
        return np.log(t+v).sum()+w@((ols-mean)**2),mean
    lo,hi=0.,max(1.,np.ptp(ols)**2)
    for _ in range(70):
        a=(lo*2+hi)/3;b=(lo+hi*2)/3
        if obj(a)[0]<obj(b)[0]:hi=b
        else:lo=a
    tau=min([0.,(lo+hi)/2],key=lambda t:obj(t)[0])
    prior=obj(tau)[1]
    return ols,prior+tau/(tau+v)*(ols-prior),tau
def counts(z):
    i,j=np.triu_indices(len(z),1)
    return sign(z[i]-z[j])
def empirical():
    flow=[];grid=[];fit=[];pool=[]
    ranks=pd.read_csv('ranks.csv')
    for db,file,items in [('D','0012_dejonckheere','happy relaxed sad angry stressed'),('F','04_transfer/0037_fisher','happy angry stressed'),('P','04_transfer/0050_pronizius','stressed')]:
        df=pd.read_csv('../'+file+'_ts.tsv',sep='\t').dropna(subset=['day','beep'])
        lens=[]
        for item in items.split():
            records=[];obs=[];sp=[]
            for _,g in df.groupby('id'):
                g=g.sort_values(['day','beep'])
                dt=pd.to_datetime(g.start_time,utc=True,errors='coerce').diff().dt.total_seconds()/3600 if db=='F' else (g.ema_time.diff() if db=='P' else g.beep.diff())
                ok=(g.day.diff()==0)&(g.beep.diff()==1)&(dt>0)&(dt<24)
                p=np.c_[g[item].shift(),g[item]]
                use=ok.to_numpy()&np.isfinite(p).all(1)
                if use.sum()<20:continue
                obs.extend(g[item].dropna().values)
                records.append(score(p[use],False))
                m=(g.day<=(g.day.min()+g.day.max())/2).values
                h=[p[use&m],p[use&~m]]
                if min(map(len,h))>=8:sp.append(h)
            x=np.array(obs);assert x.min()>=0 and x.max()<=100
            z=np.array(records);d=counts(z)
            orig=np.isfinite(d[:,0])&(d[:,0]!=0)
            match=orig&np.isfinite(d).all(1)
            interior=x[(x>0)&(x<100)]
            row=dict(db=db,item=item,n=len(x),floor=(x==0).mean(),ceiling=(x==100).mean(),mid=(x==50).mean(),tens=(interior%10==0).mean(),orig=orig.sum(),common=match.sum())
            for k,label in [(1,5),(2,9)]:
                rev=d[:,0]*d[:,k]<0
                row['flip'+str(label)]=(rev&match).sum()
                valid=orig&np.isfinite(d[:,k])
                vals=[orig.sum(),(orig&~valid).sum(),(valid&(d[:,k]==0)).sum(),(valid&rev).sum(),(valid&(d[:,0]*d[:,k]>0)).sum()]
                assert vals[0]==sum(vals[1:])
                grid.append([db,item,label,*vals])
            flow.append(row)
            r=np.array([[score(p,False) for p in parts] for parts in sp])
            both=np.isfinite(r).all(1)
            chosen=np.where(both.all(1))[0]
            lens.extend([[len(p) for p in sp[l]] for l in chosen])
            estimates=[r[chosen]]
            alt=np.empty((2,len(chosen),2,3))
            for h in range(2):
                for k,step in enumerate([0,25,12.5]):
                    pp=[sp[l][h] for l in chosen]
                    if step:pp=[np.floor(p/step+.5) for p in pp]
                    ols,shrunk,tau=slopes(pp)
                    alt[0,:,h,k]=ols;alt[1,:,h,k]=shrunk
                    fit.append([db,item,h,k,tau])
            overlap=np.logical_and.reduce([(counts(u)[:,0]!=0).all(1) for u in estimates+list(alt)])
            for estimator,values in zip(['Pearson','OLS','EB'],estimates+list(alt)):
                signs=counts(values)
                sel=(signs[:,0]!=0).all(1)
                for k,label in enumerate([0,5,9]):
                    pool.append([db,item,estimator,label,len(sp),both[:,k].sum(),len(chosen),sel.sum(),(sel&(signs[:,0,k]*signs[:,1,k]<0)).sum(),(sel&(signs[:,1,k]==0)).sum(),overlap.sum(),(overlap&(signs[:,0,k]*signs[:,1,k]<0)).sum()])
        print(db,'lengths',len(lens),np.median(lens,axis=0),np.mean(np.min(lens,axis=1)>20))
        for k,st in [(5,'five'),(9,'nine')]:
            rr=ranks.query("db==@db and split=='full' and stat==@st").iloc[0]
            assert sum(f['flip'+str(k)] for f in flow if f['db']==db)==rr['count']
            assert sum(f['common'] for f in flow if f['db']==db)==rr.pairs
    pd.DataFrame(flow).to_csv('items.csv',index=False)
    pd.DataFrame(grid,columns='db item k original lost tied reversed preserved'.split()).to_csv('coverage.csv',index=False)
    pd.DataFrame(fit,columns='db item half index tau2'.split()).to_csv('slopefit.csv',index=False)
    out=pd.DataFrame(pool,columns='db item method k enough usable common pairs reversed ties overlap matchedFlip'.split())
    out.to_csv('slopes.csv',index=False)
    for (db,k),u in out.query("method=='Pearson'").groupby(['db','k']):
        st={0:'raw',5:'five',9:'nine'}[k]
        rr=ranks.query("db==@db and split=='half8' and stat==@st").iloc[0]
        assert rr.pairs==u.pairs.sum() and rr['count']==u.reversed.sum()
def bedtime():
    df=pd.read_csv('../04_transfer/0050_pronizius_ts.tsv',sep='\t').dropna(subset=['day','beep'])
    rows=[]
    for _,g in df.groupby('id'):
        g=g.sort_values(['day','beep'])
        dt=g.ema_time.diff()/3600
        p=np.c_[g.stressed.shift(),g.stressed]
        keep=(g.day.diff()==0)&(g.beep.diff()==1)&(g.beep<=4)&(dt>0)&(dt<24)&np.isfinite(p).all(1)
        if keep.sum()<20:continue
        m=g.day<=(g.day.min()+g.day.max())/2
        halves=[p[keep&m],p[keep&~m]]
        rows.append([score(p[keep],False)]+([score(x,False) for x in halves] if min(map(len,halves))>=8 else [[np.nan]*3]*2))
    records=np.array(rows)
    out=[]
    for name,x in [('full',records[:,:1]),('half',records[:,1:])]:
        xx=x[np.isfinite(x).all((1,2))]
        s=counts(xx)
        sel=(s[:,0,0]!=0) if name=='full' else (s[:,0]!=0).all(1)
        flips=(s[sel,0,:]*s[sel,1,:] if name=='half' else s[sel,0,:]*s[sel,0,:1])<0
        out.append([name,len(records),len(xx),sel.sum(),*flips.sum(0)])
    pd.DataFrame(out,columns='window enoughFull common pairs original five nine'.split()).to_csv('daytime.csv',index=False)
if __name__=='__main__':
    empirical()
    bedtime()
    sim()
