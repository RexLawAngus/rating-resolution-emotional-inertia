"""python compare.py path/to/extracted/version1 [Rscript]"""
import sys,subprocess,io
from pathlib import Path
import numpy as np,pandas as pd
base=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(base/'analysis'))
from analysis import poly,r
data=[];lines=[]
for db,file,items in [('D','0012','happy relaxed sad angry stressed'),('F','04_transfer/0037','happy angry stressed'),('P','04_transfer/0050','stressed')]:
 d=pd.read_table(next(base.glob(file+'*_ts.tsv'))).dropna(subset=['day','beep'])
 for _,g in d.groupby('id'):
  g=g.sort_values(['day','beep'])
  dt=pd.to_datetime(g.start_time,utc=True,errors='coerce').diff().dt.total_seconds()/3600 if db=='F' else g.ema_time.diff() if db=='P' else g.beep.diff()
  ok=(g.day.diff()==0)&(g.beep.diff()==1)&(dt>0)&(dt<24)
  for item in items.split():
   q=np.c_[g[item].shift(),g[item]]
   q=q[ok.to_numpy()&np.isfinite(q).all(1)]
   if len(q)<20:continue
   for k in [5,9]:
    p=np.floor((k-1)*q/100+.5)
    if not np.ptp(p,axis=0).all():continue
    i,j=[np.unique(v,return_inverse=True)[1] for v in p.T]
    a=np.zeros((max(i)+1,max(j)+1),int);np.add.at(a,(i,j),1)
    lines.append(' '.join(map(str,[len(a),*a.ravel()])))
    data.append((db,k,r(q),poly(p),np.any(a==0),np.mean(p==0)>=.5))
d=pd.DataFrame(data,columns='db k raw python empty floor'.split())
p=subprocess.run([sys.argv[2] if len(sys.argv)>2 else 'Rscript','--vanilla','compare.R'],input='\n'.join(lines)+'\n',stdout=subprocess.PIPE,text=True,check=True)
d[['R','warnings']]=np.loadtxt(io.StringIO(p.stdout))
d['delta']=abs(d.R-d.python);d['edge']=abs(d.python)>=.9949
out=[]
for (db,k),x in d.groupby(['db','k']):
 e=pd.read_csv(base/'expected/ordinal.csv').query('db==@db and k==@k').iloc[0]
 assert len(x)==e.kept and x.edge.sum()==e.boundary
 assert abs((x.python-x.raw).abs().mean()-e.poly)<1e-10
for db,x in [('all',d),*d.groupby('db')]:
 for k,y in [('both',x),*x.groupby('k')]:
  for group,v in [('all',y),('boundary',y[y.edge]),('interior',y[~y.edge]),('emptyCell',y[y['empty']]),('floor50',y[y.floor])]:
   if v.empty:continue
   out.append(dict(db=db,k=k,group=group,n=len(v),fail=v.R.isna().sum(),warned=(v.warnings>0).sum(),median=v.delta.median(),p95=v.delta.quantile(.95),maximum=v.delta.max(),over0001=(v.delta>.0001).sum(),over001=(v.delta>.001).sum(),pythonMAE=(v.python-v.raw).abs().mean(),rMAE=(v.R-v.raw).abs().mean()))
pd.DataFrame(out).to_csv('polycor_check.csv',index=False)
print(pd.DataFrame(out).head().to_string(index=False))
