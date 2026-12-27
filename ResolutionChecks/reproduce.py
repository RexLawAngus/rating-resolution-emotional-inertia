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
 data=records(t.to_dict('records'))
 for item in ['total']+items.split():
  for row in summarize([r for r in data if item=='total' or r[0]==item]):out.append(dict(db=db,item=item,**row))
z=pd.DataFrame(out)
z.to_csv('diagnostics.csv',index=False)
for r in z.query("item=='total' and match=='anchor'").itertuples():
 k={'raw':'raw','anchor5':'five','anchor9':'nine'}[r.rule]
 if r.part=='full' and k=='raw':continue
 split='full' if r.part=='full' else 'half8'
 ref=pd.read_csv(base/'expected/ranks.csv').query('db==@r.db and split==@split and stat==@k').iloc[0]
 assert (r.pairs,r.flips)==(ref.pairs,ref['count'])
print(z.query("item=='total' and (part=='halves' and match=='anchor' or part=='full' and match in ['all','equal'])")[['db','part','match','rule','raw','kept','before','firstTies','excluded','pairs','ties','flips','rate']].to_string(index=False))
print(z.query("db=='D' and item in ['happy','sad','angry'] and part=='full' and rule in ['anchor5','equal5']")[['item','match','rule','kept','pairs','rate']])
