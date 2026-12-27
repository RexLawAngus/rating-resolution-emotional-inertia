import sys,io,subprocess
import pandas as pd
from pathlib import Path
base=Path(sys.argv[1])
def check(t,target):
 p=subprocess.run([sys.argv[2] if len(sys.argv)>2 else 'Rscript','--vanilla','resolution.R','-'],input=t.to_csv(index=False),text=True,stdout=subprocess.PIPE,check=True)
 pd.testing.assert_frame_equal(pd.read_csv(io.StringIO(p.stdout)),target.reset_index(drop=True),check_dtype=False,atol=1e-10,rtol=0)
from resolution import summarize,records
t=pd.read_csv('example.csv',dtype=str,keep_default_na=False)
check(t,pd.DataFrame(summarize(records(t.to_dict('records')))).astype({'added':float,'removed':float}))
expected=pd.read_csv('diagnostics.csv')
for db,file,items in [('D','0012','happy relaxed sad angry stressed'),('F','04_transfer/0037','happy angry stressed'),('P','04_transfer/0050','stressed')]:
 d=pd.read_table(next(base.glob(file+'*_ts.tsv'))).dropna(subset=['day','beep'])
 d['hour']=d.beep if db=='D' else d.ema_time if db=='P' else (pd.to_datetime(d.start_time,utc=True,errors='coerce')-pd.Timestamp('2000',tz='UTC'))/pd.Timedelta('1h')
 t=d.melt(['id','day','beep','hour'],items.split(),'item','rating').fillna('').astype(str)
 for item in ['total']+items.split():
  check(t if item=='total' else t[t.item==item],expected[(expected.db==db)&(expected.item==item)].iloc[:,2:])
  print(db,item,'OK',flush=True)
