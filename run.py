from pathlib import Path
import subprocess,sys,os
import pandas as pd
home=Path(__file__).resolve().parent
for f in ['0012_dejonckheere_ts.tsv','04_transfer/0037_fisher_ts.tsv','04_transfer/0050_pronizius_ts.tsv']+[f'annotations/sub_{i}.csv' for i in range(1,31)]:
 if not (home/f).is_file():raise SystemExit('Missing '+f+'. See README.md for data access.')
for cmd in [['node','simulate.mjs'],['node','pilot.mjs'],['node','pilot.mjs','--equal'],['node','empirical.mjs']]:
 subprocess.run(cmd,cwd=home,check=True,stdout=subprocess.DEVNULL)
for f in ['analysis.py','verify.py','extensions.py','figures.py']:
 subprocess.run([sys.executable,f],cwd=home/'analysis',check=True)
for f in (home/'expected').glob('*.csv'):
 obs=home/('analysis' if f.stem not in ['simulation','estimates','intervals'] else '.')/f.name
 pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(obs),check_exact=False,rtol=1e-6,atol=1e-8)
print('All 18 aggregate checks passed.')
