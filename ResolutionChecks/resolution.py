"""Run python resolution.py input.csv > summary.csv (Python 3.10+, standard library).
CSV columns: id,item,day,beep,rating. Numeric day, integer scheduled beep,
one row per prompt and item. Keep original schedule numbers. Missing ratings
are blank. Optional hour is elapsed time in hours on a common timeline.
Use the full day range for each person, even on days with missing ratings.
"""
import csv,sys,math,statistics as st
from itertools import combinations,groupby
from collections import defaultdict

def sign(x):
    return 0 if abs(x)<1e-10 else (1 if x>0 else -1)

def estimate(rows,rule):
    def code(x):
        if not rule:return x
        if rule>0:return math.floor((rule-1)*x/100+.5)
        return min(-rule-1,math.floor(-rule*x/100))
    a,b=zip(*[(code(x),code(y)) for _,x,y in rows])
    return st.correlation(a,b) if min(a)!=max(a) and min(b)!=max(b) else None

def records(rows):
    people=defaultdict(dict); days=defaultdict(set)
    for r in rows:
        p=r['id'];d=float(r['day']);n=float(r['beep'])
        if not p.strip() or not r['item'].strip() or not d.is_integer() or not n.is_integer():raise ValueError('Need id, item and integer day and beep')
        d,n=int(d),int(n)
        days[p].add(d); g=people[r['item'],p]
        if (d,n) in g:raise ValueError('Duplicate prompt')
        if not r['rating'].strip():v=None
        else:
            v=float(r['rating'])
            if not 0<=v<=100:raise ValueError('Expected 0-100 ratings')
        h=float(r['hour'] or 'nan') if 'hour' in r else n
        g[d,n]=(v,h)
    result=[]
    for (item,p),g in people.items():
        pairs=[]
        for (day,n),(v,t) in g.items():
            u,s=g.get((day,n-1),(None,None))
            if u is not None and v is not None and 0<t-s<24:pairs.append((day,u,v))
        if len(pairs)<20:continue
        mid=(min(days[p])+max(days[p]))/2
        periods=[pairs,[z for z in pairs if z[0]<=mid],[z for z in pairs if z[0]>mid]]
        result.append((item,len(pairs),[[estimate(z,k) for k in (0,5,9,-5,-9)] for z in periods if len(z)>=8]))
    return result

def summarize(data):
    mean=lambda v:st.mean(v) if v else None
    names=['raw','anchor5','anchor9','equal5','equal9']
    for part in ('full','halves'):
        for mask in [(0,1,2),(0,3,4),(0,1,2,3,4)]:
            rows=[(it,n,x[:1] if part=='full' else x[1:]) for it,n,x in data if part=='full' or len(x)==3]
            good=[(it,x) for it,n,x in rows if all(y[k]!=None for y in x for k in mask)]
            counts=defaultdict(int)
            for item,group in groupby(sorted(good,key=lambda z:z[0]),lambda z:z[0]):
                for (_,x),(_,y) in combinations(group,2):
                    dif=[x[0][k]-y[0][k] for k in mask]
                    start=[sign(u) for u in dif]
                    counts['pre']+=1
                    for k,v in zip(mask,start): counts[k,'first']+=v==0
                    if not start[0] or (part=='halves' and 0 in start):continue
                    counts['pairs']+=1
                    rawflip=sign(x[-1][0]-y[-1][0])*start[0]<0
                    gap=sum(abs(dif[0])>=q for q in (.05,.1,.2))
                    counts[gap]+=1
                    for k,v in zip(mask,start):
                        end=sign(x[-1][k]-y[-1][k])
                        flip=end*(start[0] if part=='full' else v)<0
                        counts[k,'ties']+=end==0
                        if part=='halves':
                            counts[k,'added']+=flip and not rawflip
                            counts[k,'removed']+=rawflip and not flip
                        counts[k,'flip']+=flip
                        counts[k,gap]+=flip
            for k in mask:
                raw=[x[0][0] for _,_,x in rows if all(y[0]!=None for y in x)]
                kept=[x[0] for _,_,x in rows if all(y[k]!=None for y in x)]
                change=composition=None
                if part=='full' and kept:
                    change=mean([v[k]-v[0] for v in kept])
                    composition=mean([v[0] for v in kept])-mean(raw)
                m=counts['pairs']
                yield dict(part=part,match={3:'anchor' if mask[1]==1 else 'equal',5:'all'}[len(mask)],rule=names[k],records=len(rows),promptPairs=sum(n for _,n,_ in rows),raw=len(raw),kept=len(kept),loss=1-len(kept)/len(raw) if raw else None,change=change,composition=composition,common=len(good),before=counts['pre'],firstTies=counts[k,'first'],excluded=counts['pre']-m,pairs=m,ties=counts[k,'ties'],flips=counts[k,'flip'],rate=counts[k,'flip']/m if m else None,added=counts[k,'added'] if part=='halves' else None,removed=counts[k,'removed'] if part=='halves' else None,**{f'bin{i}':f"{counts[k,i]}/{counts[i]}" for i in range(4)})

if __name__=='__main__':
    with open(sys.argv[1],encoding='utf-8-sig',newline='') as f:data=records(csv.DictReader(f))
    if not data:sys.exit('No record has 20 valid prompt pairs.')
    result=list(summarize(data))
    w=csv.DictWriter(sys.stdout,fieldnames=result[0].keys());w.writeheader();w.writerows(result)
