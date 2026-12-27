import fs from 'node:fs'
import assert from 'node:assert/strict'
const mean=a=>a.reduce((s,x)=>s+x,0)/a.length
const avg=a=>a.length?mean(a):null
const equal=process.argv.includes('--equal')
const score=(x,k)=>!k?x:equal?
 0.5+9*(Math.min(k-1,Math.floor((x-0.5)*k/9))+0.5)/k:
 0.5+9*Math.round((x-0.5)*(k-1)/9)/(k-1)
function metrics(x){
 const a=x.slice(0,-1), b=x.slice(1), ma=mean(a),mb=mean(b)
 let u=0,v=0,c=0,n=0,d=0
 a.forEach((z,i)=>{u+=(z-ma)**2;v+=(b[i]-mb)**2;c+=(z-ma)*(b[i]-mb);n+=z!==b[i];d+=(z-b[i])**2})
 return {r:a.every(z=>z===a[0])||b.every(z=>z===b[0])?null:c/Math.sqrt(u*v),rmssd:Math.sqrt(d/a.length),repeat:1-n/a.length,run:x.length/(1+n)}
}
const ks=[0,3,5,7,9],example=[5.1,5.4,4.8,5.3,4.7,5.2]
assert.equal(metrics(example.map(Math.round)).r,null)
assert.equal(metrics([1,2,1,2]).r,-1)
console.log(metrics(example))
const rows=[],sample=[]
for(let id=1;id<=30;id++){
 const groups=Array.from({length:9},()=>[])
 let last=0
 for(const line of fs.readFileSync('annotations/sub_'+id+'.csv','utf8').trim().split(/\r?\n/).slice(1)){
 const [t,,x,m]=line.split(',').map(Number)
 if(m>=1&&m<=8){
 assert(x>=0.5&&x<=9.5,[id,x].join())
 const g=groups[m]
 assert(!g.length||last===m&&t>g.at(-1)[0])
 g.push([t,x])
 }
 last=m
 }
 for(let movie=1;movie<=8;movie++){
 const g=groups[movie];let j=0
 const series=Array.from({length:100},(_,i)=>{
 const t=g[0][0]+1000*i
 while(j+1<g.length&&Math.abs(g[j+1][0]-t)<Math.abs(g[j][0]-t))j++
 if(Math.abs(g[j][0]-t)>=150)return null
 sample.push(g[j][1]);return g[j][1]})
 if(series.includes(null)){console.log("excluded",id,movie);continue} 
 for(const step of [1,5])for(const k of ks)
 rows.push({id,movie,step,k,...metrics(series.filter((_,i)=>i%step===0).map(x=>score(x,k)))})
 }
}
function save(name,a){fs.writeFileSync(name+(equal?'_equal':'')+'.csv',[Object.keys(a[0]),...a.map(Object.values)].map(r=>r.join(',')).join('\n')+'\n')}
console.log(Math.min(...sample),Math.max(...sample));save('paired',rows)
const out=[]
for(const step of [1,5])for(const k of ks.slice(1))for(const metric of Object.keys(metrics(example))){
 const get=q=>rows.filter(r=>r.step===step&&r.k===q)
 const base=get(0),coarse=get(k)
 const pairs=base.map((r,i)=>{assert(r.id===coarse[i].id&&r.movie===coarse[i].movie);return [r[metric],coarse[i][metric],r.movie]}).filter(([a,b])=>a!==null&&b!==null)
 let flips=0,ties=0,total=0
 pairs.forEach(([a,b,m],i)=>{for(const [x,y,h] of pairs.slice(i+1)){
 if(h!==m||Math.abs(a-x)<1e-10)continue
 total++
 if(Math.abs(b-y)<1e-10)ties++
 else if((a-x)*(b-y)<0)flips++
 }})
 const delta=pairs.map(([a,b])=>b-a)
 out.push({step,k,metric,baseN:base.filter(r=>r[metric]!==null).length,pairedN:pairs.length,baseAll:avg(base.map(r=>r[metric]).filter(x=>x!==null)),baseMatched:avg(pairs.map(p=>p[0])),rounded:avg(pairs.map(p=>p[1])),change:avg(delta),up:delta.filter(x=>x>1e-10).length,down:delta.filter(x=>x< -1e-10).length,total,flips,ties})
}
save('summary',out)





const common=[]
for(const step of [1,5]){
 const by=new Map()
 for(const row of rows.filter(r=>r.step===step)){
 const key=row.id+'_'+row.movie
 if(!by.has(key))by.set(key,new Map())
 by.get(key).set(row.k,row.r)
 }
 const g=[...by.values()].filter(m=>ks.every(k=>Number.isFinite(m.get(k))))
 for(const k of ks)common.push({step,k,n:g.length,r:avg(g.map(m=>m.get(k)))})
}
save('common',common)
