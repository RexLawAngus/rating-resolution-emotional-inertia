import fs from 'node:fs'
import assert from 'node:assert/strict'
import {createHash} from 'node:crypto'
let seed=724219
function U(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed+.5)/4294967296}
const sum=a=>a.reduce((s,x)=>s+x,0), mean=a=>a.length?sum(a)/a.length:null
const seq=n=>Array.from({length:n},(_,i)=>i)
function save(name,a){fs.writeFileSync(name+'.csv',[Object.keys(a[0]),...a.map(Object.values)].map(x=>x.join(',')).join('\n')+'\n')}
function read(path,hash,algo='sha256'){
 const b=fs.readFileSync(path)
 if(hash)assert.equal(createHash(algo).update(b).digest('hex'),hash.toLowerCase())
 return b.toString().trim().split(/\r?\n/).slice(1)
}
function metric(p){
 let x=0,y=0,u=0,v=0,c=0,d=0,s=0,i=0
 for(const [a,b] of p){
 const l=a-x,r=b-y
 x+=l/++i;y+=r/i;u+=l*(a-x);v+=r*(b-y);c+=l*(b-y)
 d+=(a-b)**2;s+=a===b
 }
 return {r:u>0&&v>0?c/Math.sqrt(u*v):null,d:Math.sqrt(d/i),s:s/i}
}
const pairs=a=>a.slice(1).map((v,i)=>[a[i],v])
const Q=(x,k,e)=>e?100*(Math.min(k-1,Math.floor(x*k/100))+.5)/k:100*Math.round(x*(k-1)/100)/(k-1)
const ks=[3,5,7,9],items=['happy','relaxed','sad','angry','stressed']
const data=[]
function add(db,id,item,p){
 if(p.length<10)return
 const a={db,id,item,n:p.length,base:metric(p)}
 for(const e of [0,1])for(const k of ks){
 const m=metric(p.map(t=>t.map(x=>Q(x,k,e))))
 if(a.base.r===null)assert.equal(m.r,null)
 a[e+'_'+k]=m
 }
 data.push(a)
}
const esm=read('0012_dejonckheere_ts.tsv','34e72297d13b90ae9b2f3c4339cdd1b5','md5').map(s=>s.split('\t').map(Number))
assert.equal(esm.length,9800)
let responses=0,clips=0
for(let i=0;i<esm.length;i+=98){
 const a=esm.slice(i,i+98)
 a.forEach(([id,t,...v],j)=>{
 assert(id===a[0][0]&&t===j+1&&v[5]===j%7+1&&v[6]===1+Math.floor(j/7))
 assert(v.slice(0,5).every(x=>Number.isNaN(x)||x>=0&&x<=100))
 responses+=Number.isFinite(v[0])
 })
 items.forEach((item,j)=>add('ESM',a[0][0],item,pairs(a).filter(([l,r])=>l[8]===r[8]).map(t=>t.map(r=>r[j+2])).filter(t=>t.every(Number.isFinite))))
}
for(let step of [1,5]){
 const a=read('paired.csv').map(s=>s.split(',')).filter(t=>+t[2]===step)
 const b=read('paired_equal.csv').map(s=>s.split(',')).filter(t=>+t[2]===step)
 for(let i=0;i<a.length;i+=5){
 let row={db:'CASE'+step,id:+a[i][0],item:+a[i][1],n:100/step-1}
 for(const [e,h] of [a,b].entries())for(let j=i;j<i+5;j++){
 const [id,m,,k,r,d,s]=h[j]
 assert(+m===row.item&&+id===row.id)
 const z={r:r===''?null:+r,d:+d*100/9,s:+s}
 if(+k===0&&e)assert.deepEqual(row.base,z)
 row[+k?e+'_'+k:'base']=z
 }
 data.push(row)
 }
}
console.log({responses,clips,rows:data.length})
const results=[],cross=[],rank=[],boot=[]
const valid=(a,k)=>a.filter(t=>t[k].r!==null)
function stats(a,k){
 const b=valid(a,'base'),g=valid(b,k)
 const avg=(ar,key)=>mean(ar.map(x=>x[key].r))
 const x=avg(b,'base'),y=avg(g,'base'),z=avg(g,k)
 const dr=g.map(t=>t[k].r-t.base.r)
 return {loss:b.length?1-g.length/b.length:null,change:g.length?z-y:null,selection:g.length?y-x:null,rmssd:mean(a.map(t=>t[k].d-t.base.d)),same:mean(a.map(t=>t[k].s-t.base.s)),absolute:mean(dr.map(Math.abs))}
}
const keys=Object.keys(stats([],'0_5'))
function combine(parts){return Object.fromEntries(keys.map(k=>[k,parts.every(p=>p[k]!=null)?mean(parts.map(p=>p[k])):null]))}
for(const db of ['ESM','CASE1','CASE5'])for(const cut of db==='ESM'?[20,10,40]:[0]){
 const all=data.filter(x=>x.db===db&&x.n>=cut)
 const split=db==='ESM'?items.map(i=>all.filter(t=>t.item===i)):[all]
 const ids=[...new Set(all.map(x=>x.id))]
 for(const e of [0,1]){
 const left=e+'_5',right=e+'_7'
 for(const [j,a] of split.entries()){
 const item=db==='ESM'?items[j]:'all'
 const common=valid(valid(a,left),right)
 const R=(g,k)=>mean(valid(g,k).map(x=>x[k].r))
 cross.push({db,cut,e,item,n:common.length,available7minus5:R(a,right)-R(a,left),matched7minus5:R(common,right)-R(common,left)})
 for(const level of ks){
 const k=e+'_'+level,b=valid(a,'base'),g=valid(b,k),delta=g.map(t=>t[k].r-t.base.r)
 const h={db,cut,e,item,level}
 results.push({...h,segments:a.length,pairs:sum(a.map(x=>x.n)),baseN:b.length,kept:g.length,raw:R(a,'base'),matched:R(g,'base'),rounded:R(g,k),...stats(a,k),up:delta.filter(x=>x>1e-10).length,down:delta.filter(x=>x< -1e-10).length,personChange:mean(ids.map(id=>stats(a.filter(x=>x.id===id),k).change).filter(x=>x!=null))})

 let total=0,flip=0,tie=0
 g.forEach((x,i)=>{for(const y of g.slice(i+1)){
 if(x.item!==y.item)continue
 const d=x.base.r-y.base.r,f=x[k].r-y[k].r
 if(Math.abs(d)<1e-10)continue
 total++;if(Math.abs(f)<1e-10)tie++;else if(d*f<0)flip++
 }})
 rank.push({...h,total,flip,tie})
 }
 }
 if(e||cut&&cut!==20)continue
 const groups=split.map(a=>ids.map(id=>a.filter(t=>t.id===id)))
 for(const level of ks){
 const k=e+'_'+level,est=combine(split.map(a=>stats(a,k)))
 const sims=seq(2000).map(()=>{
 const sample=ids.map(()=>Math.floor(U()*ids.length))
 return combine(groups.map(g=>stats(sample.flatMap(i=>g[i]),k)))
 })
 for(const metric of keys){
 const a=sims.map(t=>t[metric]).filter(x=>x!=null).sort((x,y)=>x-y)
 boot.push({db,level,metric,people:ids.length,estimate:est[metric],lo:a[Math.floor(.025*a.length)],hi:a[Math.ceil(.975*a.length)-1],draws:a.length})
 }
 }
 }
}
save('estimates',results);save('comparison',cross);save('rank',rank);save('intervals',boot)

