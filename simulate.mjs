import assert from 'node:assert/strict'
import fs from 'node:fs'
let seed=931479
const U=()=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)+.5)/4294967296
const normal=()=>Math.sqrt(-2*Math.log(U()))*Math.cos(2*Math.PI*U())
function integrate(f,a,b,n=400){
 let s=f(a)+f(b)
 for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+(b-a)*i/n)
 return s*(b-a)/(3*n)
}
const tail=x=>.5-integrate(z=>Math.exp(-z*z/2)/Math.sqrt(2*Math.PI),0,Math.max(-9,Math.min(9,x)))
function population(phi,sd,k,mu){
 const t=Array.from({length:k-1},(_,i)=>(i+.5-mu)/sd)
 let m=0,s=0
 t.forEach((x,i)=>{const p=tail(x);m+=p;s+=(2*i+1)*p})
 const v=s-m*m
 const cov=integrate(r=>{
 let a=0
 for(const x of t)for(const y of t)a+=Math.exp(-(x*x+y*y-2*r*x*y)/(2*(1-r*r)))
 return a/(2*Math.PI*Math.sqrt(1-r*r))
 },0,phi,800)
 assert(v>0&&Math.abs(cov/v)<=Math.abs(phi)+1e-6)
 return cov/v
}
assert(Math.abs(population(.7,1,2,.5)-2*Math.asin(.7)/Math.PI)<1e-7)
function measure(x){
 let a=0,b=0,c=0,d=0,f=0,h=0
 const n=x.length-1
 for(let i=0;i<n;i++){
 const p=x[i],q=x[i+1]
 a+=p;b+=q;c+=p*p;d+=q*q;f+=p*q;h+=(p-q)**2
 }
 const v=(n*c-a*a)*(n*d-b*b)
 return [v>0?(n*f-a*b)/Math.sqrt(v):null,Math.sqrt(h/n)]
}
const rows=[]
function run(phi,sd,n,k,kind,edge=false){
 const N=3000,mu=edge?0:(k-1)/2,innov=kind==='normal'?normal:()=>-Math.log(U())-1
 const q=x=>Math.max(0,Math.min(k-1,Math.round(x)))
 const raw=[],a=[],b=[],both=[],ad=[],bd=[],dd=[],abs=[]
 const scale=Math.sqrt(1-phi*phi)
 for(let rep=0;rep<N;rep++){
 let z=normal()
 if(kind!=='normal')for(let j=0;j<300;j++)z=phi*z+scale*innov()
 const x=Array.from({length:n},()=>sd*(z=phi*z+scale*innov()))
 const [r]=measure(x),[l,d]=measure(x.map(t=>q(t+mu))),[h,e]=measure(x.map(t=>q(t+mu+.5)))
 raw.push(r);dd.push(e-d)
 if(l!==null){a.push(l);ad.push(l-r)}
 if(h!==null){b.push(h);bd.push(h-r)}
 if(l!==null&&h!==null){both.push(h-l);abs.push(Math.abs(h-l))}
 }
 const avg=t=>t.length?t.reduce((u,v)=>u+v,0)/t.length:null
 const se=t=>{const m=avg(t);return t.length>1?Math.sqrt(avg(t.map(x=>(x-m)**2))/(t.length-1)):null}
 const pop=m=>kind==='normal'?population(phi,sd,k,m):null
 rows.push({phi,sd,n,k,kind,edge,reps:N,popCenter:pop(mu),popThreshold:pop(mu+.5),raw:avg(raw),centerN:a.length,thresholdN:b.length,center:avg(a),threshold:avg(b),biasCenter:avg(ad),biasThreshold:avg(bd),both:both.length,paired:avg(both),mcse:se(both),abs:avg(abs),rmssdShift:avg(dd)})
}
for(const p of [-.4,0,.3,.7,.95])for(const s of [.15,.2,.4,.8])for(const n of [30,100,300])for(const k of [3,5,7,9])run(p,s,n,k,'normal')
for(const p of [0,.7,.95])for(const s of [.2,.4,.8]){
 run(p,s,100,5,'skew')
 run(p,s,100,5,'normal',true)
}
fs.writeFileSync('simulation.csv',[Object.keys(rows[0]),...rows.map(Object.values)].map(x=>x.join(',')).join('\n')+'\n')
console.log(rows.find(x=>x.phi===.7&&x.sd===.2&&x.n===100&&x.k===5))


