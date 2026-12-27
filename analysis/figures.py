from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
import pandas as pd,pypdfium2 as pdf
fm.registerFontFamily('Helvetica')
ink='#122937';blue='#176882';red='#B84C29';gray='#AAB5C1'
def label(x,y,t,size=8,b=False,center=False):
 c.setFont('Helvetica-Bold' if b else 'Helvetica',size);c.setFillColor(ink)
 (c.drawCentredString if center else c.drawString)(x,H-y,t)
def line(x,y,u,v,col=ink,w=.65):
 c.setStrokeColor(col);c.setLineWidth(w);c.line(x,H-y,u,H-v)
def dot(x,y,col,sq=False):
 c.setFillColor(col)
 if sq:c.rect(x-2.4,H-y-2.4,4.8,4.8,fill=1,stroke=0)
 else:c.circle(x,H-y,2.6,fill=1,stroke=0)
def end(f):
 c.save();doc=pdf.PdfDocument(f+'.pdf')
 for suffix,dpi in [('_preview',120),('',450)]:doc[0].render(scale=dpi/72).to_pil().save(f+suffix+'.png',dpi=(dpi,dpi))
def key(x,y,colors,names):
 for j,(col,s) in enumerate(zip(colors,names)):
  dot(x,y,col,col==red);label(x+6,y+3,s);x+=fm.stringWidth(s,'Helvetica',8)+23
import numpy as np
names=['Dejonckheere','Fisher','Pronizius']
def start(height):
 global H,c
 H=height;c=Canvas('fig'+str(num)+'.pdf',pagesize=(510,H))
def path(x,y,col,w=1):
 for i in range(1,len(y)):line(x[i-1],y[i-1],x[i],y[i],col,w)
def axis(x,y,w,h,ticks,lo,hi):
 for t in ticks:
  v=y+h*(hi-t)/(hi-lo)
  line(x,v,x+w,v,gray,.38);label(x-14,v+3,'%g'%t,8,False,True)
num=1;start(303)
xx=np.arange(20)
x=np.array([47,53,56,58,62,66,69,61,57,49,43,38,35,40,45,52,58,64,59,54],float)
examples=[]
for j,(v,title,col) in enumerate(zip([x,25*np.floor(x/25+.5),12.5*np.floor(x/12.5+.5)],['A   Original','B   Five levels','C   Nine levels'],[ink,red,blue])):
 y=21+94*j
 label(8,y-7,title,10,True)
 axis(33,y,290,52,[25,50,75],25,75)
 X=33+xx*290/19;Y=y+75-v*1.04+3
 path(X,Y,col,1.2)
 for u,z in zip(X,Y):dot(u,z,col,j==1)
 if j==2:
  for k in [1,5,10,15,20]:label(X[k-1],y+65,str(k),8,False,True)
  label(175,y+80,'Occasion',9,False,True)
 a=np.diff(v);examples.append([np.corrcoef(v[:-1],v[1:])[0,1],np.sqrt(np.mean(a*a)),100*np.mean(a==0)])
label(350,14,'D   Summary by resolution',10,True)
for k,t in enumerate(['Original','Five','Nine']):label(413+k*39,39,t,8,True,True)
for j,t in enumerate(['Lag-one r','RMSSD','Repeat %']):
 y=61+37*j;label(346,y,t,8)
 for k in range(3):label(413+k*39,y,format(examples[k][j],'.2f' if j<2 else '.1f'),9,False,True)
 line(346,y+10,505,y+10,gray,.45)
label(346,192,'All scores use 0–100 units.',8)
label(346,208,'The observation times are fixed.',8)
print('example',examples)
end('fig1')
num=2;start(345)
s=pd.read_csv('../simulation.csv').query('kind=="normal" and edge==False')
for j,t in enumerate(['A   Population correlation','B   Alignment contrast','C   Population correlation by scale','D   Estimable records (%)']):
 x=40+j%2*254;y=40+j//2*172
 label(x-32,y-25,t,10,True)
 if j==1:
  label(x-14,y-9,'Threshold minus anchor (r)',8)
  for u,p in enumerate([.95,.7,.3,0,-.4]):
   label(x-15,y+12+18*u,str(p),8,False,True)
   for k,r in enumerate(s[(s.k==5)&(s.n==100)&(s.phi==p)].sort_values('sd').itertuples()):
    diff=r.popThreshold-r.popCenter
    c.setFillColorRGB(*[1-(1-v)*min(.85,abs(diff)*2) for v in ([.37,.65,.73] if diff>=0 else [.89,.55,.36])])
    c.rect(x+49*k,H-y-18*u-17,48,17,fill=1,stroke=0)
    label(x+24+49*k,y+12+18*u,format(diff if abs(diff)>.0005 else 0,'.3f'),8,False,True)
  for k,tick in enumerate(['.15','.20','.40','.80']):label(x+24+49*k,y+101,tick,8,False,True)
  label(x+96,y+117,'SD / spacing  (rows: original r)',8,False,True)
  continue
 z=s.query('phi==.7 and n==100')
 z=z[z.sd==.2].sort_values('k') if j==2 else z[z.k==5].sort_values('sd')
 key(x+2,y-11,[blue,red],['Anchor','Threshold'])
 axis(x,y,197,90,[0,25,50,75,100] if j==3 else [0,.2,.4,.6,.8],0,100 if j==3 else .8)
 if j!=3:
  c.setDash(3,2);line(x,y+11.25,x+197,y+11.25);c.setDash()
 X=x+np.linspace(4,193,4)
 for k,col in enumerate([blue,red]):
  v=(z.thresholdN if k else z.centerN)/3000 if j==3 else (z.popThreshold if k else z.popCenter)/.8
  Y=y+90-90*np.array(v);path(X,Y,col)
  for u,o in zip(X,Y):dot(u,o,col,col==red)
 for u,tick in zip(X,['3','5','7','9'] if j==2 else ['.15','.20','.40','.80']):label(u,y+103,tick,8,False,True)
 label(x+97,y+119,'Levels at SD / spacing = .20' if j==2 else 'SD / spacing',8,False,True)
end('fig2')
num=3;start(355)
co=pd.read_csv('cohorts.csv')
assert len(co)==36 and not co.duplicated(['width','sd','n','k']).any()
def symbol(x,y,k):
 if k==0:
  c.setFillColor(ink);p=c.beginPath();p.moveTo(x,H-y+3.3);p.lineTo(x-3.2,H-y-2.6);p.lineTo(x+3.2,H-y-2.6);p.close();c.drawPath(p,fill=1,stroke=0)
 else:dot(x,y,red if k==5 else blue,k==5)
def fmt(v):return f'{v*100:.1f}'
for j,(tag,var) in enumerate([('A   Incorrect order vs. true inertia (%)','latentWrong'),('B   Reversals between periods (%)','latentCross')]):
 x=35+252*j
 label(x-24,15,tag,10,True)
 def number(u,y,txt,bold=False):
  c.setFillColor('#FFFFFF');c.rect(u-15,H-y-1.6,30,8.5,fill=1,stroke=0)
  label(u,y,txt,8,bold,True)
 for tick in [0,10,20,30,40,50]:
  line(x,133-tick*1.92,x+202,133-tick*1.92,gray,.32)
  label(x-14,136-tick*1.92,str(tick),8,False,True)
 for width,col,shape in [(.1,ink,0),(.4,blue,9)]:
  a=co[(co.width==width)&(co.sd==10)&(co.k==0)].sort_values('n')
  X=x+np.array([10,99,188])
  Y=133-192*a[var].values
  if width==.4:c.setDash(4,2)
  path(X,Y,col,1.1);c.setDash()
  for k,(u,y,val) in enumerate(zip(X,Y,a[var])):
   symbol(u,y,shape)
   number(u,y+(-7 if width==.1 else 12),fmt(val))
  number(x+135,(Y[1]+Y[2])/2+(-9 if width==.1 else 15),'Narrow' if width==.1 else 'Wide',True)
 for u,n in zip(X,[10,30,100]):label(u,146,str(n),8,False,True)
 label(x+99,160,'Observations per period',8.5,False,True)
for j,width in enumerate([.1,.4]):
 x=94+j*252
 label(x-83,187,['C   Narrow range (.30 to .50)','D   Wide range (0 to .80)'][j],10,True)
 sub=co[(co.width==width)&(co.sd==10)&(co.n==30)].set_index('k')
 assert len(sub)==3
 for tick in range(0,51,10):
  u=x+tick*2.85;line(u,218,u,318,gray,.45);label(u,331,str(tick),8,False,True)
 for l,var in enumerate(['same','wrong','cross']):
  y=233+35*l
  label(x-83,y+3,['Vs. unrounded','Vs. true order','Across periods'][l],8.5)
  for k,offset in [(0,-8),(5,0),(9,8)]:
   if var=='same' and k==0:continue
   symbol(x+sub.loc[k,var]*285,y+offset,k)
for x,k,txt in [(152,0,'Unrounded'),(238,5,'Five levels'),(318,9,'Nine levels')]:
 symbol(x,204,k);label(x+7,207,txt,8.5)
label(256,347,'Comparisons with opposite order (%)',8.5,False,True)
end('fig3')
num=4;start(385)
arr=[]
for j,db in enumerate('DFP'):
 z=np.load(db+'_local.npy').reshape(-1,3);z=z[np.isfinite(z[:,1])]
 r,v=z[:,0],z[:,1];d=v-r;arr.append(d)
 print(db,len(d),(d>0).sum(),(d<0).sum(),np.quantile(d,[.1,.5,.9]),np.mean(abs(d)))
 x=66+245*(j%2);y=32+190*(j//2)
 label(x-54,y-17,'ABC'[j]+'   '+names[j]+'   (n = '+str(len(d))+')',10,True)
 line(x,y,x,y+129);line(x,y+129,x+129,y+129)
 line(x,y+129,x+129,y,gray,.8)
 for tick in [-1,-.5,0,.5,1]:
  u=64.5*(tick+1);label(x+u,y+141,'%g'%tick,8,False,True);label(x-13,y+132-u,'%g'%tick,8,False,True)
 label(x+65,y+156,'Original r',8,False,True)
 c.saveState();c.translate(x-31,H-y-64);c.rotate(90);label(0,H,'Five-level r',8,False,True);c.restoreState()
 c.saveState();c.setFillColor(blue);c.setFillAlpha(.48)
 for u,t in zip(r,v):c.circle(x+64.5*(u+1),H-y-64.5*(1-t),1.6,stroke=0,fill=1)
 c.restoreState()
label(257,205,'D   Five-level minus original r',10,True)
label(257,223,'Median and 10th–90th percentiles',8)
def X(v):return 417+v*330
line(417,235,417,349,gray)
for j,d in enumerate(arr):
 y=253+37*j;label(257,y+3,names[j],8);l,m,h=np.quantile(d,[.1,.5,.9]);line(X(l),y,X(h),y,blue,1.6);dot(X(m),y,blue)
for t in [-.2,-.1,0,.1,.2]:label(X(t),364,'%g'%t,8,False,True)
end('fig4')
num=5;start(201)
g=pd.read_csv('gaps.csv')
key(184,32,[red,blue],['5 levels','9 levels'])
for j,db in enumerate('DFP'):
 x=28+j*168;y=48
 label(x-20,15,'ABC'[j]+'   '+names[j],10,True)
 axis(x,y,132,97,[0,10,20,30,40,50],0,50)
 sub=g[g.db==db];X=x+np.array([8,46,84,122])
 for k,col in enumerate([red,blue]):
  Y=y+97-194*np.array(sub['flip'+str(5+4*k)]/sub.pairs)
  path(X,Y,col)
  for u,t in zip(X,Y):dot(u,t,col,col==red)
 for u,t,n in zip(X,['<.05','.05–.10','.10–.20','≥.20'],sub.pairs):
  label(u,158,t,7.6,False,True);label(u,171,str(n),7.5,False,True)
label(31,34,'Reversals (%)',8)
label(254,194,'Absolute gap in original r  (eligible pair counts below each bin)',9,False,True)
end('fig5')
H=306;c=Canvas('fig6.pdf',pagesize=(510,H))
r=pd.read_csv('ranks.csv')
for j,(title,split,stats,ticks) in enumerate([
 ('A   Same-record reversals (%)','full',['five','nine'],[0,5,10,15,20]),
 ('B   Cross-period reversals (%)','half8',['raw','five','nine'],[0,15,30,45,60]),
 ('C   Extra cross-period reversals (pp)','half8',['five-raw','nine-raw'],[-10,-5,0,5,10]),
 ('D   Cross-period: 5 minus 9 (pp)','half8',['five-nine'],[-10,-5,0,5,10])]):
 x=83+252*(j%2);y=150*(j//2)
 label(x-76,y+16,title,9,True)
 cols=[[red,blue],[ink,red,blue],[red,blue],[red,blue]][j]
 key(x-54,y+30,cols,[['5 levels','9 levels'],['Original','5 levels','9 levels'],['5 vs original','9 vs original'],['5 minus 9']][j])
 def X(v):return x+(v-ticks[0])*160/(ticks[-1]-ticks[0])
 for t in ticks:
  line(X(t),y+41,X(t),y+132,ink if t==0 else gray,.45);label(X(t),y+144,str(t),8,False,True)
 for i,db in enumerate('DFP'):
  h=y+55+i*31;label(x-76,h+3,['Dejonckheere','Fisher','Pronizius'][i])
  for k,stat in enumerate(stats):
   z=r[(r.db==db)&(r.split==split)&(r.stat==stat)].iloc[0]
   assert ticks[0]<=z.lo*100<=z.hi*100<=ticks[-1]
   v=h+8*(k-(len(stats)-1)/2)
   line(X(z.lo*100),v,X(z.hi*100),v,cols[k],1.1)
   dot(X(z.rate*100),v,cols[k],cols[k]==red)
end('fig6')

