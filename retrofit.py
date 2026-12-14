"""Incremental fan cost versus fixed-duty compressor savings. SI units."""
import numpy as np,pandas as pd,itertools
a=pd.read_csv('pump.csv').pivot(index=['site','H','temp','phi'],columns='layout',values='W')
inputs=pd.read_csv('inputs.csv')
a['gain']=a.mixed-a.separate
a['flow']=[inputs[inputs.site==s].m3s.sum() for s in a.index.get_level_values(0)]
for eta in (.4,.6,.8):a[f'Pa_{eta}']=eta*a.gain/a.flow
a.to_csv('thresholds.csv')
print(a.query('temp==60 and phi==0.45')[['gain','Pa_0.6']])
rows=[];allroots=[];err=[]
for site,t in inputs.groupby('site'):
 if site=='AAU':t=t.groupby('rack')[['W','m3s']].sum()
 n=len(t);V=t.m3s.to_numpy();P=t.W.to_numpy()
 Z=np.array([[i>>k&1 for k in range(n)] for i in range(1,2**(n-1))])
 F=np.column_stack([Z@V,(1-Z)@V]); C=1207.2*F
 x=np.column_stack([Z@P,(1-Z)@P])/C
 U=-np.log(.35)*1207.2*V.sum()
 def duty(d,opt):
  b=np.maximum(x-d[:,None],0)
  if opt:
   # Equate the two marginal heat gains and project onto [0,U].
   l=np.log(np.maximum(b,1e-100))
   ua=np.clip((l[:,0]-l[:,1]+U/C[:,1])/(1/C).sum(1),0,U)
  else:ua=U*C[:,0]/C.sum(1)
  return (C*b*(-np.expm1(-np.column_stack([ua,U-ua])/C))).sum(1),ua
 for H,opt in itertools.product([100,250,500,1000,1500],[False,True]):
  lo=np.zeros(len(F));hi=x.max(1)
  W=lambda d:H*(38-d)/(.45*333.15)
  for _ in range(55):
   d=(lo+hi)/2;ok=duty(d,opt)[0]>=H-W(d)
   lo=np.where(ok,d,lo);hi=np.where(ok,hi,d)
  Q,ua=duty(d,opt)
  assert np.max(abs(Q-H+W(d)))<1e-8
  if opt:
   r=np.linspace(0,1,1001)
   grid=(C[:,0]*np.maximum(x[:,0]-d,0))[:,None]*(-np.expm1(-U*r/C[:,0,None]))+(C[:,1]*np.maximum(x[:,1]-d,0))[:,None]*(-np.expm1(-U*(1-r)/C[:,1,None]))
   gap=Q-grid.max(1);assert gap.min()>-1e-8;err.append(gap.max())
  gain=a.loc[(site,H,60,.45),'mixed']-W(d)
  if not opt:assert gain.max()<=a.loc[(site,H,60,.45),'gain']+1e-9
  for i in range(len(F)):allroots.append([site,H,opt,i+1,d[i],ua[i]/U,gain[i],F[i,0]])
  for v,L,K,eta in itertools.product([1,2,3,4],[1,3,6],[.25,1,2],[.4,.6,.8]):
   D=np.sqrt(4*F/(np.pi*v));Re=1.2*v*D/1.81e-5
   assert Re.min()>4000
   dp=.6*v*v*(.3164*Re**(-.25)*L/D+K)
   for fan,cost in [('independent',(F*dp).sum(1)/eta),('common',V.sum()*dp.max(1)/eta)]:
    net=gain-cost
    j=net.argmax()
    rows.append([site,H,opt,v,L,K,eta,fan,j+1,gain[j],cost[j],net[j],max(0,net[j]),(net>1e-9).sum()])
b=pd.DataFrame(rows,columns='site H optimized v L K eta fan mask gain fan_W net_W chosen_W viable'.split())
b.to_csv('retrofit.csv',index=False)
pd.DataFrame(allroots,columns='site H optimized mask d UA_fraction gain_W flow1'.split()).to_csv('roots.csv',index=False)
print('Grid error W',max(err))
print(b.assign(win=b.net_W>1e-9).groupby(['site','optimized','fan']).win.agg(['sum','count']))
print(b.query("fan=='independent' and L==3 and K==1 and eta==0.6 and H==500").round(4).to_string(index=False))
# Hold the PSNC design selected at 500 W and 2 m/s fixed at other heating duties.
p=inputs.query("site=='PSNC'")
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
plot=Canvas('Net.pdf',pagesize=(555,218),invariant=1)
def label(x,y,s,c='#183448',n=10):
 plot.setFillColor(HexColor(c));plot.setFont('Helvetica',n);plot.drawCentredString(x,y,s)
def segment(x,y,X,Y,c,w):
 plot.setStrokeColor(HexColor(c));plot.setLineWidth(w);plot.line(x,y,X,Y)
data=[]
for k,(mask,color) in enumerate([(179,'#127775'),(72,'#B74620')]):
 z=np.array([mask>>j&1 for j in range(len(p))],bool)
 F=np.array([p.m3s[z].sum(),p.m3s[~z].sum()]);C=F*1207.2
 x=np.array([p.W[z].sum(),p.W[~z].sum()])/C
 UA=-np.log(.35)*(C if k==0 else np.array([C.sum(),0.]))
 for h in [100,250,500,1000,1500]:
  W=lambda d:h*(38-d)/(.45*333.15)
  R=lambda d:np.dot(C*(-np.expm1(-UA/C)),np.maximum(x-d,0))-h+W(d)
  if R(0)<0:
   data.append([mask,h,False,None,None]);continue
  lo=0.;hi=x.max()
  for _ in range(60):
   d=(lo+hi)/2
   if R(d)>0:lo=d
   else:hi=d
  gain=a.loc[('PSNC',h,60,.45),'mixed']-W(d)
  def fan(v):
   D=np.sqrt(4*F/(np.pi*v));re=1.2*v*D/1.81e-5
   return F@(v*v*(.3164*re**(-.25)*3/D+1))
  data.append([mask,h,True,gain,gain-fan(2)])
  if h==500:
   assert abs(gain-fan(2)-b.query("site=='PSNC' and H==500 and eta==.6 and v==2 and L==3 and K==1 and fan=='independent' and mask==@mask").net_W.iloc[0])<1e-9
   X=lambda v:42+143*(v-1);Y=lambda v:105+11*v
   if not k:
    for value in [-8,-6,-4,-2,0,2,4,6]:
     segment(42,Y(value),471,Y(value),'#B6C5CA' if value else '#163D54',.5 if value else 1.2);label(28,Y(value)-3,str(value))
    for v in range(1,5):label(X(v),4,str(v))
    label(511,4,'Speed (m/s)',n=9);label(89,201,'Net saving (W)')
   label(237+182*k,201,['Proportional conductance','Optimized conductance'][k],color)
   segment(149+182*k,204,165+182*k,204,color,2)
   for v in np.linspace(1,4,151)[:-1]:segment(X(v),Y(gain-fan(v)),X(v+.02),Y(gain-fan(v+.02)),color,2)
   lo=1.;hi=4.
   for _ in range(50):
    v=(lo+hi)/2
    if fan(v)>gain:hi=v
    else:lo=v
   plot.setFillColor(HexColor(color));plot.circle(X(v),Y(0),3.4,stroke=0,fill=1)
   label(X(v)+20,115,'%.2f'%v,color)
   print(mask,'break-even',v)
fixed=pd.DataFrame(data,columns=['mask','H','feasible','gain','net'])
fixed.to_csv('fixed_duty.csv',index=False);print(fixed)
plot.save()
# One physical design across five heating duties. Search 101 conductance fractions per split.
res=[]
z=np.array([[i>>j&1 for j in range(9)] for i in range(1,256)])
F=np.stack([z@p.m3s.to_numpy(),(1-z)@p.m3s.to_numpy()],1)
C=F*1207.2;x=np.stack([z@p.W.to_numpy(),(1-z)@p.W.to_numpy()],1)/C
r=np.arange(101)/100
u=np.stack([r,1-r],1)*(-np.log(.35)*C[0].sum())
B=C[:,None,:]*(-np.expm1(-u[None,:,:]/C[:,None,:]))
demand=np.array([100,250,500,1000,1500])
gains=[];valid=[]
for h in demand:
 lo=np.zeros(B.shape[:2]);hi=lo+x.max(1)[:,None]
 def R(d):
  return (B*np.maximum(x[:,None,:]-d[:,:,None],0)).sum(2)-h+h*(38-d)/(.45*333.15)
 valid.append(R(lo)>=0)
 for _ in range(48):
  mid=(lo+hi)/2;ok=R(mid)>=0
  lo=np.where(ok,mid,lo);hi=np.where(ok,hi,mid)
 gains.append(a.loc[('PSNC',h,60,.45),'mixed']-h*(38-lo)/(.45*333.15))
gains=np.stack(gains,2);ok=np.all(valid,axis=0)
for v in [1,2,3,4]:
 D=np.sqrt(4*F/(np.pi*v));Re=1.2*v*D/1.81e-5
 cost=(F*v*v*(.3164*Re**(-.25)*3/D+1)).sum(1)
 net=gains-cost[:,None,None]
 for mode,S in [('mean',net.mean(2)),('worst',net.min(2))]:
  i,j=np.unravel_index(np.where(ok,S,-np.inf).argmax(),S.shape)
  res.append([v,mode,ok.sum(),i+1,r[j],S[i,j],*net[i,j]])
xout=pd.DataFrame(res,columns=['speed','criterion','feasible','mask','share','objective']+list(demand))
print(xout.round(4).to_string(index=False));xout.to_csv('fixed_grid.csv',index=False)
# Interval upper bound: relax the budget in each adjacent 1% cell by increasing BOTH branches.
B=C[:,None,:]*(-np.expm1(-np.maximum(u[1:],u[:-1])[None,:,:]/C[:,None,:]))
upper=[];allowed=[]
for h in demand:
 lo=np.zeros(B.shape[:2]);hi=lo+x.max(1)[:,None]
 allowed.append(R(lo)>=0)
 for _ in range(48):
  mid=(lo+hi)/2;flag=R(mid)>=0
  lo=np.where(flag,mid,lo);hi=np.where(flag,hi,mid)
 upper.append(a.loc[('PSNC',h,60,.45),'mixed']-h*(38-hi)/(.45*333.15))
limits=[]
for v in [1,2,3,4]:
 D=np.sqrt(4*F/(np.pi*v));Re=1.2*v*D/1.81e-5
 cost=(F*v*v*(.3164*Re**(-.25)*3/D+1)).sum(1)
 pot=np.stack(upper,axis=2)-cost[:,None,None]
 for mode,S in [('mean',pot.mean(2)),('worst',pot.min(2))]:
  lb=xout.query('speed==@v and criterion==@mode').objective.iloc[0]
  ub=S[np.all(allowed,axis=0)].max()
  assert lb<=ub+1e-10
  limits.append([v,mode,lb,ub])
limits=pd.DataFrame(limits,columns=['speed','criterion','lower','upper'])
print(limits);limits.to_csv('bounds.csv',index=False)
