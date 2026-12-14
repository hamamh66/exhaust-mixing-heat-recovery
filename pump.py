import numpy as np, pandas as pd
df=pd.read_csv('inputs.csv')
layouts=pd.read_csv('design.csv')
out=[]
for site,f in df.groupby('site'):
 p=f.W.to_numpy();c=1207.2*f.m3s.to_numpy()
 groups={'mixed':np.zeros(len(c)),'separate':np.arange(len(c)),'rack':f.rack.to_numpy()}
 for obj in ('area','peak'):
  groups[obj]=np.fromstring(layouts.query('site==@site and objective==@obj').labels.iloc[0],sep=',')
 for k,g in groups.items():
  C=np.array([c[g==j].sum() for j in np.unique(g)])
  X=np.array([p[g==j].sum() for j in np.unique(g)])/C
  for temp in (50,60,70):
   for phi in (.35,.45,.55):
    for h in (100,250,500,1000,1500):
     def power(d):return h*(temp-22-d)/(phi*(temp+273.15))
     def residual(d):return .65*(C@np.maximum(X-d,0))-h+power(d)
     l=0.;r=X.max()
     assert residual(l)>=0 and residual(r)<0 and 0<power(r)<power(l)<h
     for i in range(60):
      d=(l+r)/2
      if residual(d)>0:l=d
      else:r=d
     assert abs(residual(d))<1e-8
     out.append([site,temp,phi,h,k,d,power(d),h/power(d)])
a=pd.DataFrame(out,columns='site temp phi H layout d W COP'.split())
a.to_csv('pump.csv',index=False)
b=a.pivot(index=['site','temp','phi','H'],columns='layout',values='W')
b['extra']=b.mixed-b.separate
assert (b.extra>=-1e-8).all()
print(b.query('temp==60 and phi==.45').round(3))
print(b.groupby(['site','H']).extra.agg(['min','max']).round(3))
