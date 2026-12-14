"""AAU record 21262042, CC BY 4.0. Channel map from Measurement_points_temperature_1.jpg."""
from Aalborg import files,acquire
from pathlib import Path
import hashlib,os
import numpy as np,pandas as pd
front=['11','18','16','13 14 15 71','17']
back=['61 74','63 62','54 64','28 26 22 25 21 24 33 36 37 34 38 35 46 48 47 51 52 53','12 23']
def names(group):return ['Temperature mod '+a+' ch '+b for a,b in group.split()]
cols=sum(map(names,front+back),[])
assert len(set(cols))==len(cols)==34
inputs=pd.read_csv('inputs.csv').query("site=='AAU'").groupby('rack').sum()
print('Nominal rises',inputs.W/(1207.2*inputs.m3s))
from itertools import combinations
rows=[]; probes=[]
for load in (25,50,75,100):
 name=f'AAU_temperature_and_power_use_{load}_percent_load_period.csv'
 p=Path(os.getenv('AAU_DIR',Path.home()/'Downloads'))/name
 if not p.exists():p=Path('AAU_v5')/name
 if not p.exists():acquire(load)
 if hashlib.md5(p.read_bytes()).hexdigest()!=files[name]:raise ValueError(name)
 a=pd.read_csv(p,index_col=0,parse_dates=[0])[cols]
 print(load,len(a),a.index[0],a.index[-1],a.index.duplicated().sum(),a.isna().sum().sum(),a.min().min(),a.max().max())
 a=a.dropna().groupby(level=0).mean()
 b=a.resample('10min'); a=b.mean()[b.size()>=540]
 y=np.stack([a[names(g)].mean(axis=1) for g in back],1)
 t=np.stack([a[names(g)].mean(axis=1) for g in front],1)
 print('blocks',len(y),'rises',np.round(np.median(y-t,0),2),'backs',np.round(np.median(y,0),2),'front spread',np.median(np.ptp(t,1)))
 for kind,w in [('equal',np.ones(5)),('table',inputs.m3s.to_numpy())]:
  w=w/w.sum()
  masks=np.array([[i>>k&1 for k in range(5)] for i in range(1,16)])
  u=y-(y@w)[:,None]
  M=abs(u)@w/2; J=u**2@w/2
  gain=np.stack([(u@(w*z))**2/((w@z)*(1-w@z))/2 for z in masks],1)
  for pair in combinations(names(back[3]),2):
   Y=y.copy();Y[:,3]=a[list(pair)].mean(axis=1)
   v=Y-(Y@w)[:,None]
   G=((v@(masks*w).T)**2/((masks@w)*(1-masks@w))).sum(0)/(v**2@w).sum()
   probes.append([load,kind,*pair,G.argmax()+1,G[7]])
  for i in range(len(y)):rows.append([load,kind,a.index[i],*t[i],*y[i],M[i],J[i],*gain[i]])
  print(kind,np.round(np.percentile(M,[10,50,90]),3),np.median(J),gain.sum(0).argmax()+1,np.round(np.array([gain[:,0].sum(),gain.sum(0).max(),gain.max(1).sum()])/J.sum()*100,2))
pd.DataFrame(rows,columns=['load','weights','start']+[s+str(i) for s in ['front','back'] for i in range(2,7)]+['M_K','J_K2']+['gain'+str(i) for i in range(1,16)]).to_csv('blocks.csv',index=False)

z=pd.DataFrame(probes,columns=['load','weights','first','second','winner','rack5'])
z.to_csv('pairs.csv',index=False)
print(z.assign(hit=z.winner==8).groupby(['weights','load']).agg({'hit':'sum','rack5':['min','max']}))
