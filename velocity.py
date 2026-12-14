"""Time alignment and imposed relative rack flow tests. No conversion of point velocities to flow."""
import pandas as pd, numpy as np, itertools,os,hashlib
from pathlib import Path
from Aalborg import files,acquire
data=pd.read_csv('blocks.csv',parse_dates=['start']).query("weights=='table'").set_index('start')
base=pd.read_csv('inputs.csv').query("site=='AAU'").groupby('rack').m3s.sum().to_numpy()
m=np.array([[i>>k&1 for k in range(5)] for i in range(1,16)])
summary=[];stress=[]
for load,s in data.groupby('load'):
 name=f'AAU_air_speed_{load}_percent_load_period.csv'
 p=Path(os.getenv('AAU_DIR',Path.home()/'Downloads'))/name
 if not p.exists():p=Path('AAU_v5')/name
 if not p.exists():acquire(load,'air_speed')
 assert hashlib.md5(p.read_bytes()).hexdigest()==files[name]
 a=pd.read_csv(p,index_col=0,parse_dates=[0]).dropna().groupby(level=0).mean()
 q=a.resample('10min');v=q.mean()[q.size()>=54].reindex(s.index).dropna()
 front=v[['velocity '+str(i) for i in [9,10,11,8,16]]]
 summary.append([load,len(s),len(v),front.mean(axis=1).median(),(front.max(axis=1)-front.min(axis=1)).median()])
 y=s[['back'+str(i) for i in range(2,7)]].to_numpy()
 for f in [.25,.5,.75]:
  for factors in itertools.product([1-f,1+f],repeat=5):
   w=base*factors;w=w/w.sum();z=m@w
   u=y-(y@w)[:,None]
   gain=(u@(m*w).T)**2/(z*(1-z))
   score=gain.sum(0)/(u**2@w).sum()
   stress.append([load,f,*factors,score.argmax()+1,score[7],(gain.argmax(1)==7).mean()])
a=pd.DataFrame(summary,columns='load temperature_blocks matched_blocks front_median front_range_median'.split())
b=pd.DataFrame(stress,columns='load f r2 r3 r4 r5 r6 winner gain5 fraction5'.split())
a.to_csv('velocity.csv',index=False);b.to_csv('shares.csv',index=False)
print(a.to_string(index=False));print(b.assign(hit=b.winner==8).groupby(['load','f']).agg({'hit':'sum','gain5':'min','fraction5':'min'}))
