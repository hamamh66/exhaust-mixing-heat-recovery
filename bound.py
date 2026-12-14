"""Closed-form screen for the compressor saving of any collector partition (Corollary 1).
Compares the bound a*(x_max-d_M) with the solved saving of separate recovery for every
heat-pump scenario in pump.csv and writes bound.csv."""
import numpy as np,pandas as pd
eps,T0=0.65,295.15
i=pd.read_csv('inputs.csv');i['C']=1207.2*i.m3s;i['x']=i.W/i.C
g=i.groupby('site');C=g.C.sum();mu=g.W.sum()/C;xmax=g.x.max();xmin=g.x.min();V=g.m3s.sum()
p=pd.read_csv('pump.csv');k=['site','temp','phi','H']
m=p[p.layout=='mixed'].set_index(k);s=p[p.layout=='separate'].set_index(k).W
d=(m.W-s).reset_index(name='saving_W')
TH=d.temp+273.15;d['a']=d.H/(d.phi*TH)
d['dM']=(eps*d.site.map(C)*d.site.map(mu)-d.H+d.a*(TH-T0))/(eps*d.site.map(C)+d.a)
assert np.allclose(d.dM,m.d.values,atol=1e-9)
d['bound_W']=np.where(d.dM>d.site.map(xmin),d.a*(d.site.map(xmax)-d.dM),0.0)
d['pressure_bound_Pa_eta060']=0.60*d.bound_W/d.site.map(V)
assert (d.saving_W<=d.bound_W+1e-6).all()
z=d.bound_W==0
print('scenarios',len(d),'certified zero',int(z.sum()),'max saving among them',d.saving_W[z].abs().max())
print('zero savings not certified',int(((d.saving_W<1e-9)&~z).sum()))
print('largest saving/bound ratio',(d.saving_W/d.bound_W.where(~z)).max())
d.round(6).to_csv('bound.csv',index=False)
