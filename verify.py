import numpy as np,pandas as pd
a=pd.read_csv("blocks.csv")
b=pd.read_csv("pairs.csv")
g=pd.read_csv("pump.csv")
for wt in ("table","equal"):
 f=a.query("weights==@wt")
 assert len(f)==856
 cols=['gain'+str(i) for i in range(1,16)]
 scores=f.groupby('load')[cols].sum().div(f.groupby('load').J_K2.sum(),axis=0)
 best=scores.loc[25].idxmax()
 assert best=='gain8' and all(scores.idxmax(axis=1)==best)
 print(wt, scores[['gain1',best]]*100)
 print(b.query("weights==@wt and winner==8").groupby('load').size())
 assert (f[cols].max(axis=1)<=f.J_K2+1e-10).all()
assert len(g)==450
print('Verified 450 scenario rows and 856 blocks with two weighting schemes.')
# Independent check of Proposition 4 using interval lengths above the lower root.
inputs=pd.read_csv('inputs.csv')
maxerr=0
for (site,temp,phi,H),data in g.groupby(['site','temp','phi','H']):
 f=inputs.query('site==@site')
 C=1207.2*f.m3s.to_numpy();X=f.W.to_numpy()/C
 ref=data.set_index('layout').loc['separate']
 a=H/(phi*(temp+273.15))
 for row in data.itertuples():
  span=ref.d-row.d
  assert span>=-1e-10
  L=.65*(C@np.maximum(X-row.d,0))-(H-row.W)
  rhs=0 if span<1e-10 else a*L/(a+.65*(C@np.clip((X-row.d)/span,0,1)))
  maxerr=max(maxerr,abs(rhs-(row.W-ref.W)))
assert maxerr<1e-8
print('Compressor identity maximum residual in W',maxerr)
penalty=g.pivot(index=['site','H','temp','phi'],columns='layout',values='W')
diff=penalty.mixed-penalty.separate
assert len(diff)==90 and (diff>=-1e-10).all()
print('Base and grid maximum compressor penalties (W)',diff.loc[:,:,60,.45].max(),diff.max(),diff.idxmax())
