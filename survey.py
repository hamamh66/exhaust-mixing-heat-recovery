"""Persistence of the measured AAU routing decision (uses blocks.csv and inputs.csv).
Writes survey.csv: per load and weighting, the area-optimal and peak-optimal rack split,
avoided fractions, the decision reached from short contiguous surveys at 25% load, and the
per-block distance to a tie (Proposition 3) for isolating rack 5."""
import numpy as np,pandas as pd
b=pd.read_csv('blocks.csv');inp=pd.read_csv('inputs.csv').query("site=='AAU'").groupby('rack').sum()
racks=[2,3,4,5,6];masks=np.array([[i>>k&1 for k in range(5)] for i in range(1,16)])
name=lambda m:'{'+','.join(str(racks[k]) for k in range(5) if m[k])+'}'
def peak(y,w,z):
    gs=[z==1,z==0];mus=[(w[g]@y[g])/w[g].sum() for g in gs]
    L=lambda d:(w*np.maximum(y-d,0)).sum()-sum(w[g].sum()*max(m-d,0) for g,m in zip(gs,mus))
    return max(L(m) for m in mus)
def contrast(w,z):
    A=z==1;cA,cB=w[A].sum(),w[~A].sum()
    return np.sqrt(cA*cB)*w*np.where(A,1/cA,-1/cB)
def radius(y,w,win):
    u=contrast(w,masks[win]);u=u*np.sign(u@y);r=np.inf
    for j in range(15):
        if j==win:continue
        v=contrast(w,masks[j])
        for s in (1,-1):r=min(r,((u-s*v)@y)/np.abs(u-s*v).sum())
    return r
rows=[]
for kind,w0 in [('table',inp.m3s.to_numpy()),('equal',np.ones(5))]:
    w=w0/w0.sum()
    s0=b[(b.weights==kind)&(b.load==25)].reset_index(drop=True)
    for load in (25,50,75,100):
        s=b[(b.weights==kind)&(b.load==load)]
        Y=s[[f'back{r}' for r in racks]].to_numpy()-20
        g=s[[f'gain{i}' for i in range(1,16)]].to_numpy();G=g.sum(0)/s.J_K2.sum()
        Mmix=np.mean([(w*np.abs(y-y@w)).sum()/2 for y in Y])
        Pk=np.array([[peak(y,w,z) for z in masks] for y in Y]).mean(0)
        r=np.array([radius(y,w,7) for y in Y]) if (g.argmax(1)==7).all() else np.full(len(Y),np.nan)
        G1=G
        picks=np.array([s0[[f'gain{i}' for i in range(1,16)]].to_numpy()[i:i+1].sum(0).argmax() for i in range(len(s0))])
        rows.append(dict(weights=kind,load=load,blocks=len(Y),area_winner=name(masks[G.argmax()]),area_avoided_pct=100*G.max(),
          rack2_avoided_pct=100*G[0],peak_winner=name(masks[Pk.argmin()]),peak_mixed_K=Mmix,peak_best_K=Pk.min(),
          peak_avoided_pct=100*(1-Pk.min()/Mmix),peak_rack5_avoided_pct=100*(1-Pk[7]/Mmix),peak_rack2_avoided_pct=100*(1-Pk[0]/Mmix),
          blocks_rack5_optimal=int((g.argmax(1)==7).sum()),fixed_rack5_vs_block_oracle_pct=100*(g[:,7].sum()/g.max(1).sum()),
          radius_K_p10=np.nanpercentile(r,10),radius_K_median=np.nanmedian(r),radius_K_min=np.nanmin(r),
          single_block_survey_rack5_share=np.mean(picks==7)))
        print(rows[-1],flush=True)
pd.DataFrame(rows).round(4).to_csv('survey.csv',index=False)
