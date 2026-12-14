"""Downstream two-collector experiment. Requires benchmark.py outputs."""
import numpy as np, csv,math
from pathlib import Path
def route_analysis():
    p=np.load('predictions.npz')
    path=next(d/'green_ai_datacenter.csv' for d in [Path.cwd(),Path.home()/'Downloads',Path('/content/drive/MyDrive/HyperscaleDataCenter/dataset')] if (d/'green_ai_datacenter.csv').exists())
    with path.open(newline='',encoding='utf-8-sig') as f:
        raw=[(r['cooling_type']=='Air',float(r['exhaust_temperature_c']),float(r['airflow_cfm'])) for r in csv.DictReader(f)]
    air,t,q=np.array(raw).T
    c=q*0.00047194745*1207.2
    assert c.min()>0
    def split2(y,w):
        order=np.argsort(y,axis=1,kind='stable')
        a=np.take_along_axis(w,order,1).cumsum(1)
        b=np.take_along_axis(w*y,order,1).cumsum(1)
        A=a[:,-1:];B=b[:,-1:]
        a=a[:,:-1];b=b[:,:-1]
        k=np.argmax(b**2/a+(B-b)**2/(A-a),axis=1)
        return np.argsort(order,axis=1)<=k[:,None]
    def cost(x,w,z):
        def part(mask):
            a=w*mask
            m=(x*a).sum(1)/a.sum(1)
            return (a*(x-m[:,None])**2).sum(1)
        return .325*(part(z)+part(~z))
    def rank90(a):return np.sort(a)[math.ceil(.90*(len(a)+1))-1]
    def batches(which):
        ids=p[which];take=air[ids].astype(bool)
        pred=p['exhaust_temperature_c'+('_cal_hat' if which=='cal' else '')][take]
        ix=ids[take];n=len(ix)//9*9
        w=c[ix[:n]].reshape(-1,9);y=t[ix[:n]].reshape(-1,9);hat=pred[:n].reshape(-1,9)
        z=split2(hat,w);opt=split2(y,w)
        common=.325*(w*(y-((w*y).sum(1)/w.sum(1))[:,None])**2).sum(1)
        oracle=cost(y,w,opt);policy=cost(y,w,z)
        fixed=cost(y,w,np.broadcast_to(np.arange(9)<4,w.shape))
        assert (oracle<=policy+1e-7).all() and (policy<=common+1e-7).all()
        same=(z==opt).all(1)|(z!=opt).all(1)
        print(which,len(ix),'streams',len(z),'groups, excluded',len(ix)-n)
        return np.abs(pred-t[ix]),np.max(abs(y-hat),axis=1),np.column_stack([common,fixed,policy,oracle,np.maximum(policy-oracle,0),same])
    ce,cm,cr=batches('cal');te,tm,r=batches('test')
    print('mean J, common, fixed, model, oracle, excess, match fraction',r.mean(0))
    print('avoided percent',100*(1-r.mean(0)[1:4]/r.mean(0)[0]))
    print('median excess and upper 95th percentile',np.percentile(r[:,4],[50,95]))
    def report(name,a,b):
        z=rank90(a);print(name,'limit',z,'covered',int((b<=z).sum()),len(b),np.mean(b<=z))
    report('single',ce,te);report('single used jointly',ce,tm);report('maximum error',cm,tm);report('excess penalty',cr[:,4],r[:,4])
    rng=np.random.default_rng(1701)
    delta=r[:,1]-r[:,2]
    boots=np.array([rng.choice(delta,len(delta)).mean() for _ in range(5000)])
    print('fixed minus predicted mean and paired 95% interval',delta.mean(),np.percentile(boots,[2.5,97.5]))
    xx=p['test'];airtest=air[xx].astype(bool)
    t0=t[xx][airtest];w0=c[xx][airtest];hat0=p['exhaust_temperature_c'][airtest]
    for k in [5,10,15,20]:
        large=te>k;mask=large.reshape(-1,9).any(1)
        print('tails',k,large.sum(),mask.sum(),(te[large]**2).sum()/(te**2).sum(),r[mask,4].sum()/r[:,4].sum())
    assert np.isclose(r[:,4].sum(),(r[:,2]-r[:,3]).sum())
    print('top 5 percent share',np.sort(r[:,4])[-117:].sum()/r[:,4].sum())
    checks=[]
    for seed in range(100):
        idx=np.random.default_rng(5000+seed).permutation(len(t0)).reshape(-1,9)
        y=t0[idx];w=w0[idx];est=hat0[idx]
        policy=cost(y,w,split2(est,w));oracle=cost(y,w,split2(y,w))
        mixed=.325*(w*(y-((w*y).sum(1)/w.sum(1))[:,None])**2).sum(1)
        checks.append([seed+5000,100*(1-policy.sum()/mixed.sum()),100*(np.max(abs(y-est),axis=1)<=rank90(ce)).mean(),100*((policy-oracle)<=rank90(cr[:,4])).mean()])
    np.savetxt('permutations.csv',checks,delimiter=',',header='seed,avoided_pct,joint_pct,regret_pct',comments='')
    print('100 regroupings: min, median, max',np.percentile(np.array(checks)[:,1:],[0,50,100],axis=0))
    np.savetxt('routing.csv',r,delimiter=',',header='mixed,fixed,predicted,oracle,excess,match',comments='')
route_analysis()
