"""Run from Code/. Inputs from Sarikaya et al., Sci Rep 15, 24952 (2025), Table 1."""
import numpy as np, pandas as pd
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
df=pd.read_csv('inputs.csv')
assert len(df)==30 and not df.duplicated(['site','rack','position']).any()
def evaluate(p,c,r,d,ntu=-np.log(.35)):
    # All rates in W. Last axis indexes server positions.
    a=p-c*d
    eps=-np.expm1(-ntu)
    parts=np.stack([a[...,r==k].sum(-1) for k in np.unique(r)],-1)
    values=np.stack([np.maximum(a,0).sum(-1),np.maximum(parts,0).sum(-1),np.maximum(a.sum(-1),0)],-1)
    assert np.all(np.diff(values,axis=-1)<=1.e-8)
    assert np.allclose(values[...,0]-values[...,2],np.minimum(values[...,0],np.maximum(-a,0).sum(-1)))
    return eps*values
def series(data):
    return data.W.to_numpy(),1207.2*data.m3s.to_numpy(),data.rack.to_numpy()
rows=[]; tests=[]; rng=np.random.default_rng(1729)
plot=Canvas('Mixing.pdf',pagesize=(570,245),invariant=1)
def label(x,y,t,size=9,clr='#24374A'):
    plot.setFillColor(HexColor(clr));plot.setFont('Helvetica',size);plot.drawString(x,y,t)
for j,(site,g) in enumerate(df.groupby('site')):
    p,c,r=series(g);mu=p.sum()/c.sum()
    print(site,len(p),p.sum(),c.sum()/1207.2,mu,p.min(),min(p/c),max(p/c))
    grid=np.unique(np.r_[np.arange(0,15.01,.025),mu])
    q=evaluate(p,c,r,grid[:,None])
    delta=q[:,0]-q[:,2]
    bound=.65*.5*np.sum(abs(p-mu*c))
    assert abs(delta.max()-bound)<1e-7
    assert np.allclose(evaluate(p,c,r,0),.65*p.sum())
    print('peak W, fraction, rack and isolated at peak',bound,bound/(.65*p.sum()),evaluate(p,c,r,mu))
    for d in [3,4,5,6,8]:
        print(d,evaluate(p,c,r,d))
    for d,v in zip(grid,q):rows.append([site,d,*v])
    # Perturbations represent a sensitivity design, not a statistical sensor model.
    for mode in ['independent','shared']:
        size=(10000,len(p) if mode=='independent' else 1)
        pp=p*rng.uniform(.95,1.05,size);cc=c*rng.uniform(.90,1.10,size)
        mm=pp.sum(1)/cc.sum(1)
        pk=evaluate(pp,cc,r,mm[:,None])[:,0]
        t=evaluate(pp,cc,r,4.)
        for name,x in [('peak_W',pk),('peak_K',mm),('gap4_W',t[:,0]-t[:,2])]:
            tests.append([site,mode,name,*np.percentile(x,[5,50,95])])
    x0=36+281*j; y0=43; height=151; width=225; ymax=(1600,2800)[j]
    X=lambda d:x0+width*d/15
    Y=lambda w:y0+height*w/ymax
    label(x0,206,site+'   /   '+str(len(p))+' positions',12)
    for a in range(5):
        y=Y(ymax*a/4);label(x0-27,y-3,str(int(ymax*a/4)),8)
        plot.setStrokeColor(HexColor('#d3dce3'));plot.setLineWidth(.5);plot.line(x0,y,x0+width,y)
    for a in range(0,16,3):label(X(a)-3,30,str(a))
    label(x0+48,12,'Threshold above inlet (K)')
    plot.setDash(2,2);plot.setStrokeColor(HexColor('#657482'));plot.line(X(mu),y0,X(mu),y0+height);plot.setDash()
    for k,col in enumerate(['#007869','#D37418','#314588']):
        line=plot.beginPath();line.moveTo(X(0),Y(q[0,k]))
        for d,v in zip(grid[1:],q[1:,k]):line.lineTo(X(d),Y(v))
        plot.setLineWidth(1.65);plot.setStrokeColor(HexColor(col));plot.setDash(*[(1,0),(5,2),(2,2)][k]);plot.drawPath(line);plot.setDash()
for x,t,col in [(8,'Source heat (W)','#24374A'),(139,'Separate','#007869'),(238,'Rack mixing','#D37418'),(352,'Full mixing','#314588'),(456,'Vertical line = mean rise','#657482')]:label(x,230,t,9,col)
plot.save()
pd.DataFrame(rows,columns=['site','threshold_K','separate_W','rack_W','mixed_W']).to_csv('curves.csv',index=False)
res=pd.DataFrame(tests,columns=['site','scenario','quantity','p05','p50','p95'])
res.to_csv('stress.csv',index=False);print(res.round(2).to_string(index=False))
# Check a fixed-conductance flow model against a grid and compute the heat pump break-even allowance.
for N in [.25,.5,1.,2.,4.]:
    for lam in np.linspace(0,1.4,71):
        f=np.linspace(.5,2.,1501)
        y=-np.expm1(-N/f)*np.maximum(1-lam*f,0)
        assert (np.diff(y)<=1e-12).all()
for I in [.2,.4,.6,.8]:
    print('grid, max incremental auxiliary kWe per kWh/h useful',I,.202/(.9*I)-1/4.2214)
print('incremental CO2 savings',np.negative(np.diff([902.8577,901.3411,901.2732,891.2730])))
# Integrated threshold loss. Exact 1-D dynamic programming and exhaustive two-way cross-check.
from itertools import product
def groups(p,c,K):
    order=np.argsort(p/c,kind='stable')
    a,b=p[order],c[order]
    n=len(a)
    D={(0,0):(0,[])}
    for k in range(1,K+1):
        for j in range(k,n+1):
            opts=[]
            for i in range(k-1,j):
                if (k-1,i) not in D:continue
                v,h=D[k-1,i]
                cost=(a[i:j]**2/b[i:j]).sum()-a[i:j].sum()**2/b[i:j].sum()
                opts.append((v+cost,h+[(i,j)]))
            D[k,j]=min(opts)
    v,h=D[K,n];labels=np.zeros(n,int)
    for l,(i,j) in enumerate(h):labels[order[i:j]]=l
    return v*.65/2,labels
def loss(p,c,r):
    return .325*sum(np.sum(c[r==k]*(p[r==k]/c[r==k]-p[r==k].sum()/c[r==k].sum())**2) for k in np.unique(r))
summ=[]
for site,g in df.groupby('site'):
    p,c,r=series(g);base=loss(p,c,0*r)
    for k in [1,2,3,4,5]:
        value,h=groups(p,c,k)
        assert abs(value-loss(p,c,h))<1e-8
        knots=np.unique(np.r_[0,p/c,[p[h==l].sum()/c[h==l].sum() for l in range(k)]])
        q=evaluate(p,c,h,knots[:,None])
        assert abs(np.trapezoid(q[:,0]-q[:,1],knots)-value)<1.e-8
        if k==2:
            if site=='PSNC':
                assert abs(value-min(loss(p,c,np.array((0,)+x)) for x in product([0,1],repeat=8)))<1e-8
            print(site,'two groups',h,'thresholds',max((p/c)[h==0]),min((p/c)[h==1]))
        summ.append([site,k,value,100*(1-value/base),','.join(map(str,h))])
    summ.append([site,'rack',loss(p,c,r),100*(1-loss(p,c,r)/base),','.join(map(str,r))])
summary=pd.DataFrame(summ,columns=['site','groups','loss_WK','avoided_pct','labels_input_order'])
print(summary.round(3).to_string(index=False));summary.to_csv('partition.csv',index=False)
# Hold nominal two-group assignments fixed under out-of-design perturbations.
rng=np.random.default_rng(44)
checks=[]
for site,g in df.groupby('site'):
    p,c,r=series(g)
    _,h=groups(p,c,2)
    pp=p*rng.uniform(.95,1.05,(10000,len(p)))
    cc=c*rng.uniform(.9,1.1,pp.shape)
    def score(z):
        return .325*((pp**2/cc).sum(1)-sum(pp[:,z==k].sum(1)**2/cc[:,z==k].sum(1) for k in np.unique(z)))
    b=score(0*r);two=score(h);rack=score(r)
    checks.append([site,*np.percentile(100*(1-two/b),[5,50,95]),int((two<rack).sum())])
    print(checks[-1])
    if site=='PSNC':
        keep=h==0
        baseline=loss(p[keep],c[keep],0*r[keep])
        print('Remove hottest',100*(1-loss(p[keep],c[keep],r[keep])/baseline),100*(1-groups(p[keep],c[keep],2)[0]/baseline))
pd.DataFrame(checks,columns=['site','fixed_05','fixed_50','fixed_95','wins_vs_rack']).to_csv('fixed.csv',index=False)
# Show the role of position in the optimal two-duct solution.
plot=Canvas('Branches.pdf',pagesize=(560,235),invariant=1)
for j,(site,g) in enumerate(df.groupby('site')):
    p,c,r=series(g);_,h=groups(p,c,2)
    o=np.argsort(p/c);offset=32+279*j
    label(offset,211,site+'   /   estimated temperature rise (K)',11)
    for y in range(0,16,3):
        plot.setLineWidth(.4);plot.setStrokeColor(HexColor('#DBE3E8'))
        plot.line(offset,40+10*y,offset+228,40+10*y)
        label(offset-14,37+10*y,str(y),8)
    for a,i in enumerate(o):
        w=228/len(p);x=offset+a*w
        plot.setFillColor(HexColor(['#326698','#BF561E'][h[i]]))
        plot.rect(x+1,40,w-2,10*p[i]/c[i],fill=1,stroke=0)
        label(x+w/2-2,29,str(r[i]),7)
    label(offset,14,'Rack number in order of increasing rise',8)
plot.save()
# Exhaustive two-branch stability certificate for bounded inlet deviations.
def contrast(c,z):
    z=np.asarray(z,float)
    a=(z*c).sum(-1,keepdims=True)
    b=c.sum()-a
    return np.sqrt(a*b/c.sum())*c*(z/a-(1-z)/b)
def critical(p,c,h,only=None):
    x=p/c; u=contrast(c,h)
    if u@x<0:u=-u
    best=np.inf; total=0
    count=2**(len(x)-1)
    for first in range(1,count,16384):
        ids=np.arange(first,min(first+16384,count))
        Z=((ids[:,None]>>np.arange(len(x)))&1).astype(bool)
        total+=len(Z)
        Z=Z[~(np.all(Z==h,1)|np.all(Z==1-h,1))]
        if only is not None:Z=Z[np.all(Z==only,1)|np.all(Z==1-only,1)]
        if not len(Z):continue
        vv=contrast(c,Z)
        for sign in [-1,1]:
            diff=u-sign*vv
            radii=(diff*x).sum(1)/np.abs(diff).sum(1)
            j=radii.argmin()
            if radii[j]<best:
                best=radii[j]; v=sign*vv[j]; t=Z[j].copy()
    assert total==count-1
    e=-np.sign(u-v)*best
    assert abs((u-v)@(x+e))<1e-8 and np.min(x+e)>0
    assert abs(loss(c*(x+e),c,h)-loss(c*(x+e),c,t))<1e-7
    assert abs(v@(x+1.001*e))>abs(u@(x+1.001*e))
    return best,total,t,e
cert=[]
for site,g in df.groupby('site'):
    p,c,r=series(g);_,h=groups(p,c,2)
    for scope,other in [('all',None)]+([('rack',(r==2).astype(int))] if site=='PSNC' else []):
        rad,count,alt,e=critical(p,c,h,other)
        print(site,scope,rad,count,alt)
        cert.append([site,scope,rad,''.join(map(str,h)),''.join(map(str,alt.astype(int))),','.join(map(str,e))])
pd.DataFrame(cert,columns=['site','competitors','radius_K','nominal','challenger','witness_K']).to_csv('certificate.csv',index=False)
