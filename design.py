"""Exact two-collector enumeration and exergy checks. Units W, K, W/K."""
import numpy as np
import pandas as pd
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
EPS=0.65
T0=295.15  # K, illustrative dead-state and common inlet
data=pd.read_csv('inputs.csv')
out=[]
plot=Canvas('Risk.pdf',pagesize=(560,235),invariant=1)
def label(x,y,s,n=9):
    plot.setFillColor(HexColor('#173450'));plot.setFont('Helvetica',n);plot.drawString(x,y,s)
for j,(site,g) in enumerate(data.groupby('site')):
    c=g.m3s.to_numpy()*1207.2
    p=g.W.to_numpy()
    x=p/c
    def score(Z):
        ma=np.sum(Z*p,1)/np.sum(Z*c,1)
        mb=np.sum((~Z)*p,1)/np.sum((~Z)*c,1)
        means=np.where(Z,ma[:,None],mb[:,None])
        J=.5*EPS*np.sum(c*(x-means)**2,1)
        peaks=[]
        for d in [ma[:,None],mb[:,None]]:
            peaks.append(EPS*((c*np.maximum(x-d,0)).sum(1)-(c*np.maximum(means-d,0)).sum(1)))
        M=np.maximum(*peaks)
        return J,M
    best=[(np.inf,None) for i in range(2)]
    end=2**(len(x)-1)
    for a in range(1,end,16384):
        z=((np.arange(a,min(end,a+16384))[:,None]>>np.arange(len(x)))&1).astype(bool)
        s=score(z)
        for i,y in enumerate(s):
            k=y.argmin()
            if y[k]<best[i][0]:best[i]=(y[k],z[k].copy())
    cuts=np.unique(x)[:-1]
    Z=x[None,:]<=cuts[:,None]
    J,M=score(Z)
    assert np.isclose(J.min(),best[0][0])
    ranks=np.argsort(np.argsort(x,kind="stable"))
    splits=ranks[None,:]<np.arange(1,len(x))[:,None]
    _,ordered=score(splits)
    def evaluate(z):
        m=np.zeros_like(x)
        for ix in np.unique(z):
            b=z==ix
            m[b]=p[b].sum()/c[b].sum()
        def penalty(d):
            return EPS*(np.maximum(x-d[:,None],0)@c-np.maximum(m-d[:,None],0)@c)
        knots=np.unique(np.r_[0,x,m])
        q=penalty(knots)
        peak=q.max()
        area=np.trapezoid(q,knots)
        assert abs(peak-penalty(np.unique(m)).max())<1e-8
        assert abs(area-EPS*.5*np.dot(c,(x-m)**2))<1.e-7
        ex=T0*np.dot(c,np.log((T0+m)/(T0+x)))
        lo=T0*area/(EPS*(T0+x.max())**2)
        hi=T0*area/(EPS*(T0+x.min())**2)
        assert lo-1.e-8<=ex<=hi+1.e-8
        # Independent weighted integral. Split at every hinge before Gauss quadrature.
        nodes,weights=np.polynomial.legendre.leggauss(8)
        integral=0.
        for a,b in zip(knots,knots[1:]):
            d=(a+b)/2+(b-a)/2*nodes
            integral+=(b-a)/2*np.dot(weights,penalty(d)/(T0+d)**2)
        assert abs(T0/EPS*integral-ex)<1e-8
        return area,peak,ex,lo,hi,penalty
    left=35+275*j
    label(left,207,site+'    Mixing penalty (W)',11)
    ymax=[70,230][j];xmax=[6,15][j]
    for u in [0,.5,1]:
        y=46+u*142
        plot.setLineWidth(.4);plot.setStrokeColor(HexColor('#ced9df'));plot.line(left,y,left+225,y)
        label(left-24,y-3,'%g'%(u*ymax))
    for h in range(6):label(left+45*h-4,31,'%g'%(h*xmax/5))
    label(left+46,13,'Receiver offset (K)')
    for k,(mode,z) in enumerate([('area',best[0][1]),('peak',best[1][1]),('ordered_peak',splits[ordered.argmin()]),('tied_blocks_peak',Z[M.argmin()]),('rack',g.rack.to_numpy()),('mixed',np.zeros(len(x),int))]):
        a,b,e,l,u,fun=evaluate(z)
        if k<2:
            assert np.isclose([a,b][k],best[k][0])
            grid=np.linspace(0,xmax,600)
            line=plot.beginPath();line.moveTo(left,46)
            for v,w in zip(grid,fun(grid)):line.lineTo(left+225*v/xmax,46+142*w/ymax)
            plot.setStrokeColor(HexColor(['#005f71','#c55918'][k]));plot.setLineWidth(1.8)
            if k:plot.setDash(4,2)
            plot.drawPath(line);plot.setDash()
        out.append([site,mode,end-1,a,b,e,l,u,','.join(map(str,z.astype(int)))])
        print(site,mode,round(a,4),round(b,4),round(e,4),round(l,4),round(u,4))
label(73,223,'Solid = minimum area       Dashed = minimum peak       Coincident curves indicate identical penalties',9)
plot.save()
pd.DataFrame(out,columns='site objective partitions area_WK peak_W exergy_W lower_W upper_W labels'.split()).to_csv('design.csv',index=False)
