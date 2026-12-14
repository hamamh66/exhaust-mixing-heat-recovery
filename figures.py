from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor as color
import pandas as pd, numpy as np
ink='#193349';cold='#147679';warm='#BC4D26';grey='#53657A'
def txt(x,y,t,s=10,c=ink,b=False):
 a.setFillColor(color(c));a.setFont('Helvetica-Bold' if b else 'Helvetica',s);a.drawCentredString(x,y,t)
def line(x,y,X,Y,c=ink,w=1):
 a.setStrokeColor(color(c));a.setLineWidth(w);a.line(x,y,X,Y)
def arrow(x,y,X,Y,c=ink):
 line(x,y,X,Y,c,1.6)
 u=np.array([X-x,Y-y]);u=u/np.linalg.norm(u)
 for k in [-1,1]:
  i,j=u*6+k*np.array([-u[1],u[0]])*3
  line(X,Y,X-i,Y-j,c,1.6)
def box(x,y,w,h,t,c=ink):
 a.setFillColor(color('#F2F6F7'));a.setStrokeColor(color(c));a.setLineWidth(1)
 a.roundRect(x,y,w,h,4,fill=1);txt(x+w/2,y+h/2-3,t,10,c,True)
a=Canvas('Control.pdf',pagesize=(540,183),invariant=1)
txt(76,164,'Server exhausts',11,ink,True);txt(251,164,'Adiabatic collector',11,ink,True);txt(431,164,'Heat recovery',11,ink,True)
for y,t,c in [(119,'Hot stream',warm),(59,'Cool stream',cold)]:
 box(15,y-14,112,28,t,c);arrow(127,y,205,89,c)
box(206,66,90,46,'Mixed air');arrow(296,89,370,89)
box(372,70,77,38,'Exchanger',cold);arrow(449,89,526,89)
txt(489,99,'Return air',9);arrow(410,108,410,128,warm);box(355,129,110,21,'Receiver',warm)
a.setDash(4,3);line(331,89,331,34,grey);line(331,34,488,34,grey);a.setDash();arrow(488,34,488,88,grey)
txt(410,18,'Bypass if too cool',10,grey)
txt(248,45,'Enthalpy conserved',9);txt(68,21,'Capacity rates fixed',9)
a.save()
a=Canvas('Measured.pdf',pagesize=(540,224),invariant=1)
b=pd.read_csv('blocks.csv').query("weights=='table'")
for j,(title,lo,hi) in enumerate([('Rear temperature (°C)',24,34),('Integrated loss avoided (%)',0,100)]):
 x=40+j*270
 txt(x+99,208,title,12,ink,True)
 def Y(v):return 44+(v-lo)*135/(hi-lo)
 for v in np.linspace(lo,hi,6):
  line(x-2,Y(v),x+212,Y(v),'#CEDADF',.6);txt(x-16,Y(v)-3,str(int(v)),9)
 for i,(load,g) in enumerate(b.groupby('load')):
  m=x+24+54*i;txt(m,29,str(load)+'%',10)
  if not j:
   for k in range(2,7):
    low,mid,high=g['back'+str(k)].quantile([.1,.5,.9])
    u=m+(k-4)*8; c=warm if k==5 else cold
    line(u,Y(low),u,Y(high),c,1.3);a.setFillColor(color(c));a.circle(u,Y(mid),2.8,fill=1,stroke=0)
    if i==0:txt(u,186,str(k),8,c,True)
  else:
   for shift,k,c in [(-10,1,cold),(10,8,warm)]:
    h=100*g['gain'+str(k)].sum()/g.J_K2.sum()
    a.setFillColor(color(c));a.rect(m+shift-8,44,16,Y(h)-44,fill=1,stroke=0);txt(m+shift,Y(h)+4,'%.0f'%h,8,c)
txt(137,7,'Racks 2 to 6 in order at each load',10);txt(356,7,'Isolate rack 2',10,cold,True);txt(466,7,'Isolate rack 5',10,warm,True)
a.save()
