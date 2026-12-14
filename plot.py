import numpy as np
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from pathlib import Path
r=np.loadtxt('routing.csv',delimiter=',',skiprows=1)
c=Canvas('Routing.pdf',pagesize=(580,238),invariant=1)
def label(x,y,s,size=9,bold=False):
 c.setFillColor(HexColor('#14324A'));c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.drawString(x,y,s)
def stroke(color,width):
 c.setStrokeColor(HexColor(color));c.setLineWidth(width)
label(10,213,'A   Mean integrated penalty (W K)',12,True)
label(302,213,'B   Concentration of excess penalty',12,True)
for j,(k,col) in enumerate(zip(['Common','Fixed split','Predicted','Oracle'],['#9BACB8','#607C97','#00786A','#33456C'])):
 v=r[:,j].mean();y=167-38*j
 label(10,y+4,k,10);c.setFillColor(HexColor(col));c.rect(70,y,165*v/6200,15,fill=1,stroke=0);label(75+165*v/6200,y+4,f'{v:,.0f}',10,True)
label(10,20,'Lower values indicate less loss from mixing.')
x0=330;y0=48;w=222;h=141
for a in [0,25,50,75,100]:
 stroke('#DAE1E6',.55);c.line(x0,y0+h*a/100,x0+w,y0+h*a/100)
 label(301,y0+h*a/100-3,str(a)+'%');label(x0+w*a/100-6,33,str(a))
v=np.sort(r[:,4])[::-1];p=c.beginPath();p.moveTo(x0,y0)
for j,b in enumerate(np.cumsum(v)/v.sum()):p.lineTo(x0+w*(j+1)/len(v),y0+h*b)
stroke('#00786A',2);c.drawPath(p)
a=v[:117].sum()/v.sum();c.setFillColor(HexColor('#BD510F'));c.circle(x0+.05*w,y0+h*a,3,fill=1,stroke=0)
label(354,124,'Worst 5% account for 56.4%',10,True)
label(345,14,'Groups ranked by excess penalty (%)')
c.save()
