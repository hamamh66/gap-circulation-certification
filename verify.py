"""Reproduce both tables and the circulation plot. Habib Hamam, MIT."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import jn_zeros
from scipy.linalg import eigh
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
out=Path(__file__).resolve().parent
def save(name,rows):
    with (out/name).open('w',newline='') as f: csv.writer(f).writerows(rows)
    for row in rows: print(*row)
def ritz(R,n,l=24):
    z,w=np.polynomial.legendre.leggauss(l)
    r=(1+z[:,None])/2
    th=np.arange(4*l)*np.pi/(2*l)
    x,y=(r*np.cos(th)).ravel(),(r*np.sin(th)).ravel()
    W=np.sqrt(np.repeat((w[:,None]*r).ravel()*np.pi/(4*l),4*l))
    s=1-x*x-y*y
    def m(i,j): return x**max(i,0)*y**max(j,0)
    X=[];Y=[];D=[]
    for d in range(n+1):
        for i in range(d+1):
            j=d-i
            p=m(i,j);u=i*m(i-1,j);v=j*m(i,j-1)
            X.append(W*(s*s*u-4*x*s*p)/np.sqrt(R))
            Y.append(W*(s*s*v-4*y*s*p)*np.sqrt(R))
            xx=s*s*i*(i-1)*m(i-2,j)-8*x*s*u+(8*x*x-4*s)*p
            yy=s*s*j*(j-1)*m(i,j-2)-8*y*s*v+(8*y*y-4*s)*p
            D.append(W*(xx/R+R*yy))
    X,Y,D=map(np.array,(X,Y,D))
    return eigh(D@D.T,X@X.T+Y@Y.T,eigvals_only=True)[0]
exact=jn_zeros(1,1)[0]**2
rows=[['aspect','n0','n2','n4','n6','n8','n10','rms_factor','change_32']]
for R in [1,1.5,2,3,4]:
    L=[ritz(R,n) for n in range(0,11,2)]
    assert max(np.diff(L))<1e-8
    rows.append([R,*L,1/np.sqrt(L[-1]),abs(L[-1]-ritz(R,10,32))])
assert abs(rows[1][6]-exact)<1e-8
print('disk',exact)
save('ellipse.csv',rows)
# Independent integration of harmonic moments over displaced disks, area/pi.
z,w=np.polynomial.legendre.leggauss(48)
r=(z[:,None]+1)/2
t=np.arange(256)*2*np.pi/256
rows=[['offset','degree','integrated_width','exact_width','absolute_error']]
b=.2
for d in [0,.4,.75]:
    xy=d+b*r*np.exp(1j*t)
    p=np.ones_like(xy); norm=0
    for k in range(65):
        moment=b*b*np.sum(w[:,None]*r*p)/len(t)
        norm+=(1 if k==0 else 2)*(k+1)*abs(moment)**2
        p*=xy
        if k in (0,4,12,32,64):
            H=np.sqrt(b*b-norm)
            E=np.sqrt(b*b-b**4*(2/(1-d*d)**2-1))
            rows.append([d,k,H,E,abs(H-E)])
    assert abs(H-E)<1e-12
save('circulation.csv',rows)
fig=(out.parent if out.name=='Code' else out)/'Figures'
fig.mkdir(exist_ok=True)
c=Canvas(str(fig/'interval.pdf'),pagesize=(490,222))
c.setAuthor('Habib Hamam')
def line(x,y,X,Y,color='#d6dde2',width=.6):
    c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.line(x,y,X,Y)
def label(x,y,s,size=9,color='#17334a'):
    c.setFillColor(HexColor(color));c.setFont('Helvetica',size);c.drawString(x,y,s)
X=lambda f:48+412*f
Y=lambda v:88+120*v
for k in range(-1,3):
    v=k/2;line(48,Y(v),460,Y(v),'#677989' if k==0 else '#d6dde2')
    label(20,Y(v)-3,'%g'%v)
for k in range(6):
    f=k/5;label(X(f)-5,14,'%g'%f)
    line(X(f),26,X(f),210)
f=np.linspace(0,1,1001)
a=.75*f;h=np.sqrt(f*(1-f))
def curve(x,y,fill=False,color='#155b77'):
    p=c.beginPath();p.moveTo(X(x[0]),Y(y[0]))
    for i,j in zip(x[1:],y[1:]):p.lineTo(X(i),Y(j))
    c.setFillColor(HexColor(color));c.setStrokeColor(HexColor(color));c.setLineWidth(1.5)
    c.drawPath(p,stroke=int(not fill),fill=int(fill))
curve(np.r_[f,f[::-1]],np.r_[a+h,(a-h)[::-1]],True,'#cce9eb')
for v in (a+h,a-h):curve(f,v)
curve(f,a,color='#338b89')
line(48,88,460,88,'#263f53',.9)
c.setDash(3,2);line(X(.64),27,X(.64),195,'#ad4c2c',1.2);c.setDash()
label(48,211,'Normalised circulation',10)
label(60,175,'Both signs possible',11)
label(353,57,'Positive only',11)
label(X(.64)+5,32,'0.64',9,'#ad4c2c')
label(196,1,'Fraction of gap area',10)
c.save()
