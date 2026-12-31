from pathlib import Path
import math as m
import cmath
import json

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    width=8*m.pi
    # Finite quadrature fixture for two moments, not a C-infinity cutoff.
    f=[.5*m.sin(m.pi*(i+.5)/8)**2 for i in range(8)]
    def line(pieces):
        terms=[]
        for scale,proj in pieces:
            dx=scale*width/len(f)/abs(proj)
            for x in f:
                terms.append([proj*x*dx,x*dx,x*x*dx,-proj*x*x*dx])
        return list(map(m.fsum,zip(*terms)))
    a=1/3
    b=m.sqrt(1-a*a)
    rays=[(1,0,0),(.6,.8,0),(.6,0,.8)]
    one=[line([(1,a*x+b*z)]) for x,y,z in rays]
    two=[line([(2,x),(1,-x)]) for x,y,z in rays]
    data={'one':sum(one,[]),'two':sum(two,[])}
    g,j=one[0][:2]
    def A(z):return cmath.exp(.25j*(g+j)*(1-z))
    def B(z):return cmath.exp(.25j*(g-j)*(1-z))
    z=.8
    whole=cmath.exp(.5j*((1-(z+1/z)/2)*g+(1/z-z)*j/2))
    data['split']=[whole.real,whole.imag,abs(whole-A(z)*B(1/z)),
                   A(0).real,B(0).real,abs(A(-1)-1),abs(B(-1)-1)]
    def restore(rows,err):
        t=[(G+err)/(J-err) for G,J,*_ in rows]
        return [t[0],(t[1]-.6*t[0])/.8,(t[2]-.6*t[0])/.8]
    data['direction']=restore(one,0)+restore(two,0)
    eps=.001
    def bounds(rows):
        # inverse Frobenius norm is a safe upper bound
        cap=m.sqrt(1+2*(.75**2+1.25**2))*m.hypot(*(2*eps/(r[1]-eps) for r in rows))
        return [m.dist(restore(rows,0),restore(rows,eps)),cap]
    data['noise']=bounds(one)+bounds(two)
    data['gap']=[]
    for proj in (a,1.):
        x=.5
        G=proj*x
        h=1+x*x
        data['gap'].append(h*h-(1+x*x+G*G+(x*G)**2))
    return data

replay_data = compute_data
