from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def series(M,t,r):
    z=t*t-r*r
    f=g=h=0.
    for j in range(24,0,-1):
        a=(-M*M/4)**j/(m.factorial(j)*m.factorial(j+1))
        h=h*z+g
        g=g*z+f
        f=f*z+a
    h=2*(h*z+g)
    g=g*z+f
    f=f*z+1.
    w=-M*M/(8*m.pi)
    return w*f,w*2*t*g,w*(2*g+4*t*t*h)

def angles(M,t,r):
    out=[0.]*3
    for i in range(96):
        u=(i+.5)*m.pi/96
        a=M*r*m.sin(u)
        v=M*m.cos(u)
        w=-M*M/(8*m.pi)*2*m.sin(u)**2/96
        w*=m.sinh(a)/a if a else 1.
        for j,h in enumerate((m.cos(v*t),-v*m.sin(v*t),-v*v*m.cos(v*t))):
            out[j]+=w*h
    return out

def bump(z):
    h=1/(1-z*z)
    f=m.exp(1-h)
    return f,-2*z*h*h*f,(4*z*z*h**4-2*h*h-8*z*z*h**3)*f

def virial(M):
    D=E=mass=0.
    for i in range(384):
        r=2*(i+.5)/384
        f,df,d2=bump(r-1)
        v=r*f
        vprime=f+r*df
        acc=d2+2*df/r-M*M*f
        w=4*m.pi*r*r*2/384
        D-=w*(acc*(r*df+f)+v*(r*vprime+v))
        E+=w*.5*(v*v+df*df+(M*f)**2)
        mass+=w*(M*f)**2
    return abs(D-E+mass)/E

def shell(M,x,n=144):
    # velocity = y_1/r times a radial profile, odd under spatial reflection
    freq=(0,12,48)
    den=[0.]*3
    res=[0.]*3
    for i in range(n):
        z=2*(i+.5)/n-1
        r=1.6+.3*z
        w=.6*r*r/n
        f=bump(z)[0]
        part=0.
        for j in range(32):
            a=(j+.5)/32
            part+=a*(series(M,3.3,m.sqrt(r*r+x*x-2*r*x*a))[0]-
                     series(M,3.3,m.sqrt(r*r+x*x+2*r*x*a))[0])/32
        for j,k in enumerate(freq):
            v=f*m.cos(k*z)
            res[j]+=w*2*m.pi*v*part
            den[j]+=w*4*m.pi/3*v*v
    return [abs(y)/m.sqrt(d) for y,d in zip(res,den)]

def compute_data():
    errors=[0.]*5
    for M in (0.,.3,.8,1.3):
        for r in (0.,1.4,2.1,3.3):
            t=3.3
            for j,(a,b) in enumerate(zip(series(M,t,r),angles(M,t,r))):
                errors[j]=max(errors[j],abs(a-b))
            v=M*m.cos(r)
            det=(v*m.sin(v*t))**2+(v*m.cos(v*t))**2
            errors[3]=max(errors[3],abs(det-v*v))
        errors[4]=max(errors[4],virial(M))
    values=shell(.8,.35)
    ref=shell(.8,.35,288)
    return dict(errors=errors,marks=values,checks=[max(shell(.8,0.)),max(shell(0.,.35)),
                max(abs(x-y) for x,y in zip(values,ref))])

replay_data = compute_data
