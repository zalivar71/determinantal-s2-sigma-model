from pathlib import Path
import math
import json
from itertools import product,combinations
import numpy as np
from scipy.special import j0,j1
from scipy.integrate import quad

p=Path(__file__).resolve().parents[1]
mu=.9
b=1/math.sqrt(1+mu**2)

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def forms():
    rows=[]
    for v,h in [((.4,.32),(.45,-.05)),((.48,.21),(-.39,.12)),((.85,0.),(0.,0.))]:
        v,h=np.array(v),np.array(h)
        d2=(1-v @ v)*(1+h @ h)+(v @ h)**2
        A,B,C=(1-v @ v)/d2,(v @ h)/d2,(1+h @ h)/d2
        disc=math.sqrt(B*B+A*C)
        lo,hi=(B-disc)/A,(B+disc)/A
        m,M=min(-lo,hi),max(-lo,hi)
        eta=(m/M)**3/8
        err=0.
        for r,t in [((.6,.7),(.1,-.4)),((0.,0.),(.2,-.8)),((-.4,.2),(-.3,.1))]:
            r,t=np.array(r),np.array(t)
            vminus,vplus=r+hi*t,r+lo*t
            I=vminus @ vminus
            J=vplus @ vplus
            e=I+eta*J
            j=lo*I+eta*hi*J
            low=eta*lo*I+hi*J
            E=(C*(t @ t)+A*(r @ r))/2
            F=-B*(t @ t)-A*(r @ t)
            err=max(err,abs(E-lo*F-A*J/2),abs(j-low+(1-eta)*(hi*J-lo*I)),
                    lo*e-j,j-(M+2*eta*M)*(r @ r)+(m**3/4)*(t @ t))
        rows.append(list(map(float,[B,lo,hi,err])))
    return rows

def smooth(x):
    if abs(x)>=1:
        return (0.,0.,0.)
    h=1/(1-x*x)
    g=math.exp(1-h)
    d=-2*x*h*h
    return (g,g*d,g*(d*d-2*h*h-8*x*x*h**3))

def readings():
    width=.26
    centers=[.66,1.43,2.4]
    end=3.12
    grid=np.linspace(0,end,105)
    def profile(r,c):
        if r==0:
            return 0.
        return smooth((r-c)/width)[1]/(r*r)
    def integ(f,l,r):
        return quad(f,l,r,epsabs=1e-12,epsrel=1e-12)[0] if r>l else 0.
    def signal(c,s):
        def tail(r):
            d=mu*math.sqrt(max(0.,s*s-r*r))
            return r*r*profile(r,c)*mu**2*(j1(d)/d if d else .5)
        return s*profile(s,c)-integ(tail,c-width,min(s,c+width))
    op=np.array([[signal(c,s) for s in grid] for c in centers])
    column=op[:,-1]
    scale=np.array([1.,-column[0]/column[1],1.])
    records=[]
    integrals=[]
    for signs in product([-1,1],repeat=3):
        weights=scale*signs
        records.append(weights @ op)
        Q=W=0.
        for c,x in zip(centers,weights):
            Q+=integ(lambda r:r*r*x*profile(r,c),c-width,c+width)
            W+=integ(lambda r:r*r*(math.sqrt(1+(b*.12*x*profile(r,c))**2)-1)/b,
                     c-width,c+width)
        integrals.append((Q,W))
    sep=min(np.linalg.norm(i-j) for i,j in combinations(records,2))
    directions=scale[:2] @ op[:2]
    totals=np.array(integrals)
    return list(map(float,[np.max(np.abs(totals[:,0])),np.ptp(totals[:,1]),totals[0,1],
                            min(abs(column)),sep,scale[1],abs(directions[-1]),np.max(abs(directions))]))

def hidden():
    L=.35
    d=L/10
    def jet(x):
        f,df,d2=smooth(x-2)
        return f*(x-1),df*(x-1)+f,d2*(x-1)+2*df
    def B(r):
        return (L/r)*jet((r-L)/d)[2] if r else 0.
    r=2*d
    def term(y):
        return -.5*y*B(y)*j0(mu*math.sqrt(max(0.,L*L-(r-y)**2)))
    direct=-.5*L*d*jet(2)[1]
    actual=quad(term,L+d,L+r,epsabs=1e-13)[0]
    q=quad(lambda y:y*y*B(y),L+d,L+3*d,epsabs=1e-13)[0]
    axis=max(abs(s*B(s)) for s in np.linspace(0,L,31))
    return list(map(float,[abs(q),axis,direct,actual,abs((actual-direct)/direct)]))

def compute_data():
    return dict(boundary=forms(),swaps=readings(),invisible=hidden())

replay_data = compute_data
