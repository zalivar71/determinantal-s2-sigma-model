from pathlib import Path
import math
import json
import numpy as np
from scipy.integrate import quad

p=Path(__file__).resolve().parents[1]
a=.6
b=math.sqrt(1-a*a)
mu=a/b
u=.6
g=math.sqrt(1-u*u)
theta=math.acos(u)
vel=b*u

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def integrate(f,l,r):
    return quad(f,l,r,epsabs=2e-12,epsrel=2e-12)[0]

def primitive(c):
    return c/(b*(b-a*c))

def field(t,x,C,F,c):
    T=a*t+C+theta
    z=(mu*x+F-u*(a*t+C))/g
    h=1/math.cosh(z)
    r=math.tanh(z)
    E=complex(math.cos(T),math.sin(T))
    m=E*complex(u,g*r)
    def vec(w,v):
        return np.array([w.real,w.imag,v])
    n=vec(m,g*h)
    def deriv(dT,dX):
        l=dX-u*dT
        return vec(1j*m*dT+1j*E*h*h*l,-h*r*l)
    k=primitive(c)
    V=deriv(a+b*c,b*k)
    G=deriv(c,mu+k)
    d=math.sqrt((1+G @ G)*(1-V @ V)+(V @ G)**2)
    P=((1+G @ G)*V-(V @ G)*G)/d
    flux=-((1-V @ V)*G+(V @ G)*V)/d
    return n,P,flux,np.cross(n,P)[2],np.cross(n,flux)[2],d+V @ P,-G @ P,G

def jets():
    ans=[]
    for base in [-.09,.0,.08]:
        def local(t,x):
            y=x+b*t
            return field(t,x,.15+y*base+.02*y*y,.44+integrate(lambda w:primitive(base+.04*w),0,y),
                         base+.04*y)
        n,P,J,q,j,H,s,G=local(0,0)
        k=primitive(base)
        d=b-a*base
        rho=1/math.cosh((.44-u*.15)/g)**2
        Lx=mu+k-u*base
        Lt=b*(k-u*base)-u*a
        D=rho*Lx
        err=max(abs(H-(1+base**2)/d),abs(s+b*(H-1/b)),abs(q-mu-k+D),
                abs(j+b*k-rho*Lt),abs(H-a*q-b-base**2/d-a*D),
                abs(((-j-b*k)/D)-(-Lt/Lx)))
        for sign in [1,-1]:
            err=max(err,abs(np.linalg.norm(P+sign*G)**2+(1+sign*s)**2-H**2))
        step=1e-5
        R=(local(step,0)[1]-local(-step,0)[1]+local(0,step)[2]-local(0,-step)[2])/(2*step)
        ans.append([base,float(err),float(np.linalg.norm(np.cross(n,R)))])
    return ans

def family():
    def bump(x):
        return math.exp(-1/(x*(1-x))) if 0<x<1 else 0.
    H=60.
    norm=integrate(bump,0,1)
    library=[1.36,-.18,.59,-.49]
    library.append(-2*theta-sum(library))
    def c(s,w):
        return s*bump(w/H)/(norm*H)
    def partial(s,w):
        return (integrate(lambda v:c(s,v),0,w),
                integrate(lambda v:primitive(c(s,v)),0,w))
    values=[]
    for s in library:
        C,K=partial(s,H)
        W=integrate(lambda v:c(s,v)**2/(b-a*c(s,v)),0,H)
        values.append([C,K,W,-b*(W+a*K)])
    slots=[15.+90*i for i in range(len(values))]
    rows=[]
    for i,j in [(0,2),(0,3),(1,2),(1,3)]:
        order=[i,j]+[k for k in range(len(values)) if k not in (i,j)]
        data=np.array([values[k] for k in order])
        C,K,W,P=data.sum(axis=0)
        common=[K-2*g,W+2*a*g,P,C+2*theta]
        def parts(y):
            C=F=0.
            for slot,index in zip(slots,order):
                s=library[index]
                if y<=slot:
                    break
                if y>=slot+H:
                    C+=values[index][0]
                    F+=values[index][1]
                else:
                    dC,dF=partial(s,y-slot)
                    return C+dC,F+dF,c(s,y-slot)
            return C,F,0.
        def edge(t,r):
            x=vel*t+r
            C,F,_=parts(x+b*t)
            return F-g*math.tanh((mu*x+F-u*(a*t+C))/g)
        def charge(t,r):
            x=vel*t+r
            return field(t,x,*parts(x+b*t))[3]-mu
        err=0.
        amounts=[]
        for radius in (85.,175.):
            val=edge(0,radius)-edge(0,-radius)
            amounts.append(val)
            for t in (0.,4.):
                cuts=[-radius,-10.,0.,10.,radius]
                cuts+= [s-(b+vel)*t for k in slots for s in (k,k+H) if s-(b+vel)*t<radius]
                cuts.sort()
                val2=sum(integrate(lambda r:charge(t,r),l,r) for l,r in zip(cuts,cuts[1:]))
                err=max(err,abs(val-val2))
        rows.append([*map(float,common),amounts[0],amounts[1],amounts[1]-amounts[0],err])
    wall=45.
    n,Pi,J,q,j,*_=field(0,wall,*parts(wall))
    dt=1e-4
    derivative=(edge(dt,wall)-edge(-dt,wall))/(2*dt)
    gap=min(W*(H/b+a*K)-b*b*K*K for _,K,W,_ in values)
    return rows,[float(abs(derivative+j-vel*(q-mu))),float(abs(derivative+j)),gap]

def compute_data():
    rows,wall=family()
    return dict(jet=jets(),pair=rows,wall=wall)

replay_data = compute_data
