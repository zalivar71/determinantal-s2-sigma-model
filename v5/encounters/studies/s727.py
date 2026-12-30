from pathlib import Path
from functools import lru_cache
import math
import json
import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp, quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

p=Path(__file__).resolve().parents[1]
b,k,L=.6,.4,5.
t0=-5.
fac=.2

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'

def C(s):
    z=np.maximum(1.-np.asarray(s)**2,1.e-12)
    deriv=-2*fac*s*np.exp(1-1/z)/z**2
    return np.sqrt(1-4*deriv**2)

def slope(s):
    return (b+C(s))/2

@lru_cache(maxsize=16384)
def R(s):
    u=abs(s)
    val=quad(slope,0,min(u,1.),epsabs=2.e-13,epsrel=2.e-13)[0]
    return math.copysign(val+max(0.,u-1)*(1+b)/2,s)

@lru_cache(maxsize=8192)
def invert(x):
    return brentq(lambda s:R(s)-x,-100,100,xtol=1.e-14)

def mktrace(m,T,side,n):
    t=np.linspace(0,T,n+1)
    init=invert((b-m)*t0-side*L/2)
    sol=solve_ivp(lambda _,s:(b-m)/slope(s),(0,T),[init],method="DOP853",
                  max_step=.08,dense_output=True,rtol=3.e-13,atol=2.e-14)
    if not (sol.success): raise ValueError("numerical precondition")
    s=sol.sol(t)[0]
    c=C(s)
    H=2/(b+c)
    P=(b-c)/(b+c)
    return t,H,P

def wall(t,H,P,m,side):
    def integ(f):
        return cumulative_simpson(f,x=t,initial=0.)
    d=m*H-P
    D=integ(d)
    z=t-side*D
    x=m*t0+side*L/2+.5*integ(((P-side)/H)*(1-side*d))
    return float(D[-1]),float(max(abs(d))),PchipInterpolator(z/2,x)

def trial(n,m,T):
    traces=[mktrace(m,T,i,n) for i in (-1,1)]
    Dl,dl,left=wall(*traces[0],m,-1)
    Dr,dr,right=wall(*traces[1],m,1)
    tstar=min(left.x[-1],right.x[-1])
    gap=lambda t: float(right(t)-left(t))
    tc=brentq(gap,0,tstar) if gap(tstar)<=0 else None
    data=[Dl,Dr,dl,dr]
    # independent direct check on the initial slice
    def edges(t):
        return [invert((b-m)*(t0+t)-side*L/2) for side in (-1,1)]
    sl,sr=edges(0)
    el,er=edges(T)
    S=sl-sr
    Sx=quad(lambda x:1/slope(invert(b*t0-x)),m*t0-L/2,m*t0+L/2,
            points=[x for x in (b*t0-R(1),b*t0,b*t0+R(1)) if abs(x-m*t0)<L/2],
            epsabs=1.e-10,epsrel=1.e-10)[0]
    tcheck=min(S/2,tstar)
    physical=R(sl)-R(sr+2*tcheck)
    # right-going s=sl; left-going s=sr+2t
    def event(t):
        return R(sr+2*t)-(b-m)*(t+t0)-L/2
    tleft=brentq(event,0,T)
    tright=L/(b-m)
    return dict(n=n,m=m,T=T,record=data,tc=tc,tstar=tstar,gap=gap(tcheck),
                direct=[T+sl-el,T+sr-er,S,Sx,physical],travel=[tleft,tright],
                spread=max(float(max(abs(H-2/(b+1)))) for t,H,P in traces))

def reflect(a,b1,c):
    v=b1+c
    return (2*(a @ v)/(v @ v))*v-a

def patch(n,alpha):
    d=fac/n
    angle=np.linspace(0,fac,n+1)
    first=np.column_stack((np.cos(angle),np.sin(angle)*math.cos(alpha),np.sin(angle)*math.sin(alpha)))
    points=[]
    turn=[]
    norm=0.
    for sign in (-1,1):
        row=np.zeros_like(first)
        row[0]=[math.cos(d),sign*math.sin(d),0.]
        for j in range(n):
            row[j+1]=reflect(first[j],first[j+1],row[j])
        points.append(row[-1])
        norm=max(norm,float(max(abs(np.sum(row*row,axis=1)-1))))
        last=row[-1]
        for j in range(n,0,-1):
            last=reflect(first[j],first[j-1],last)
        turn.append(float(np.linalg.norm(last-row[0])))
    tangent=(points[1]-points[0])/(2*d)
    fxi=(3*first[-1]-4*first[-2]+first[-3])/(2*d)
    rate=2*k*tangent[2]
    return dict(n=n,angle=alpha,rate=rate,rank=np.linalg.norm(np.cross(fxi,tangent)),
                unit=norm,back=max(turn),values=np.array(points).tolist())

def compute():
    # maximum of |F'| where 1/s^2+4/(1-s^2)-2/(1-s^2)^2=0
    s=3**(-.25)
    return dict(cmin=C(s),R=R(1),delay=(1+b)-2*R(1),
        walls=[trial(n,m,T) for m,T in ((.3,10.),(0.,10.),(.3,20.)) for n in (4096,8192)],
        patches=[patch(n,x) for x in (0.,math.pi/4,-math.pi/4) for n in (64,128,256)])
