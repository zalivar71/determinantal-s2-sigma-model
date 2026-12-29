import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import i0e

A=.25
L=2*math.pi/A
peak=.45
C=math.sqrt(1-4*A*A)
wm=.275*L
bm=peak/2


def encode(obj):
    return json.dumps(obj,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n'


def bump(w):
    x=w/L
    if .15<x<.4:
        u=(x-.15)/.25
        speed=1/(.25*L)
    elif .55<x<.85:
        u=(.85-x)/.3
        speed=-1/(.3*L)
    else:
        return (peak if .4<=x<=.55 else 0.),0.
    if u<.001 or u>.999:
        return (peak if u>.5 else 0.),0.
    logit=1/(1-u)-1/u
    small=math.exp(-abs(logit))
    return peak*(1 if logit>0 else small)/(1+small),peak*speed*small/(1+small)**2*(u**(-2)+(1-u)**(-2))


def solve(fun,a,b,y,n,events=None):
    sol=solve_ivp(fun,(a,b),y,dense_output=True,method='DOP853',rtol=1.e-11,atol=2.e-13,
                  max_step=abs(b-a)/n,events=events)
    if not (sol.success): raise ValueError("solver condition")
    return sol


def radial(delta,s,n):
    def rhs(r,y):
        f=-s*math.sin(y[0])
        return (y[1],f-y[1]/r if r else f/2)
    return solve(rhs,0,320,[delta,0.],n,lambda r,y:y[0]-1.)


def frame(a):
    c=math.cos(a)
    s=math.sin(a)
    return np.array([[c,s,0.],[-s,c,0.],[0.,0.,1.]])


def section(t,lam,rad,n):
    def angle(a,b):
        if a*b==0:
            return rad[1].y[0,0],-math.sin(rad[1].y[0,0])*b
        r=2*math.sqrt(abs(a*b))
        g,h=rad[1 if a*b>0 else -1].sol(r)
        return g,h*r/(2*a)

    def cut(w,y):
        val,slope=bump(w)
        b,bw=lam*val,lam*slope
        g,ga=angle(A*(2*t-w),b)
        c,s=math.cos(g),math.sin(g)
        M,E,F=y[:9].reshape((3,3))
        return np.concatenate([(-A+bw*c)*E+bw*s*F,(A-bw*c)*M+A*ga*F,
                               -bw*s*M-A*ga*E,(A+bw*c)*F-bw*s*E])
    start=frame(2*A*t)
    sol=solve(cut,0,L,np.r_[start.ravel(),np.zeros(3)],n)
    end=sol.y[:,-1]
    loop=max(np.max(abs(end[:9]-start.ravel())),np.max(abs(end[9:]-[0,0,2*math.pi])))
    a=A*(2*t-wm)
    b=lam*bm
    def across(x,y):
        g,_=angle(a,x)
        c,s=math.cos(g),math.sin(g)
        M,E,F=y.reshape((3,3))
        return np.concatenate([c*E+s*F,-c*M,-s*M])
    other=solve(across,0,b,frame(a).ravel(),n//4).y[:,-1]
    path=np.max(abs(sol.sol(wm)[:9]-other))
    err=height=diff=0.
    for w in [wm,*np.linspace(0,L,81)]:
        M,E,F=sol.sol(w)[:9].reshape((3,3))
        a=A*(2*t-w)
        val,slope=bump(w)
        b,bw=lam*val,lam*slope
        g,ga=angle(a,b)
        Mb=math.cos(g)*E+math.sin(g)*F
        D=math.sqrt(1-4*bw*bw)
        J=(C+D)/2
        V=(C-D)/2
        Mx=(A*E-bw*Mb)/J
        Mt=A*E+bw*Mb
        Z=np.stack([Mt-V*Mx,Mx])
        metric=np.diag([-1.,1.])+Z @ Z.T
        d=math.sqrt(-np.linalg.det(metric))
        T=-d*np.linalg.inv(metric)
        pi=T[0]@Z
        err=max(err,abs(M @ M-1),abs(T[0,0]-1/J),abs(T[0,1]-V/J),
                np.max(abs(pi-Mt/J)),abs(d-J*(1+Mx @ Mx)))
        height=max(height,abs(M[2]))
        diff=max(diff,np.linalg.norm(M-frame(a+b)[0]))
        if w==wm:
            reading=[g,pi[2],Mx[2],d,d-(J+(A-bw)**2/J),M[2]]
    return dict(t=t,sign=lam,loop=loop,path=path,mechanics=err,reading=reading,
                max_height=height,max_distance=diff)


def growth(r):
    term=1.
    value=1.
    for j in range(1,int(2*r+60)):
        term*=((r/2)/j)**2
        value+=term
    return [r,math.log(value)/r,abs(math.log(value)-r-math.log(i0e(r)))]


def compute():
    rows=[]
    for n in [128,256]:
        for delta in [.02,.005]:
            rad={s:radial(delta,s,n) for s in [1,-1]}
            hit=rad[-1].t_events[0][0]
            tstar=wm/2+hit**2/(8*A*bm)
            notes=[section(t,lam,rad,n) for t in (0,tstar,256) for lam in [1,-1]]
            later=[[r,*[rad[s].sol(r)[0] for s in (1,-1)]] for r in (40,160,320)]
            rows.append(dict(n=n,delta=delta,hit=hit,tstar=tstar,notes=notes,later=later))
    ws=np.linspace(0,L,4097)
    slopes=np.array([bump(w)[1] for w in ws])
    J=(C+np.sqrt(1-4*slopes**2))/2
    length=L*np.mean(J[:-1])
    return dict(length=length,E=L-length,P=C*L-length,slope=np.max(abs(slopes)),rows=rows,
                growth=[growth(r) for r in [16,64,256,512]])
