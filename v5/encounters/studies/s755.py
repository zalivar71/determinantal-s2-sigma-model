from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from scipy.interpolate import RegularGridInterpolator

p=Path(__file__).resolve().parents[1]
def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

rho,C=.3,.8
gammas=[np.pi/2,np.pi-.01]
marks=[.1,.15,.2]
def arg(t,m):
    return .6*np.sqrt((t-.5)**2-(5*m)**2)

def radial(delta,end):
    # D=pi-F. Keep the initial small gap as an independent variable.
    u=1.e-6
    def fun(t,y):
        return [y[1],np.sin(y[0])-y[1]/t]
    def event(t,y):
        return y[0]-np.pi
    def turn(t,y):
        return y[1]
    sol=solve_ivp(fun,(u,end),[delta+np.sin(delta)*u*u/4,np.sin(delta)*u/2],
                  method='DOP853',rtol=5.e-13,atol=delta*5.e-14,max_step=.15,
                  dense_output=True,events=(event,turn))
    if not (sol.success): raise ValueError("numerical precondition")
    return sol

def delay(q):
    d=np.exp(-float(q))
    sol=radial(d,3*q+25)
    z=sol.t_events[0][0]
    zeros=sol.t_events[0]
    zeros=zeros[zeros<=2*z]
    turns=sol.t_events[1]
    turns=turns[(turns>z)&(turns<2*z)]
    def energy(x):
        D,Dp=sol.sol(x)
        return Dp**2/2+1+np.cos(D)
    return dict(q=q,z=z,B=energy(z),end=energy(2*z),count=len(zeros),
                spacing=min(np.diff(zeros)),amp=min(abs(np.pi-sol.sol(turns)[0])))

def field(n,g,mirror):
    # The second path goes out and back. No radial equation in this recurrence.
    h=3./n
    r=np.arange(n+1)*h
    s=np.r_[r,r[-2::-1]]
    P=np.zeros((n+1,2*n+1,3))
    P[:,0,:]=np.array([np.cos(r),np.sin(r),0*r]).T
    P[0,:,:]=np.array([np.cos(s),np.sin(s)*np.cos(g),mirror*np.sin(s)*np.sin(g)]).T
    for j in range(2,3*n+1):
        a=np.arange(max(1,j-2*n),min(n,j-1)+1)
        b=j-a
        mid=P[a-1,b]+P[a,b-1]
        prev=P[a-1,b-1]
        P[a,b]=2*mid*((mid*prev).sum(1)/(mid*mid).sum(1))[:,None]-prev
    ret=max(np.linalg.norm(P[:,0]-P[:,-1],axis=1))
    norm=np.max(abs((P*P).sum(axis=2)-1))
    Q=P[:,:n+1]
    U,V=np.gradient(Q,h,axis=(0,1),edge_order=2)
    A=RegularGridInterpolator((r,r),np.concatenate((Q,U,V),axis=-1))
    return A,norm,ret

def test(n,i,mirror,sol):
    data,norm,ret=field(n,gammas[i],mirror)
    def read(t,m):
        u=t+5*m
        v=t-5*m
        vals=data(np.stack([rho*(u-.5),rho*(v-.5)],axis=-1))
        N,U,V=np.split(vals,3,axis=-1)
        T=rho*(U+V)
        X=rho*(V-U)/C
        xx=(X*X).sum(axis=-1)
        dot=(X*T).sum(axis=-1)
        d=np.sqrt((1+xx)*(1-(T*T).sum(axis=-1))+dot**2)
        H=(1+xx)/d
        Pi=((1+xx)[...,None]*T-dot[...,None]*X)/d[...,None]
        p0=-(Pi*X).sum(axis=-1)
        area=(N*np.cross(T,X)).sum(axis=-1)
        b=.42
        g=1/np.sqrt(1-b*b)
        area2=(N*np.cross(g*(T+b*X),g*(X+b*T))).sum(axis=-1)
        return area,H,p0,d,area2
    rows=[]
    for m in marks:
        t=np.linspace(2.6,7.5,301)
        area,H,p0,d,area2=read(t,m)
        F=np.pi-sol.sol(arg(t,m))[0]
        zeros=[]
        for j in np.flatnonzero(area[:-1]*area[1:]<0):
            zeros.append(brentq(lambda z:float(read(np.array([z]),m)[0][0]),t[j],t[j+1]))
        te=.5+np.sqrt((sol.t_events[0][0]/.6)**2+(5*m)**2) if i==0 else None
        rows.append(dict(m=m,zeros=zeros,exact=te,H=max(abs(H-1/C)),p=max(abs(p0)),
                         start=area[0],end=area[-1],boost=max(abs(area-area2)),
                         stress=1-d[-1],minimum=min(d),
                         area=max(abs(area-mirror*2*rho*rho/C*np.sin(F))),
                         metric=max(abs(d-C-4*rho*rho/C*np.sin(F*.5)**2))))
    return dict(n=n,kind=i,mirror=mirror,norm=norm,back=ret,rows=rows)

def compute():
    sol=[radial(np.pi-g,4.3) for g in gammas]
    def ramp(x):
        return 1/(1+np.exp(np.clip(1/x-1/(1-x),-700,700)))
    I=quad(lambda u:(1-np.sqrt(1-4*(rho*ramp(u))**2))/2,0.,1.,epsabs=1.e-13)[0]
    return dict(first=sol[0].t_events[0][0],W=2*(.9+2*I),ramp=I,
                grid=[test(n,i,j,sol[i]) for n in (120,240,480)
                      for i,j in ((0,1),(1,1),(0,-1))],
                delay=[delay(q) for q in (12,24,48,96)])
