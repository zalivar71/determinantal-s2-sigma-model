import json
from pathlib import Path
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit, roots_legendre

pi=math.pi
A=.25
B=.4


def encode(obj):
    return json.dumps(obj,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n'


def algebra():
    rng=np.random.default_rng(710)
    err=ratio=0.
    for _ in range(128):
        G=rng.normal(size=(2,3))*10**rng.uniform(-1,1)
        P=rng.normal(size=2)*10**rng.uniform(-1,1)
        S=-G.T @ P
        Bx=np.cross(*G)
        H=math.sqrt(1+(G*G).sum()+P @ P+S @ S+Bx @ Bx)
        V=(P-G @ S)/H
        E=V[0]*G[1]-V[1]*G[0]
        dN=np.column_stack([V,G])
        g=np.diag([-1.,1.,1.,1.])+dN.T @ dN
        d=math.sqrt(-np.linalg.det(g))
        t=-d*np.linalg.inv(g)
        norm=np.linalg.norm
        err=max(err,abs(t[0,0]-H)/H,norm(t[0,1:]-S)/H,norm(dN @ t[:,0]-P)/(1+norm(P)))
        ratio=max(ratio,max(map(norm,[S,Bx,E]))/(H-1),max(norm(V),norm(G))/math.sqrt(H**2-1))
    return [float(err),float(ratio)]


def step(x):
    y=expit(1/(1-x)-1/x)
    return y,y*(1-y)*(1/(1-x)**2+1/x**2)


def strip(n,sign):
    x,w=roots_legendre(n)
    h=math.sin(pi/4)
    turns=sign*3
    theta=turns*2*pi
    y,dy=step(.75+x/4)
    cap=float(theta*(w@(np.cos(y*pi/2)*dy*pi/2))/(4*(1-h)))
    _,dy=step((x+1)/2)
    end=float(theta*(w @ dy)/2)
    # Regular values at longitude .7, heights +/-.9. Only rising latitude
    # with rotating longitude can meet these values.
    roots=[(.7+2*pi*k)/theta for k in range(-5,6)]
    counts=[sign*sum(0<t<1 and 0<z<1 for t in roots) for z in (.9,-.9)]
    return [n,turns,cap,end,*counts]


def solve(fun,t,y,**kw):
    sol=solve_ivp(fun,(0.,t),y,method='DOP853',rtol=2e-11,atol=2e-13,**kw)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol


def case(delta):
    def radial(r,y):
        g,h=y
        return [h,math.sin(g)-h/r if r else math.sin(g)/2]
    gamma=solve(radial,2*math.sqrt(2*pi*1024*B),[delta,0.],dense_output=True).sol
    c,s=math.cos(delta),math.sin(delta)
    y0=np.array([math.cos(B),-c*math.sin(B),-s*math.sin(B)])
    e0=np.array([0.,1.,0.])+c*(np.array([math.sin(B),c*math.cos(B),s*math.cos(B)])-[0,c,s])
    phi=math.atan2(y0[1],y0[0])

    def along_a(a,y):
        m,e,f=y[:9].reshape((3,3))
        r=2*math.sqrt(a*B)
        g_a=gamma(r)[1]*r/(2*a) if a else B*s
        return np.r_[e,-m-g_a*f,g_a*e,f[2]/(1-m[2]**2)]

    alt=solve(along_a,32*pi,np.r_[y0,e0,np.cross(y0,e0),0.]).y[:,-1]
    out=[]
    x,w=roots_legendre(96)
    q=1-math.sqrt(1-4*A*A)
    ramp=1-np.sqrt(1-4*A*A*step((x+1)/2)[0]**2)
    for m in (16,128,1024):
        k=2*pi*m

        def along_b(b,y):
            g=gamma(2*math.sqrt(-k*b))[0]
            co,si=math.cos(g),math.sin(g)
            n,e,f=y.reshape((3,3))
            return np.r_[co*e+si*f,-co*n,-si*n]

        frame=solve(along_b,-B,np.eye(3).ravel()).y[:,-1]
        z=frame[:3]
        clock=k+math.atan2(z[1],z[0])-phi
        if m==16:
            mismatch=float(max(abs(clock-alt[-1]),np.linalg.norm(frame-alt[:9])))
        gap=[float(np.linalg.norm(z-[math.cos(B),i*math.sin(B),0])) for i in (-1,1)]
        wa=float(q*(k/A-1)+w @ ramp)
        lower=4*pi*(math.sqrt(.5+.4*(k-2*B))-math.sqrt(.5))**2
        out.append(dict(m=m,N=z.tolist(),gap=gap,D=clock,Wa=wa,bound=lower))
    return dict(delta=delta,mismatch=mismatch,out=out)


def compute():
    return dict(algebra=algebra(),strips=[strip(n,s) for n in (64,128) for s in (-1,1)],
                histories=[case(d) for d in (-.02,0.,.02)])
