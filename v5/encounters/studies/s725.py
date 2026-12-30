import math as m
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq

p=Path(__file__).resolve().parents[1]
a,b,vs=.6,.8,.35
base=m.asin(a)
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'

def shape(v):
    h=m.sqrt(1-v*v)
    return h,h/(1+v),m.acos(v)
hs,ps,bs=shape(vs)
def gap(v):
    h,r,beta=shape(v)
    return (h+hs)*2*m.log((ps+r)/(ps-r))+(v-vs)*(2*(beta+bs)-2*m.pi)
lo,hi=vs,1.
for _ in range(60):
    mid=(lo+hi)/2
    if gap(mid)>0: lo=mid
    else: hi=mid
vf=mid
hf,pf,bf=shape(vf)
q=((ps-pf)/(ps+pf))**2
ell=-m.log(q)
psi=2*(bf+bs)-2*m.pi
targetL=2*b/a*((1+vs)*psi-hs*ell)
targetG=-(b*targetL+2*a*psi)/2

def bump(z):
    return np.exp(4-1/(z*(1-z)))

def profile(n,delta):
    z,w=roots_legendre(n)
    z,w=(z+1)/2,w/2
    def integral(d,x=1.):
        g=base+d*bump(z*x)
        return x*(np.array([np.sin(g)-a,np.cos(g)-b,(1-np.cos(g-base))/2]) @ w)
    mat=np.array([integral(-delta),integral(delta)]).T
    lengths=np.linalg.solve(mat[[0,2]],np.array([2*psi,targetG]))
    l,r=lengths
    sc=-l*integral(-delta,.5)[0]/a
    left=sc-l/2
    end=left+l+r
    def read(s):
        if s<=left: return a,b,0.,0.
        if s>=end:
            D,L,G=mat @ lengths
            return a,b,D,L
        z1=(s-left)/l
        if z1<1:
            d=-delta
            y=z1
            prev=np.zeros(3)
            wid=l
        else:
            d=delta
            y=(s-left-l)/r
            prev=l*mat[:,0]
            wid=r
        if y<=0: return a,b,*prev[:2]
        g=base+d*bump(y)
        return m.sin(g),m.cos(g),*(prev+wid*integral(d,y))[:2]
    return lengths,mat @ lengths,sc,left,end,read

def rootfn(T,X,side):
    f=(X-vf*T)/hf
    s=(X-vs*T)/hs
    z=abs(f-s)/2
    k=z+m.log1p(m.exp(-2*z))-m.log(2)+ell/2
    return (f+s)/2-side*(k+m.log1p(m.sqrt(1+m.exp(-2*k))))

def coord(T,side):
    return brentq(lambda X:rootfn(T,X,side),-abs(T)-50,abs(T)+50)

def runclock(n,delta):
    lengths,total,sc,left,end,read=profile(n,delta)
    rows=[]
    horizon=20*(100+abs(left)+abs(end))/(1-vf)
    for t in [-horizon,sc/2,horizon]:
        def point(s):
            A,C,D,L=read(s)
            T=a*t+D/2
            X=a*(t-s)-D/2
            x=b*(t-s)-L/2
            return T,X,x,A,C
        obs=[]
        for side in (-1,1):
            bound=4*abs(t)+end-left+200
            s=brentq(lambda u:rootfn(*point(u)[:2],side),-bound,bound)
            T,X,x,A,C=point(s)
            z=((X-vf*T)/hf-(X-vs*T)/hs)/2
            u=m.tanh(z)/m.sqrt(1+q*(2*m.exp(-abs(z))/(1+m.exp(-2*abs(z))))**2)
            f=(1-side*u)/hf
            k=(1+side*u)/hs
            v=(f*vf+k*vs)/(f+k)
            den=(1-v)*a+(1+v)*A
            U=((1+v)*b*A-(1-v)*a*C)/den
            obs.append(dict(s=s,X=X,T=T,x=x,A=A,U=U,V=v,rate=2*a*A/den,
                            invwidth=[((1-j)*a+(1+j)*A)/(h*(b+C)) for j,h in [(vf,hf),(vs,hs)]]))
        rows.append(dict(t=t,points=obs))
    shifts=[]
    for i,(v,h) in enumerate([(vf,hf),(vs,hs)]):
        u,w=rows[0]['points'][i],rows[2]['points'][1-i]
        shifts.append([(w['x']-b*v*horizon)-(u['x']+b*v*horizon),
                       ((w['X']-v*w['T'])-(u['X']-v*u['T']))/h])
    return dict(n=n,delta=delta,lengths=list(lengths),total=list(total),edges=[left,end],
                margin=(1+vs)*b*m.sin(base-delta)-(1-vs)*a*m.cos(base-delta),rows=rows,shifts=shifts)

def generator(T,x):
    f=np.exp((x-vf*T)/hf+ell/2)
    s=np.exp((x-vs*T)/hs+ell/2)
    tau=1-q*f*s+1j*(s+f)
    dt=q*f*s*(vf/hf+vs/hs)-1j*(s*vs/hs+f*vf/hf)
    unit=tau/np.conj(tau)
    c,S=unit.real,unit.imag
    z=2*(dt/tau).imag
    g=np.zeros((len(x),3,3))
    g[:,2,0],g[:,2,1],g[:,0,2],g[:,1,2]=S,z,-S,-z
    return g,c,S

def stable(T,x):
    # Divide all four terms and tau_T by the same real factor before ratios.
    lf=(x-vf*T)/hf+ell/2
    ls=(x-vs*T)/hs+ell/2
    lt=lf+ls-ell
    m0=np.maximum.reduce([lf,ls,lt,np.zeros_like(x)])
    f,s,t=np.exp(lf-m0),np.exp(ls-m0),np.exp(lt-m0)
    tau=np.exp(-m0)-t+1j*(s+f)
    dt=t*(vf/hf+vs/hs)-1j*(s*vs/hs+f*vf/hf)
    unit=tau/np.conj(tau)
    c,S=unit.real,unit.imag
    z=2*(dt/tau).imag
    g=np.zeros((len(x),3,3))
    g[:,2,0],g[:,2,1],g[:,0,2],g[:,1,2]=S,z,-S,-z
    return g,c,S


def solve(T,k,clock,remote=False):
    l,r=coord(T,-1),coord(T,1)
    cuts=[l-40,l,r,r+40]
    angle=T-psi
    R=np.array([[m.cos(angle),-m.sin(angle),0],[m.sin(angle),m.cos(angle),0],[0,0,1.]])
    out=[]
    integral=0.
    pieces=list(zip(cuts,cuts[1:]))
    if remote:
        pieces=[(l-40,l),(l,l+40),(r-40,r),(r,r+40)]
    for start,stop in pieces:
        n=m.ceil((stop-start)*k)
        dx=(stop-start)/n
        g,c,S=(stable if remote else generator)(T,np.linspace(start,stop,2*n+1))
        z0=R[2,2]
        for j in range(0,2*n,2):
            k1=R @ g[j]
            k2=(R+dx/2*k1) @ g[j+1]
            k3=(R+dx/2*k2) @ g[j+1]
            k4=(R+dx*k3) @ g[j+2]
            R=R+(dx/6)*(k1+2*k2+2*k3+k4)
            integral+=dx*(1-.5*(c[j]*z0+c[j+2]*R[2,2]))
            z0=R[2,2]
        if stop not in (l,r): continue
        left,end,read=clock
        s=brentq(lambda v:a*v+read(v)[2]-T+stop,min(left,-500)-500-4*abs(T)*int(remote),max(end,500)+500+4*abs(T)*int(remote))
        A,C,D,L=read(s)
        N=R[:,0]
        u,v=c[-1]*R[:,1],S[-1]*R[:,2]
        pi=((a+A)*u+(a-A)*v)/(b+C)
        nx=((a-A)*u+(a+A)*v)/(b+C)
        P=-pi @ nx
        H=m.sqrt(1+nx @ nx+pi @ pi+P*P)
        w=H-b-a*np.cross(N,pi)[2]
        J=P-a*np.cross(N,(P*pi-nx)/H)[2]
        lp,lm=pi+nx,pi-nx
        lp,lm=lp/np.linalg.norm(lp),lm/np.linalg.norm(lm)
        gp=(1-b*C-a*A)/2
        rp,rm=1-np.cross(N,lp)[2],1-np.cross(N,lm)[2]
        checks=[np.linalg.norm(lp+lm),H-2/(b+C),P-(b-C)/(b+C),
                w/H-gp-a*(a*rp+A*rm)/2,J-w*P/H-gp-a*(-a*rp+A*rm)/2,
                np.linalg.norm(R.T @ R-np.eye(3))]
        val=complex(N[0],N[1])*np.exp(-1j*(T-D/2))
        out.append(dict(A=A,H=H,P=P,height=N[2],phase=float(np.angle(val)),errors=checks))
    far=np.linalg.norm(R[:,0]-np.array([m.cos(T),m.sin(T),0.]))
    return dict(T=T,centers=out,far=far,weight=a*integral)

def first():
    clock=profile(160,.12)[-3:]
    return dict(vf=vf,ell=ell,psi=psi,target=[2*psi,targetL,targetG],
                sides=[gap((vs+vf)/2),gap((1+vf)/2)],
                clock=[runclock(n,d) for d in (.12,.06) for n in (96,160)],
                frames=[[solve(T,k,clock) for T in (-120,0,120)] for k in (48,96)])

def compute():
    data=first()
    clock=profile(160,.12)[-3:]
    data['remote']=[[solve(T,k,clock,True) for T in (-100000,100000)] for k in (48,96)]
    return data
