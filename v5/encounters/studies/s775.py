import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,cumulative_simpson
from scipy.special import expit
from scipy.signal import correlate

def encode(d):
    return json.dumps(d,sort_keys=True,ensure_ascii=False,allow_nan=False,indent=2)+'\n'

D=4096
rho=.75
sig=math.sqrt(1-rho*rho)
c=sig/rho
M=9*math.tau*sig
bound=1+M+2*M*M
step=c/(12*bound)
groups=((0,2,6),(0,4,6))

def slots(g):
    return sorted((3*s+d,w) for s in g for d,w in [(0,1),(9,1),(10,-1j)])

def times(g):
    t=[s for s,w in slots(g)]
    return dict(S=g,diffs=sorted(j-i for i in g for j in g),pulses=t,
                triple=[s for s in t if s+6 in t and s+18 in t],
                order=''.join('A' if w==1 else 'b' for _,w in slots(g)))

def ramp(t):
    x=t[1:-1]
    y=1/(1-x)-1/x
    return np.r_[0.,expit(y),1.],np.r_[0.,expit(y)*expit(-y)*(1/x**2+1/(1-x)**2),0.]

def trace(g,N):
    n=N*8
    s,ds=ramp(np.arange(N+1)/N)
    v=math.tau*s
    f=np.zeros(10*n,dtype=complex)
    vel=np.zeros(len(f))
    for j,w in slots(g):
        u=j*(n//3)
        f[u:u+N+1]=sig*w*(np.sin(v)+1j*rho*(1-np.cos(v)))
        vel[u:u+N+1]=sig*math.tau*ds*8/D
    def lag(x):
        return float(np.sum(x[:-6*n]*x[2*n:-4*n]*x[6*n:]))
    a=abs(f)**2
    q=vel**2
    s3=lag(f.imag)/float(np.sum(abs(f.imag)**3))
    return (np.array([f.real,f.imag]),dict(J=lag(a)/float(np.sum(a**3)),
        J_e=lag(q)/float(np.sum(q**3)),B=s3,B_per_D=lag(f.imag)/n,work=float(sum(q))*D/n,
        vmax=float(max(vel)),floor=math.sqrt(1-float(max(a)))))

def archive(n):
    (f,x),(g,y)=[trace(w,n) for w in groups]
    def corr(x):
        return np.array([correlate(a,b,method='fft') for a in x for b in x])
    u=corr(f)
    err=float(np.max(abs(u-corr(g)))/np.sum(f*f))
    shift=float(np.max(abs(u-corr(np.roll(f,n,axis=1))))/np.sum(f*f))
    return dict(n=n,first=x,second=y,error=err,shift=shift)

def formula(g):
    Z=0j
    z=1+0j
    for _,w in slots(g):
        Z+=z*c*(-1+1j)*w
        z*=-1j
    return Z,z

def transport(g):
    # Direct extrinsic parallel ODE, independent of the complex rule.
    E=np.eye(3)[0]
    state=np.r_[E,0.,0.]
    for _,w in slots(g):
        def rhs(t,state):
            x=sig*w*complex(math.sin(t),rho*(1-math.cos(t)))
            y=sig*w*complex(math.cos(t),rho*math.sin(t))
            P=np.array([x.real,x.imag,rho**2+sig**2*math.cos(t)])
            dP=np.array([y.real,y.imag,-sig**2*math.sin(t)])
            T=state[:3]
            return np.r_[-(T @ dP)*P,T @ dP,np.cross(P,T) @ dP]
        sol=solve_ivp(rhs,(0,math.tau),state,method='DOP853',rtol=2e-12,atol=2e-14)
        if not (sol.success): raise ValueError("numerical condition in study 775")
        state=sol.y[:,-1]
    return complex(*state[3:]),complex(state[0],-state[1])

def front(g,n,w):
    # At F=0 start from the input W, taking theta as its piecewise coordinate.
    t=np.linspace(0,math.tau,n+1)
    U=np.array([sig*np.conj(w)*u*(-1j)**j*np.exp(1j*rho*t)
                for j,(_,u) in enumerate(slots(g))])
    # Rows of triad are P,T,H in the initial frame of the outgoing E.
    E=np.array([[0.,0.,1.],[1.,0.,0.],[0.,1.,0.]])
    def curvature(U):
        acc=cumulative_simpson(U.imag,dx=math.tau/n,axis=1,initial=0.)
        return acc+np.r_[0.,np.cumsum(acc[:-1,-1])][:,None]
    def rhs(U,E):
        k=curvature(U)
        m=k[-1,-1]
        P,T,H=E
        return -1j*k*U,np.array([T,-P+m*H,-m*T])
    k=float(curvature(U)[-1,-1])
    steps=n//16
    dt=step/steps
    angles=[E[0].copy()]
    for j in range(2*steps):
        x1,y1=rhs(U,E)
        x2,y2=rhs(U+x1*dt/2,E+y1*dt/2)
        x3,y3=rhs(U+x2*dt/2,E+y2*dt/2)
        x4,y4=rhs(U+x3*dt,E+y3*dt)
        U+=dt/6*(x1+2*x2+2*x3+x4)
        E+=dt/6*(y1+2*y2+2*y3+y4)
        if j+1 in (steps//2,steps,2*steps):
            angles.append(E[0].copy())
    a,b,d,e=angles
    return dict(k=k,Kh=float(a @ np.cross(d,e))/step**3,
                half=float(a @ np.cross(b,d))/(step/2)**3,
                points=[x.tolist() for x in angles],
                orth=float(np.max(abs(E @ E.T-np.eye(3)))))

def compare(g):
    def xy(z):return [z.real,z.imag]
    Z,z=formula(g)
    T,t=transport(g)
    base=[Z.imag,-Z.real]
    u=Z*complex(math.cos(.71),math.sin(.71))
    return dict(Z=xy(Z),phase=xy(z),parsed=xy(T),turned=xy(t),
                k=base,modulus=abs(Z),rot=[u.imag,-u.real],
                projected_after_turn=(Z*Z.conjugate()/abs(Z)).imag,
                front=[[front(g,n,w) for w in (1,1j)] for n in (128,256)])

def compute():
    s,v=ramp(np.linspace(0,1,193))
    angles=math.tau*s
    z=sig*(np.sin(angles)+1j*rho*(1-np.cos(angles)))
    mirror=z.conjugate()
    retrace=np.r_[z,z[::-1]]
    # Reverse the actual loop in extrinsic coordinates; development cancels in
    # the continued frame. Check each segment by exact reverse indexing.
    rev=max(abs(np.diff(retrace)+np.diff(retrace)[::-1]))
    return dict(times=[times(g) for g in groups],archive=[archive(n) for n in (96,192)],
        D=D,refine=[[n,trace(groups[0],n)[1]['B']] for n in (384,768,1536,3072)],c=c,step=step,eta=c*step**3/12,eta2=c*step**2/48,bound=bound,
        compare=[compare(g) for g in groups],
        control=dict(E_work=float(2*np.sum((.5*v/D)**2)*D/(2*192)),
             mirror=[float(max(abs(z.real-mirror.real))),float(max(abs(z.imag-mirror.imag)))],
             return_error=abs(float(rev)),vmax=math.tau*sig*64/D))
