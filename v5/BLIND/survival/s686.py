from pathlib import Path
import itertools
import json
import numpy as np
from scipy.integrate import simpson, cumulative_simpson

P=Path(__file__).resolve().parents[1]
pi=np.pi
e1=np.array([1.,0.,0.])
e3=np.array([0.,0.,1.])


def encode(x):
    return json.dumps(x,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+'\n'


def norm(x):
    return np.sqrt(np.sum(x*x,axis=-1))


def err(x):
    return float(np.max(np.abs(x)))


def angle(x):
    return 2*pi*x-np.sin(2*pi*x)


def quadrature(n):
    s=np.linspace(0,1,n+1)
    x=np.linspace(0,1,2*n+1)
    a=angle(x)
    w=2*pi*(1-np.cos(2*pi*x))/36
    phi=2*pi*np.arange(n)/n
    h=.25
    c=-np.cos(pi*s)
    l=np.sin(pi*s)
    F=np.array([1-l[:,None]**2*(1-np.cos(a)),(c*l)[:,None]*(1-np.cos(a)),
                -l[:,None]*np.sin(a)])
    Fs=pi*np.array([2*(l*c)[:,None]*(1-np.cos(a)),(l*l-c*c)[:,None]*(1-np.cos(a)),
                    c[:,None]*np.sin(a)])
    Fr=np.array([-(l*l)[:,None]*np.sin(a),(l*c)[:,None]*np.sin(a),-l[:,None]*np.cos(a)])*w
    Falpha=np.array([np.zeros_like(F[0]),-F[2],F[1]])
    p=np.sum(Fr**2,axis=0)
    B=np.sqrt(1-4*p)
    us=cumulative_simpson(2*pi*(l*c)[:,None]*w*w/B,x=36*x,axis=1,initial=0)
    ur=(1+B)/2
    line=lambda a: simpson(a,x=36*x,axis=1)
    E=line(p/ur)
    E0=line(1-B)
    I=line(np.sum(Falpha*Fr,axis=0))
    Js=line(us*p/ur-np.sum(Fs*Fr,axis=0))
    C=4*pi*pi*simpson(l*l*c*c,x=s)
    def disk(u):
        return float(2*pi*simpson(u.mean(1),x=s))
    ans=[]
    for k,d,lam in itertools.product([-1,1],[-.23,.23],[0.,-2.,2.]):
        jac=1+c[:,None]*(d+h*np.cos(2*phi))
        sp=-2*h*l[:,None]*np.sin(2*phi)/(pi*jac)
        ap=k+2*lam*np.cos(2*phi)
        H=disk(-pi*l[:,None]*ap/(4*pi))
        angular=disk((Js[:,None]*sp-I[:,None]*ap)*jac)
        ans.append(dict(n=n,k=k,d=d,lam=lam,H=H,i=disk(I[:,None]*jac),
                        j=angular,expected_i=float(C*d),expected_j=float(-C*(k*d+lam*h)),
                        energy=disk(E[:,None]*jac),full=disk(E0[:,None]*jac)))
    return ans


def reflect(total,old):
    return (2*np.sum(total*old,axis=-1)/np.sum(total**2,axis=-1))[:,None]*total-old


def incoming(q):
    n=len(q)-1
    U=np.empty((n+1,n+1,3))
    U[:,0]=q
    U[0,:]=q*[1,-1,-1]
    for j in range(2,2*n+1):
        a=np.arange(max(1,j-n),min(j,n+1))
        b=j-a
        U[a,b]=reflect(U[a-1,b]+U[a,b-1],U[a-1,b-1])
    i=np.arange(n)
    v=U[i+1,i]
    theta=np.arctan2(norm(v[:,1:]),v[:,0])
    f=np.arctan2(v[:,2],v[:,1])
    return np.column_stack((0*f,np.cos(f),np.sin(f)))*theta[:,None],U[-1],err(U[i,i]-e1)


def forward(v):
    n=len(v)
    a=norm(v)
    last=e1*np.cos(a)[:,None]+v*np.sinc(a[:,None]/pi)
    old=np.tile(e1,(n+1,1))
    q=np.empty((n+1,3))
    q[0]=e1
    for j in range(1,n+1):
        q[j]=last[0]
        if j<n:
            old,last=last,reflect(last[1:]+last[:-1],old[1:-1])
    return q


def arcs(q):
    c=np.cross(q[:-1],q[1:])
    a=np.arctan2(norm(c),(q[:-1]*q[1:]).sum(-1))
    return a,np.sum(c/np.sinc(a[:,None]/pi),axis=0)


def prediction(G):
    v=e3.copy()
    for x,y in zip(G[:0:-1],G[-2::-1]):
        v-=(v @ y)/(1+x @ y)*(x+y)
    return float(np.cross(G[0],v)[2])


def ray(n,l):
    theta=angle(np.arange(n+1)/n)
    c=np.sqrt(1-l*l)
    q=np.column_stack((1-l*l*(1-np.cos(theta)),c*l*(1-np.cos(theta)),-l*np.sin(theta)))
    vec,G,diag=incoming(q)
    D=prediction(G)
    step=36/n
    energy=lambda a: float(step*np.sum(1-np.sqrt(1-4*(a/step)**2)))
    base,Ir=arcs(q)
    left,Il=arcs(G)
    total=2*np.cross(e1,vec.sum(0))
    nr=n//4
    bump=np.diff(angle(np.arange(nr+1)/nr))/(2*pi)
    def pert(eps):
        return arcs(forward(np.vstack((vec,eps*bump[:,None]*e3))))[1][2]
    def delta(eps):
        return float((pert(eps)-pert(-eps))/(2*eps))
    return dict(n=n,l=l,D=D,leading=float(pi*l*l),mixed=delta(.005),coarse=delta(.01),
                balance=err(Ir-Il-total),i1=float(Ir[0]),diag=diag,replay=err(forward(vec)-q),
                energy=float(energy(norm(vec))),split=err(energy(base)/2+energy(left)/2-energy(norm(vec))),
                leftmatch=err(left-base),unit=err(norm(G)-1),shift=float(pert(.005)-Ir[2]))


def moving(speed):
    # Physical coordinate u(r) at the cut z=speed*t, partial and full times.
    r=np.linspace(0,36,1025)
    w=2*pi*(1-np.cos(2*pi*r/36))/36
    a=.24
    c=np.sqrt(1-a*a)
    ur=.5*(1+np.sqrt(1-4*(a*w)**2))
    t=cumulative_simpson(ur,x=r,initial=0)/(1-speed)
    K=(1-speed)*a*a*c*(1-np.cos(angle(r/36)))*w/ur
    partial=cumulative_simpson(K,x=t,initial=0)
    return dict(speed=speed,full=float(partial[-1]),part=float(partial[512]),time=float(t[-1]),
                expected=float(2*pi*a*a*c),omitted=float(partial[-1]/(1-speed)))


def compute():
    return dict(signs=quadrature(32)+quadrature(64),
                rays=[ray(n,l) for l in (0.,.06,.12,.24) for n in (64,128,256,512)],
                cut=[moving(v) for v in (-.4,0.,.6)])
