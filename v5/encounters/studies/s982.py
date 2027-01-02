from pathlib import Path
import math as m
import json
import numpy as np
from scipy.integrate import solve_ivp,cumulative_simpson,quad,simpson

p=Path(__file__).resolve().parents[1]
alpha=1.07
X=4*m.pi


def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'


def gate(t):
    if t<=0: return 0.
    if t>=1: return 1.
    v=m.exp(-abs(1/t-1/(1-t)))
    return v/(1+v) if t<.5 else 1/(1+v)


def preparation():
    mu=.4
    d=.5
    i,j=[quad(lambda t:gate(t)**k,0,1,epsabs=1.e-13,epsrel=1.e-13)[0] for k in (1,2)]
    D=2*m.pi/mu+2*d*i
    S=D-2*d
    E=mu**2*(D-2*d*j)
    # Each half has smooth edge transitions of one tenth of the half.
    b=m.sqrt(E/(S*(.8+.2*j)))
    length=S*b*(.8+.2*i)/2
    flat=X/mu-2*d*i
    return [D,b,length,2*mu**2*d*j+b*b*S*(.8+.2*j)-mu**2*D,
            2*mu*d*i-mu*D,flat,(flat-D)*(1+mu**2)/2]


def mechanics():
    err=[]
    for f,g,c in [(.37,.21,.6),(.2,.8,-.4),(.45,.3,1.)]:
        P,Q=f*f,g*g
        J=np.array([[1+P,1+Q],[P-1,1-Q]])/2
        fields=np.array([[f,g*c],[0.,g*m.sqrt(1-c*c)]]) @ np.linalg.inv(J)
        t,z=fields.T
        M=np.eye(2)+np.outer(z,z)-np.outer(t,t)
        d=m.sqrt(np.linalg.det(M))
        mom=d*np.linalg.solve(M,t)
        A=P*(1+Q)/(1-P*Q)
        B=Q*(1+P)/(1-P*Q)
        U=(1-Q)/(1+Q)
        V=-(1-P)/(1+P)
        err.extend([abs(d+t @ mom-1-A-B),abs(-mom @ z-U*A-V*B)])
    mu=.4
    rate=np.linalg.solve(np.array([[1+mu**2,mu**2-1],[1+mu**2,1-mu**2]])/2,[mu,mu])
    return list(map(float,[max(err),*rate]))


def rect(x,l,n=192):
    # Independent evolution: theta_x = -integral_0^y sin(theta).
    def rhs(t,u):
        return -cumulative_simpson(np.sin(u),dx=l/n,initial=0.)
    sol=solve_ivp(rhs,(0,x),np.full(n+1,alpha),method='DOP853',
                  rtol=2.e-12,atol=2.e-13)
    if not sol.success: raise ValueError('rectangle')
    return sol.y[:,-1]


def radial(x,l):
    # u, u', integral of r(1-cos u)/2, integral of u'^2/r
    def rhs(r,y):
        u,v=y[:2]
        return v, -m.sin(u)-v/r, r*(1-m.cos(u))/2, v*v/r
    r0=1.e-7
    init=[alpha-m.sin(alpha)*r0*r0/4,-m.sin(alpha)*r0/2,0.,0.]
    R=2*m.sqrt(x*l)
    sol=solve_ivp(rhs,(r0,R),init,rtol=3.e-12,atol=2.e-13,
                  dense_output=True,method='DOP853')
    if not sol.success: raise ValueError('radial')
    u,v,D,b=sol.y[:,-1]
    E=v*v/2+1-m.cos(u)
    return sol.sol,[float(z) for z in [D/x,b,E,abs(D/x-l*E),
                                       abs(b-(1-m.cos(alpha)-E))]]


def invert(x,l):
    # Reconstruct the two rows from the separated tangent angles on half the arc.
    n=1024
    h=l/(2*n)
    u=rect(x,l/2,n)
    k=np.gradient(u,h,edge_order=2)
    d=u-u[0]
    rows=[]
    rhs=[]
    for end in (n//2,n):
        def integral(a):
            return simpson(a[:end+1],dx=h)
        L=h*end
        rows.append([integral(np.cos(d)-1)/L,-integral(np.sin(d))/L])
        rhs.append(integral(k*k)/2)
    v=np.linalg.solve(rows,rhs)
    return list(map(float,[*v,np.linalg.norm(v),np.linalg.svd(rows,compute_uv=False)[-1]]))


def compute_data():
    prep=preparation()
    l=prep[2]
    # Passages with input B on the same great circle.
    out=dict(preparation=prep,mechanics=mechanics(),forward=invert(X,l),backward=invert(-X,l))
    for n in [1,4,16,64]:
        fn,row=radial(n*X,l)
        out['pass'+str(n)]=row
        if n==1:
            sample=m.sqrt(X*l)*2*np.sqrt(np.arange(193)/192)
            pred=fn(np.maximum(1.e-7,sample))[0]
            direct=rect(X,l)
            small=rect(X,.002,32)
            dx=.002/32
            k=(-25*small[0]+48*small[1]-36*small[2]+16*small[3]-3*small[4])/(12*dx)
            j=(35*small[0]-104*small[1]+114*small[2]-56*small[3]+11*small[4])/(12*dx*dx)
            out['reconstruction']=list(map(float,[k,j,m.hypot(k,2*j/k)]))
            out['rectangle']=[float(np.max(abs(direct-pred)))]
            # negative dose through the same independent equation
            old=alpha
            neg=rect(-X,l)
            back=solve_ivp(lambda t,u:-cumulative_simpson(np.sin(u),dx=l/192,initial=0.),
                           (0,-X),direct,method='DOP853',rtol=2.e-12,atol=2.e-13)
            if not back.success: raise ValueError('reverse')
            out['reverse']=list(map(float,[neg[-1],np.max(abs(direct-old)),
                                            np.max(abs(back.y[:,-1]-old))]))
    return out

replay_data = compute_data
