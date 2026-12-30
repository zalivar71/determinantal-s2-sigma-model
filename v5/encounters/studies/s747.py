from pathlib import Path
import math
import json
import numpy as np
from scipy.integrate import cumulative_simpson,simpson
p=Path(__file__).resolve().parents[1]
def encode(x): return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'
b=2*math.pi
M=4*b
rho=.75
c=math.pi*b**3/math.sqrt(2.)

def cum(z,h):
    q=np.zeros_like(z)
    q[...,1:]=np.cumsum((z[...,1:]+z[...,:-1])*(h/2),axis=-1)
    if z.ndim==2:
        q[1:,:]+=np.cumsum(q[:-1,-1])[:,None]
    return q

def total(z,h):
    return (simpson(z.real,dx=h)+1j*simpson(z.imag,dx=h)).sum()

def step(x,h,fn,L,C,R):
    k1=fn(x,L)
    k2=fn(x+k1*h/2,C)
    k3=fn(x+k2*h/2,C)
    k4=fn(x+k3*h,R)
    return x+h*(k1+2*k2+2*k3+k4)/6

def right(n,d,dirs):
    r=math.sqrt(1-d*d)
    w=np.exp(3j*math.pi/4)
    z=w*np.array(dirs)[:,None]*np.ones((4,2*n+1))
    v=d*np.exp(1j*r*np.linspace(0,b,2*n+1))
    def fun(t,V): return (cum(z*np.exp(1j*t),b/(2*n)).conj()*V).imag
    phi=np.zeros_like(z.real)
    for i in range(0,2*n,2):
        phi=step(phi,b/n,fun,*v[i:i+3])
    return np.exp(-1j*r*b)*z*np.exp(1j*phi)

def front(n,Z):
    # Propagate the tangent angle of C on a small finite interval through W and D'.
    p=np.zeros(9)
    h=1e-5
    def fun(t,V): return (cum(np.exp(1j*t),h).conj()*V).imag
    W=math.sqrt(1-rho*rho)*np.exp(1j*(rho*np.linspace(0,b,2*n+1)-3*math.pi/4))
    def propagate(t,z):
        for i in range(0,2*n,2): t=step(t,b/n,fun,*z[i:i+3])
        return t
    def derivatives(x):
        return [(-3*x[0]+4*x[1]-x[2])/(2*h),(2*x[0]-5*x[1]+4*x[2]-x[3])/h**2]
    p=propagate(p,W)
    before=derivatives(p)
    for row in Z:
        p=propagate(p,np.exp(1j*rho*b)*row)
    return dict(first=before,final=derivatives(p),angle_at_end=p[-1])

def sample(d,n,dirs,mode):
    Z=right(n,d,dirs)
    A=total(Z,b/(2*n))
    z0=right(n,0,dirs)
    A0=total(z0,b/(2*n))
    K=np.exp(-1j*rho*b)
    beta=-np.angle(A)
    return dict(d=d,n=n,mode=mode,a=[A.real,A.imag],magnitude=abs(A),
                project=(K.conjugate()*A).imag,without_W=A.imag,
                without_V=(K.conjugate()*A0).imag,
                tuned=(K.conjugate()*A*np.exp(1j*beta)).imag,
                tuned_no_W=(A*np.exp(1j*beta)).imag,
                blind=(K.conjugate()*A*np.exp(1j*(beta+math.pi/2))).imag,
                direct=front(n,Z),delay_angle=-rho*b+b)

def bounds(d):
    r=math.sqrt(1-d*d)
    E=d*2*abs(math.sin(math.pi*d*d/(1+r)))/r
    S=d*d*(b*r-math.sin(b*r))/(2*r*r)
    m=b*d*M
    err=M*(M*E+.5*M*M*E**2+1.5*m**3+.5*(M*E+m*m)**2)
    leading=S*b**3/math.sqrt(2.)
    phase=b*d*d/(1+r)
    err+=abs(leading-c*d*d)+phase*leading
    return dict(d=d,error=err,ratio=err/(c*d*d),
                G=c*d*d/8*3/(1+1.5*(M+b*math.sqrt(1-rho*rho))**2))

def compute():
    dirs=[1,1j,-1,-1j]
    result=[sample(d,n,dirs,'square') for d in (.004,.002,.001) for n in (64,128,256)]
    result+=[sample(.002,256,[1,-1,1j,-1j],'return'),
             sample(.002,256,[-v for v in dirs],'opposite')]
    return dict(rows=result,bounds=bounds(1.e-7),speed=16*math.pi/1024,
                cut=[1.4-(12-5),2.6+(12-5)],writer=6+5-.5-.01)
