from pathlib import Path
import math
import json
import numpy as np
from scipy.integrate import cumulative_simpson,simpson
p=Path(__file__).resolve().parents[1]
def encode(x): return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'
b=2*math.pi
c=math.pi*b**3/math.sqrt(2.)

def cum(z,h,precise=False):
    if precise:
        q=cumulative_simpson(z.real,dx=h,initial=0)+1j*cumulative_simpson(z.imag,dx=h,initial=0)
    else:
        q=np.zeros_like(z)
        q[...,1:]=np.cumsum((z[...,1:]+z[...,:-1])*(h/2),axis=-1)
    q[1:,:]+=np.cumsum(q[:-1,-1])[:,None]
    return q

def total(z,h):
    return (simpson(z.real,dx=h)+1j*simpson(z.imag,dx=h)).sum()

def area(z,h):
    return total(cum(z,h,True).conj()*z,h).imag/2

def pass_wave(z,w,h):
    # z and w in the common starting frame, output along z in frame carried along w
    def fun(t,V): return (cum(z*np.exp(1j*t),h).conj()*V).imag
    t=np.zeros_like(z.real)
    for row in w:
        for i in range(0,len(row)-1,2):
            k1=fun(t,row[i])
            k2=fun(t+h*k1,row[i+1])
            k3=fun(t+h*k2,row[i+1])
            k4=fun(t+2*h*k3,row[i+2])
            t+=h*(k1+2*k2+2*k3+k4)/3
    return z*np.exp(1j*t),t[-1,-1]

def right(n,d,mode):
    h=b/(2*n)
    a=np.linspace(0,b,2*n+1)
    r=math.sqrt(1-d*d)
    v=d*np.exp(1j*r*a)[None,:]
    dirs=np.array([1,1j,-1,-1j])
    if mode=='reverse': dirs=-dirs
    if mode=='pairs': dirs=dirs[[0,2,1,3]]
    if mode=='noD': dirs=dirs[:0]
    z=np.exp(3j*math.pi/4)*dirs[:,None]*np.ones((len(dirs),len(a)))
    if len(dirs)==0: return z,v,1+0j
    Z,th=pass_wave(z,v,h)
    V,ph=pass_wave(v,z,h)
    K=np.exp(-1j*r*b)
    # relative frame via the two integration orders
    return K*Z,V,np.exp(-1j*th)/K

def jet(z,h,state):
    # Integrate k' along each front by panel increments through z.
    # Quadratic interpolation within a panel gives exact weights for integral y dx.
    out=[]
    for j,(k,g) in enumerate(state):
        w=z/(1j**j)
        f=w[:,:-1:2]
        m=w[:,1::2]
        l=w[:,2::2]
        poly=[f,4*m-3*f-l,2*f-4*m+2*l]
        inc=(2*h/6)*(f+4*m+l)
        ky=np.concatenate(([k],k+np.cumsum(inc.imag.ravel()[:-1]))) if inc.size else np.array([])
        internal=sum((2*h)**2*np.sum(y.imag*x.real)/((i+1)*(i+j2+2))
                     for i,y in enumerate(poly) for j2,x in enumerate(poly))
        out.append([k+inc.imag.sum(),g-(np.dot(ky,inc.real.ravel())+internal)])
    return np.array(out)

def pair(y):return [float(y.real),float(y.imag)]

def sample(n,d,r,mode,side):
    h=b/(2*n)
    a=np.linspace(0,b,2*n+1)
    D,V,frame=side
    w=math.sqrt(1-.75**2)*np.exp(1j*(.75*a-3*math.pi/4))[None,:]
    K=1j
    if mode=='noW': w=w[:0]; K=1
    z=r*np.exp(1j*math.sqrt(1-r*r)*a)
    C=np.stack([z,z[::-1]*(-1 if mode=='trace' else 1)])
    C1,_=pass_wave(C,w,h)
    C2,_=pass_wave(K*C1,D,h)
    S=area(C2,h)
    A=total(D,h)
    ini=jet(V,h,np.zeros((2,2)))
    def measure(f):
        out=jet(f*C2,h,ini)
        dk,dg=(out-ini).T
        naive=dg.sum()/2
        rec=naive+(ini[1,0]*dk[0]-ini[0,0]*dk[1])/2
        return float(rec),float(naive),out.tolist()
    rec,naive,out=measure(frame)
    return dict(n=n,d=d,r=r,mode=mode,a=pair(A),k=(np.conj(K)*A).imag,
                early=area(C1,h),start=area(C,h),area=S,ratio=S/(b*r**3),
                prior=ini.tolist(),after=out,read=rec,naive=naive,
                rotated=measure(frame*np.exp(.73j))[0],frame=pair(frame),
                bypass=area(V,h))

def bound():
    # Crude proof-sized example, using 747 (4), upper for |J+4pi r^3| via sup norms.
    d=1e-7
    r=1e-23
    M=4*b
    rho=math.sqrt(1-d*d)
    e=d*b*d*d/(1+rho)/rho
    m=b*d*M
    leading=c*d*d
    right=M*(M*e+.5*M*M*e**2+1.5*m**3+.5*(M*e+m*m)**2)
    right+=leading*(2*b*d*d+10*d*d)
    length=2*b*r
    L=M+b
    ac=2*b*r**3*2
    j=3*length**3*b*r*r
    err=2*length**4*L**2+.5*ac*length**2*L+.5*ac**3*L+.5*j*L
    return dict(d=d,r=r,first=right/leading,second=err/(b*r**3*leading))

def compute():
    d=.004
    rows=[]
    for n in (48,96,192):
        side=right(n,d,'all')
        for r in (.0002,.0001,.00005,.000025):
            rows.append(sample(n,d,r,'all',side))
    for mode in ('noW','trace','reverse','pairs','noV','noD'):
        u=0 if mode=='noV' else d
        data=side if mode in ('noW','trace') else right(n,u,mode)
        rows.append(sample(n,u,.00005,mode,data))
    return dict(rows=rows,proof=bound(),cone=[5.4-6,6.6+6],speed=16*math.pi/1024.)
