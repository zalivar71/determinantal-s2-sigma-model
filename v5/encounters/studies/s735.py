from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
p=Path(__file__).resolve().parents[1]
A=v=.5
eta=.01
lam=5.
k=v/2
star=np.hypot(A,v)
e0=np.sqrt((1+A*A)/(1-v*v))-1
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def sample(n):
    nodes,weights=roots_legendre(n)
    def grid(a,b):
        return (a+b)/2+(b-a)*nodes/2,weights*((b-a)/2)
    def lens(z):
        z=np.clip(z,0.,1.)
        return (2/np.pi)*(np.arccos(z)-z*np.sqrt(1-z*z))
    def chord(z):
        # 4 times integral from z to 1 of sqrt(1-x^2), x=1-(1-z)t^2
        t,w=grid(0.,1.)
        q=1-np.clip(z,0.,1.)[:,None]
        return 8/np.pi*((q*t*t*np.sqrt(q*(2-q*t*t))) @ w)
    def step(t):
        t=np.clip(t,0.,1.)
        f=np.exp(-1/np.maximum(t,1e-10))
        g=np.exp(-1/np.maximum(1-t,1e-10))
        return f/(f+g)
    def point(s,match):
        x=np.cos(s)
        y=np.sin(s)*x
        mag=np.hypot(4*x**3-2*x,2*y)
        z=step(4*x-1) if match else 0.
        G=star*z+(1-z)*eta*mag
        h=(1+G*G)*np.sqrt((1+A*A)/(1+G*G-v*v))
        dsG=v*abs(h-1-G*G)/((h-1)*(1+G*G))
        return G,h,dsG
    def arc(match):
        cut=[0.,np.pi/3,np.arccos(.25),np.pi/2]
        if match:
            def at(s,colour):
                G,h,d=point(s,True)
                return d-(k if colour else lam*G)
            cut+= [brentq(at,cut[1],cut[2],args=(q,)) for q in (True,False)]
        cut.sort()
        s,w=np.concatenate([np.array(grid(a,b)) for a,b in zip(cut,cut[1:])],axis=1)
        G,h,d=point(s,match)
        c=np.cos(s)
        w=w*2*np.hypot(np.sin(s),np.cos(2*s))
        # Recover canonical data in the spatial axes x,y,z
        grad=np.stack([4*c**3-2*c,2*c*np.sin(s),np.zeros_like(s)],axis=1)
        unit=grad/np.linalg.norm(grad,axis=1)[:,None]
        B=np.zeros((len(s),2,3))
        B[:,0,2]=A
        B[:,1,:]=G[:,None]*unit
        V=np.array([0.,-v])
        mat=np.eye(2)+B @ B.transpose(0,2,1)-np.outer(V,V)
        det=np.sqrt(np.linalg.det(mat))
        pi=(np.linalg.inv(mat) @ V)*det[:,None]
        hh=det+pi @ V
        speed=-np.einsum('nji,nj->ni',B,pi)/(hh-1)[:,None]
        normal=(unit*speed).sum(axis=1)
        diff=np.abs(v/G-normal)
        canonical=max(np.max(abs(hh-h)),np.max(abs(diff-d/G)),np.max(abs(diff*G-d)))
        z=d/(lam*G)
        q=d/k
        err=max(np.max(abs(chord(z)-lens(z))),np.max(abs(chord(q)-lens(q))))
        e=w*(h-1)
        agreed=e[(s<np.pi/3)&match].sum()
        return dict(E=e.sum(),transfer=e @ lens(z),thin=agreed,
                    floor=agreed*(1-2*(1+v/star)/lam)**2,
                    colour=(e/(A*G)) @ lens(q),canonical=canonical,lens=err,
                    speed=abs(normal).max(),maxG=G.max())
    # One quadrant of the saddle. The second coordinate of the colour disk
    # determines the product. Integrate dx/dX over logarithmic |l|.
    def volume(t,sign):
        th,wt=grid(-np.pi/2,np.pi/2)
        wt=2*k*k*wt*np.cos(th)**2
        prod=(v+k*np.sin(th))*t/eta
        bound=.1
        length=np.log(bound**2/prod)
        u,wu=grid(0.,1.)
        l=bound*np.exp(-length[:,None]*u)
        m=sign*prod[:,None]/l
        X=(m-l)/2
        x2=2*X**2/(1+np.sqrt(1-4*X**2))
        jac=np.sqrt(1-x2)/(1-2*x2)
        return e0/(2*A*eta)*((wt*length) @ (jac @ wu))
    small=arc(False)
    tuned=arc(True)
    rows=[]
    for name,left,right in [('left',tuned,small),('right',small,tuned),
                             ('none',small,small),('both',tuned,tuned)]:
        rows.append(dict(name=name,left=left['transfer'],right=right['transfer'],
                         other=left['E']+right['E']-left['transfer']-right['transfer']))
    logs=[]
    for sign in (-1,1):
        times=[1e-7,1e-9,1e-11]
        vals=[volume(t,sign) for t in times]
        slopes=np.diff(vals)/np.log(100.)
        logs.append(dict(sign=sign,times=times,scaled=vals,slopes=slopes.tolist()))
    return dict(n=n,small=small,tuned=tuned,rows=rows,logs=logs,C0=np.pi*k*k*e0/(2*A*eta))

def compute():
    return [sample(n) for n in (40,72,112)]
