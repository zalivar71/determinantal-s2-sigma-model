import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

root=Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'


def bump(z):
    h=np.maximum(1-4*z*z,1.e-30)
    f=np.exp(4-4/h)
    l=-32*z/h**2
    return np.array([f,l*f,(l*l-32/h**2-512*z*z/h**3)*f])


def Q(f,g,r):
    # Differentiate (f(t-r)+g(t+r))/r before contracting in t,r.
    y=(f[0]+g[0])/r
    a=(f[1]+g[1])/r
    b=(g[1]-f[1]-y)/r
    aa=(f[2]+g[2])/r
    ab=(g[2]-f[2]-a)/r
    bb=aa-2*b/r
    return -r*(a*a*aa-2*a*b*ab+b*b*bb)


def form(f,r):
    return (f[1]**2-2*f[0]**2/r**2)/r**4


import math

centers=np.array([1.05,1.50,2.1,2.8,6.1,7.1])
outward=np.array([True,True,False,False,True,False])
pairs=[(0,2),(0,3),(1,2),(1,3),(4,5),(0,5),(1,5)]
bits=(np.arange(64)[:,None]>>np.arange(6))&1


def pair(i,j,z,w):
    # Evaluate from the late disjoint bands propagated freely to t*=1.25.
    y=centers[i]+1.25+.2*z
    x=centers[j]-1.25+.2*z
    u=1.25-y[:,None]
    v=1.25+x[None,:]
    r=(v-u)/2
    scale=np.array([1.,5.,25.])[:,None,None]
    f=scale*bump((u+centers[i])/.2)
    g=scale*bump((v-centers[j])/.2)
    area=.04*w[:,None]*w[None,:]
    direct=.25*np.sum(area*(Q(f,g,r)-Q(f,0*g,r)-Q(0*f,g,r)))
    kernel=-.5*np.sum(area*(g[0]*form(f,r)+f[0]*form(g,r)))
    return float(direct),float(kernel)


def individual(i,u,v,z,w):
    # Integral of the single cubic source from t=0 to the chosen cut.
    s=centers[i]+.2*z
    f,p,l=bump(z)*np.array([1.,5.,25.])[:,None]
    abc=np.array([-f*f*l-4*f*p*p,6*f*f*p,-2*f**3])
    orders=np.array([4.,5.,6.])[:,None]
    sign=1 if outward[i] else -1
    r=(s+(v if outward[i] else -u))/2
    if not (min(sign*(r-s))>0.): raise ValueError("solver condition")
    h=sign*2*(s**(1-orders)-r**(1-orders))/(orders-1)
    h1=r**(-orders)
    h2=-.5*sign*orders*h1/r
    return np.array([.05*np.sum(w*abc*b) for b in (h,h1,h2)])


def sample(u,v,z,w,K,ids,alter=1.):
    r=(v-u)/2
    f=np.zeros((3,64))
    g=np.zeros((3,64))
    for i in ids:
        a=individual(i,u,v,z,w)
        dest=g if outward[i] else f
        dest+=a[:,None]*bits[:,i]
    for k,(i,j) in enumerate(pairs):
        if i in ids and j in ids:
            g[0]+=K[k]*(alter if k>=5 else 1.)*bits[:,i]*bits[:,j]
    W=f[0]+g[0]
    time=(f[1]+g[1])/r
    radial=(g[1]-f[1]-W/r)/r
    energy=.5*(time*time+radial*radial)
    return W,energy,Q(f,g,r)


def diff(a,mask):
    return math.fsum(x*(-1)**(mask.bit_count()-i.bit_count()) for i,x in enumerate(a)
                     if (i & mask)==i)


def test(n):
    z,w=roots_legendre(n)
    z,w=z/2,w/2
    K,exact=map(np.array,zip(*(pair(i,j,z,w) for i,j in pairs)))
    P=exact[0]*exact[3]+exact[1]*exact[2]
    _,left,_=sample(-.75,3.25,z,w,K,range(4))
    right,_,_=sample(-5.35,7.85,z,w,K,[4,5])
    m=2**4*diff(left,15)
    s=diff(right,48)
    grid,qw=roots_legendre(24)
    rows=[]
    for u in (-.85,-.75,-.65):
        r0,r1=(8-u)/2,(10-u)/2
        scale=-(6/5)*(r0**-5-r1**-5)
        expected=scale*P*exact[4]
        measure=scale*m*s
        _,energy,_=sample(u,8.,z,w,K,range(6))
        four=r0**4*diff(energy,53)
        predictions=[]
        for alt in (1.,-7.):
            a=np.array([sample(u,9+t,z,w,K,range(6),alt)[2]/4 for t in grid])
            vec=qw @ a
            predictions.append(dict(contrast=diff(vec,63),values=vec.tolist()))
        rows.append(dict(u=u,four=four,pred=measure,analytic=expected,blocks=predictions))
    L=exact[:4].reshape(2,2)/(-2)
    equal=[]
    for x in (.5,.25):
        t=np.array([x,1-x])/L.sum(axis=0)
        beta=2*t/(np.sqrt(1+4*t)+1)
        M=-L*beta*(1+beta)
        equal.append([x,*beta,float(M.sum()),float(M[0,0]*M[1,1]+M[0,1]*M[1,0])])
    return dict(n=n,direct=K.tolist(),kernel=exact.tolist(),M=[m,s],equal=equal,
                early=[left[:16].tolist(),right[::16].tolist()],rays=rows)


def compute():
    return [test(n) for n in (96,160)]
