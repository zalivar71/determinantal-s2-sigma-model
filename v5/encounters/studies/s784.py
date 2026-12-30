from pathlib import Path
from itertools import combinations
import json
import math
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def word(n,S):
    return tuple(1 if i in S else -1 for i in range(n))

def mirror(s):
    return tuple(-a for a in s)

def test(s,reflect):
    n=len(s)
    orbit=[tuple(s[(c+h*j)%n] for j in range(n))
           for c in range(n) for h in ([1,-1] if reflect else [1])]
    return min(sum(a==b for a,b in zip(s,t)) for t in orbit)

def brute(s,reflect):
    n=len(s)
    z=np.exp(2j*np.pi*np.arange(n)/n)
    A=z[np.array(s)>0]
    B=z[np.array(s)<0]
    return any(np.max(np.min(abs((v/u[0])*u[:,None]-B[None,:]),axis=1))<1e-10
               for v in B for u in ([A,A.conj()] if reflect else [A]))

def pairs(s):
    n=len(s)
    return [[sum(s[i]==a and s[(i+k)%n]==b for i in range(n)) for a in [-1,1]
            for b in [-1,1]] for k in range(n)]

def triple(s,l=1):
    z=np.exp(2j*np.pi*l*np.arange(len(s))/len(s))
    c=(s @ z).conjugate()**2*(s @ (z*z))
    return [float(c.real),float(c.imag)]

def survey(n):
    cnt=cyc=dih=bad=lost=0
    for A in combinations(range(n),n//2):
        s=word(n,A)
        cnt+=1
        cyc+=int(test(s,False)>0)
        dih+=int(test(s,True)>0)
        bad+=int(any((test(s,h)==0)!=brute(s,h) for h in (True,False)))
        lost+=int(pairs(s)!=pairs(mirror(s)))
    return [n,cnt,cyc,dih,bad,lost]

def slope(n):
    x,w=roots_legendre(n)
    r=(1+x)/2
    w=w*2*math.pi*r*r
    l=.7*np.exp(-r*r/(1-r*r))
    k=-2*r*l/(1-r*r)**2
    a=.6
    m=a/math.sqrt(1-a*a)
    kap=.8
    K=math.sqrt(1+kap**2)
    H=np.sqrt(1+m*m+k*k)
    target=4*kap*m*(w @ (k*k/H**2))/3
    slopes=[]
    start=[]
    eta=np.diag([-1.,1.,1.,1.])
    N,E,W=np.eye(3)
    for sign in [1,-1]:
        C=-N+sign*kap*E
        T=-np.cos(K*l)[:,None]*W+np.sin(K*l)[:,None]/K*C
        G=N-np.sin(K*l)[:,None]/K*W+(1-np.cos(K*l))[:,None]/(K*K)*C
        B=np.cross(G,T)
        Y=T*k[:,None]
        V=m*B/H[:,None]
        # Along s, derivative of B from the explicit vectors.
        dT=K*np.sin(K*l)[:,None]*W+np.cos(K*l)[:,None]*C
        dB=np.cross(G,dT)
        dV=dB*(m*k/H)[:,None]
        # V_r also has a term parallel to B. It drops out of Y dot V_r.
        J=np.stack([V,Y,0*V,0*V],axis=1)
        g=eta+J @ J.transpose(0,2,1)
        def mech(g):
            return eta-np.sqrt(-np.linalg.det(g))[:,None,None]*np.linalg.inv(g)
        start.append(mech(g))
        z=1e-18
        dg=np.zeros_like(g)
        dg[:,1,1]=2*np.sum(Y*dV,axis=1)
        dg[:,0,0]=-dg[:,1,1]/H**2
        tr=np.trace(mech(g+1j*z*dg)[:,1:,1:],axis1=1,axis2=2)
        slopes.append(float(w @ tr.imag/(3*z)))
    return dict(n=n,expected=float(target),measured=slopes,stress=float(np.max(abs(start[0]-start[1]))))

def spatial(s,contrast=True,flip=False):
    n=len(s)
    R=3.
    a=.427
    t=np.arange(n)*2*math.pi/n+a
    centers=R*np.column_stack([np.cos(t),np.sin(t),t*0])
    u,wu=roots_legendre(12)
    ph=np.arange(40)*2*math.pi/40
    u,ph=[x.ravel() for x in np.meshgrid(u,ph,indexing='ij')]
    shell=np.column_stack([np.sqrt(1-u*u)*np.cos(ph),np.sqrt(1-u*u)*np.sin(ph),u])
    radial,wr=roots_legendre(5)
    radial=(radial+1)/2
    ww=(wr*1.5*radial**2)[:,None]*np.repeat(wu/80,40)[None,:]
    radii=.28+(.08 if contrast else 0)*np.array(s)
    points=centers[:,None,None,:]+radii[:,None,None,None]*radial[None,:,None,None]*shell[None,None,:,:]
    Q=np.array([[1.,2.,2.],[2.,1.,-2.],[-2.,2.,-1.]])/3
    x=points.reshape((-1,3)) @ Q+np.array([.37,-1.7,.26])
    weight=np.tile(ww.ravel(),n)
    x=x-weight @ x/weight.sum()
    ev,V=np.linalg.eigh((x.T*weight) @ x)
    radius=np.sqrt(2*(ev[1]-ev[0])/weight.sum())
    z=x @ V[:,2]+1j*(x @ V[:,1])
    if flip:
        z=z.conj()
    r2=(x*x).sum(1)
    unit=np.exp(1j*np.angle(weight @ ((z/radius)**n))/n)
    modes=np.array([(weight*r2) @ ((z/(radius*unit))**l)/(1+2*l/3) for l in range(1,n)])
    read=np.fft.fft(np.r_[0.,modes])/n
    value=modes[0].conjugate()**2*modes[1]
    delta=.6*((.36**2-.20**2)/2) if contrast else 0.
    err=min(float(np.max(abs(read-delta*np.roll(order,k)))) for order in [s,s[::-1]] for k in range(n))
    return dict(n=n,contrast=contrast,flip=flip,delta=delta,radius=float(radius),
                err=err,cubic=[float(value.real),float(value.imag)])

def compute():
    s=word(6,{0,1,3})
    t=word(8,{0,1,2,5})
    return dict(counts=[survey(n) for n in (2,4,6,8)],
                examples=[triple(s),triple(t),triple(t+t),triple(t+t,2)],
                repeated=test(t+t,True),slopes=[slope(n) for n in (48,96,192)],
                spatial=[spatial(s),spatial(s,flip=True),spatial(t),spatial(t,flip=True),
                         spatial(mirror(t)),spatial(t,False),spatial(t+t)])
