from pathlib import Path
import math as m
import json
import numpy as np
from functools import lru_cache

p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

@lru_cache(maxsize=1)
def nodes():
    t,w=np.polynomial.legendre.leggauss(56)
    return (1+t)/(1-t),8*m.pi*w/(1-t)**2

def sums(e,c,d):
    # x=r^2. Integrate the azimuth exactly in the basis (zeta^3,zeta).
    x,wt=nodes()
    g=np.zeros(3)
    for i in range(24):
        u=2*m.pi*i/24
        z=complex(m.cos(u),m.sin(u))
        b=e*(z+c*z*z)
        db=e*1j*(z+2*c*z*z)
        a=e*d*z.real
        da=-e*d*z.imag
        w=4-4*a
        h=1+x**3+abs(b)**2*x
        t=m.exp(2*a)*wt/(h*h-4*abs(b)**2*x**4)**1.5
        G=np.array([[sum(t*x**3*h),2*b.conjugate()*sum(t*x**4)],
                    [2*b*sum(t*x**4),sum(t*x*h)]])
        V=np.array([-3*da-1j*w,(da+1j*w)*b-db])
        g+=np.real(V.conj() @ G @ np.array([V,[-1j,1j*b],[3j,-1j*b]]).T)/24
    return g

def root(e):
    def residual(y):
        p,q,j=sums(e,*y)
        return np.array([p-4*q,-j-3*q])/e**2
    y=np.sqrt([.5,2/21])
    for _ in range(5):
        f=residual(y)
        if max(abs(f))<1e-9:
            break
        D=np.array([(residual(y+h)-residual(y-h))/(2e-5) for h in np.eye(2)*1e-5]).T
        y-=np.linalg.solve(D,f)
    I=sums(0,0,0)[1]/4
    g=sums(e,*y)
    scale=m.sqrt(4*I/g[1])
    return [*y,scale,*(g*scale**2)]

def compute_data():
    x,w=nodes()
    coeff=[]
    for j in (1,2,3):
        q=w*x**(3-j)/(1+x**3)**2
        coeff+=[sum(q),sum(q*(x**3-1)/(x**3+1))/sum(q)]
    h0=[min((h-.4*j)*(h-2*(j-1)/3) for h in range(-3,4)
            if (j,h)!=(1,0)) for j in (1,2,3)]
    def test(e):
        p,q,j=(sums(e,.6,.4)+sums(-e,.6,.4))/2
        return [(p-4*q)/e**2,(-j-3*q)/e**2]
    a=np.exp(2j*m.pi*np.arange(12)/12)
    Z=a+.25
    dZ=1j*a
    return dict(metric=coeff,weight=h0,third=[9*np.mean(abs(dZ)**2),
                3*np.mean((Z.conj()*dZ).imag),min(abs(Z)),max(abs(Z))],
                leading=((4*np.array(test(.003))-np.array(test(.006)))/3).tolist(),
                branch=root(.03),closer=root(.015))

replay_data = compute_data
