from pathlib import Path
import math as m
import json
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def falling(n,k):
    return m.factorial(n)//m.factorial(n-k) if k<=n else 0

def sample(n):
    v,w=roots_legendre(n)
    # Derivatives of the bump via the Taylor series of its logarithm.
    d=1-v*v
    inv=[1/d,2*v/d**2]
    for j in range(2,5):
        inv.append((2*v*inv[j-1]+inv[j-2])/d)
    g=[np.exp(1-inv[0])]
    c=1/(w @ g[0])
    g[0]*=c
    for j in range(1,5):
        g.append(-sum(k*inv[k]*g[j-k] for k in range(1,j+1))/j)
    g=[a*m.factorial(j) for j,a in enumerate(g)]

    # Basis 1, v, 6 (v^i g)'' (i=0..3).
    def basis(j):
        return np.array([v*0+(j==0),[v,v*0+1,v*0][j]]+
            [6*sum(m.comb(j+2,k)*falling(i,k)*v**(i-k)*g[j+2-k]
                   for k in range(min(i,j+2)+1)) for i in range(4)])
    B,B1,B2=[basis(j) for j in range(3)]
    Gram=(B*(g[0]*w)) @ B.T
    convert=np.eye(6)
    for i in range(4):
        for j in range(4):
            convert[2+i,2+j]=m.comb(3,j)*(-1)**j*falling(3-j,i)*4.**(3-j-i)

    def case(last):
        target=np.array([0,0,10,0,-1,last])
        coef=np.linalg.solve(Gram,np.linalg.solve(convert,target))
        f=g[0]*(coef @ B)
        fp=g[1]*(coef @ B)+g[0]*(coef @ B1)
        fpp=g[2]*(coef @ B)+2*g[1]*(coef @ B1)+g[0]*(coef @ B2)
        moment=convert @ (B @ (w*f))
        def integral(a,k,j):
            if k<j: return 0.
            return falling(k,j)*(w @ (a*(4-v)**(k-j)))
        # Retain ALL terms in (4), before moment simplifications.
        def half(i,j,trans):
            z=0.
            for k in range(4):
                al=[0,0,0,1152][k] if not trans else [0,0,576,0][k]
                be=[0,0,576,0][k] if not trans else [0,288,0,0][k]
                z+=(-al*(integral(fpp,k,i)*integral(g[1]**2,k,j)
                    +2*integral(g[2],k,i)*integral(fp*g[1],k,j))
                    +be*(integral(g[1]*g[0],k,i)*integral(fp,k,j)
                    +integral(g[1],k,i)*integral(fp*g[0],k,j)))/(4**k*m.factorial(k)**2)
            return z
        def deriv(dt,dx,trans=0):
            return sum(m.comb(dt,i)*m.comb(dx,j)*(-1)**j*
                (half(i+j,dt+dx-i-j,trans)+half(dt+dx-i-j,i+j,trans))
                for i in range(dt+1) for j in range(dx+1))
        u,t,tt,xx,yy,txx,tyy=jet=[deriv(0,0),deriv(1,0),deriv(2,0),deriv(0,2),
                                deriv(0,0,1),deriv(1,2),deriv(1,0,1)]
        a,b,h,l=moment[2:]
        expected=[8*a,2*(a+4*b),4*b+8*h,8*h-4*b,4*b,8*l-2*h,4*h]
        energy=t*t/2
        hessian=[t*txx+xx*xx,t*tyy+yy*yy]
        def probe(eta):
            data=[]
            for mask in range(8):
                ab=int((mask&3)==3)
                cc=eta*int(bool(mask&4))
                grad=np.array([-t*ab,0.])
                H=ab*np.diag([tt,xx])+cc*np.array([[1.,-1.],[-1.,1.]])
                data.append(-grad @ H @ grad)
            return dict(values=data,mixed=sum((-1)**(3-i.bit_count())*r for i,r in enumerate(data)))
        return dict(last=last,coeff=coef.tolist(),moments=moment.tolist(),jet=jet,expected=expected,
                    hessian=hessian,energy=energy,rate=t*tt,plus=probe(1),minus=probe(-1))
    return dict(n=n,normalization=c,tests=[case(x) for x in (-1,-.65,1)])

def scales():
    # An admissible local jet with nonzero flux; choose u_tt from the equation.
    v=np.array([.25,.125,-.25,.375])
    r2=1+v[1:] @ v[1:]-v[0]**2
    g=v.copy()
    g[0]*=-1
    H=np.diag([0.,.5,.25,-.25])
    H[0,0]=(np.trace(H)-g @ H @ g/r2)/(1+v[0]**2/r2)
    result=[]
    for a in [.25,1.,4.]:
        u=a*(v/a)
        M=a*(H/a**2)
        r=m.sqrt(1+u[1:] @ u[1:]-u[0]**2)
        e=(1+u[1:] @ u[1:])/r-1
        S=-u[0]*u[1:]/r
        q=u[0]/r
        result.append(dict(scale=a,price=e*a**3,flux=S.tolist(),box=2*M[0,0]-np.trace(M),
                          rhs=-g @ M @ g/r**2,read=q*m.sqrt((1+u[1:] @ u[1:])/(1+q*q))))
    return result

def compute():
    return dict(rows=[sample(n) for n in (256,512,1024)],scales=scales())
