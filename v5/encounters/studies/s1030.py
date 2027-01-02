from pathlib import Path
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def shape(i,x,k):
    b=abs(x)
    f=np.zeros_like(x)
    d=np.zeros_like(x)
    if i:
        m=b<1
        a=1/(1-x[m]**2)
        f[m]=np.exp(1-a)
        d[m]=-2*x[m]*a*a*f[m]
    else:
        f[b<=1.5]=1.
        m=(b>1.5)&(b<2)
        z=2*(b[m]-1.5)
        # The decreasing flat step exp(-1/(1-z))/(exp(-1/z)+exp(-1/(1-z))).
        a=np.exp(-1/z)
        c=np.exp(-1/(1-z))
        f[m]=c/(a+c)
        d[m]=-2*np.sign(x[m])*a*c*(z**-2+(1-z)**-2)/(a+c)**2
        d=d*(2+k*x)+k*f
        f=f*(2+k*x)
    return f,d

D=160.
def full(n,shift):
    z,w=leggauss(n)
    k=1.
    layers=[(i,-4.+(shift if i==1 else 0)-11*t*b,1-2*b,i+1)
            for i,t in ((-1,1),(0,2),(1,6)) for b in (0,1)]
    cube=np.zeros((2,3,3,3))
    for i,c,sign,key in layers:
        cuts=[-1.,0.,1.] if i else [-2.,-1.5,0.,1.5,2.]
        for lo,hi in zip(cuts,cuts[1:]):
            rad=(hi-lo)/2
            x=lo+rad*(1+z)
            f,d=shape(i,x,k)
            edges=[np.full(n,-D),np.full(n,D)]
            for j,b,_,_ in layers:
                if i!=j:
                    for edge in ([-1,1] if j else [-2,-1.5,0,1.5,2]):
                        edges.append((b+edge-c-x)/(j-i))
            edges=np.sort(edges,axis=0)
            for left,right in zip(edges,edges[1:]):
                width=(right-left)/2
                h=left[:,None]+width[:,None]*(1+z)
                # Differentiated factor at z_i, the two undifferentiated
                # factors include the full sum at every angle.
                F=np.zeros((3,n,n))
                F[key]=sign*f[:,None]
                for j,b,s,l in layers:
                    if i==j:
                        continue
                    u=c-b+x[:,None]+(j-i)*h
                    if u.min()<2 and u.max()>-2:
                        F[l]+=s*shape(j,u,k)[0]
                W=(sign*d*w*width*rad)[:,None]*w
                cube[0,key]+=(-2/D)*(F*W).reshape(3,-1) @ F.reshape(3,-1).T
                cube[1,key]+=(2/D**2)*(F*(W*h)).reshape(3,-1) @ F.reshape(3,-1).T
    def direct(U):
        return np.einsum('lijk,ia,jk->la',cube,U,U @ U.T)
    mass=(w @ shape(1,z,k)[0])**2
    H,I,J=(2+shift/2)*mass,mass,shift*mass
    scale=np.array([[D],[D**2]])
    records=[]
    for a,b in ((0.,0.),(.64,0.),(.81,-.43)):
        U=np.array([[np.cos(a),np.sin(a)],[1.,0.],[np.cos(b),np.sin(b)]])
        C=np.array([np.sin(a)*np.sin(b),-np.sin(a+b)/2])
        T=np.array([0.,np.sin(a-b)])
        expected=np.array([-2*I*C,J*C+H*T])
        out=direct(U)*scale
        flip=direct(U*np.array([1,-1,1])[:,None])*scale
        sub=0.
        for i in range(1,7):
            mask=np.array([(i>>j)&1 for j in range(3)])
            sub=max(sub,np.max(abs(direct(U*mask[:,None])*scale)))
        records.append([n,shift,a,b,float(np.max(abs(expected-out))),float(sub),
                        float(np.max(abs(out+flip))),float(np.linalg.det(out))])
    return records

def wedge(a,b):
    return float(a[0]*b[1]-a[1]*b[0])

def reading(a,b):
    # Evaluate derivatives at fixed x from the leading field, by complex steps.
    I,H,J=1.2,2.4,.51
    C=np.array([np.sin(a)*np.sin(b),-np.sin(a+b)/2])
    T=np.array([0.,np.sin(a-b)])
    A=-2*I*C/D
    B=(J*C+H*T)/D**2
    def measure(A,B,s):
        def field(t,x):
            return (A+B*x/t)/t**3/(1-(x/t)**2)**2
        y=field(1,s)
        yt=field(1+1e-20j,s).imag/1e-20
        ye=field(1,s+1e-20j).imag/1e-20
        return np.array([(1-s*s)**6*(yt @ yt+ye @ ye),-yt @ ye,wedge(y,yt),-wedge(y,ye)])
    s=.55
    centre=measure(A,B,0.)
    left,right=measure(A,B,-s),measure(A,B,s)
    aa,cc=np.linalg.solve([[9,1],[9+22*s*s+s**4,1+22*s*s+9*s**4]],
                          [centre[0],(right[0]+left[0])/2])
    bb=(right[0]-left[0])/(64*s*(1+s*s))
    L=np.array([[-D/(2*I),0],[J*D/(2*I*H),D**2/H]])
    G=L @ np.array([[aa,bb],[bb,cc]]) @ L.T
    X,l,U=G[0,0],G[0,1],G[1,1]
    result=np.array([1-U/2-2*X+2*l,1-U/2-2*X-2*l,1-2*U])
    delta=np.max(abs(result-np.cos(2*np.array([a,b,a-b]))))
    mirror=np.array([1.,-1.])
    rev=measure(mirror*A,mirror*B,s)
    Z=wedge(A,B)
    err=max(abs(centre[1]-3*bb),abs(centre[3]+Z),abs(right[2]+s*Z/(1-s*s)**4),
            abs(right[3]+Z/(1-s*s)**4),abs(aa*cc-bb*bb-Z**2))
    return [a,b,float(delta),float(err),float(np.max(abs(rev-right*[1,1,-1,-1]))),Z]

def compute_data():
    return dict(cube=[r for n in (32,64) for shift in (0.,.4) for r in full(n,shift)],
                reading=[reading(a,b) for a,b in ((.81,-.43),(-.81,.43),(.52,.52),(0.,.76),(0.,0.))])

replay_data = compute_data
