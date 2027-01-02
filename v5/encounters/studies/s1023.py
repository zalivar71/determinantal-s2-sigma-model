import json
from pathlib import Path
import numpy as np
from math import sin, cos, sqrt, pi
from numpy.polynomial.legendre import leggauss

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def skew():
    out=[]
    for c,d,s,r in [((1,2),(-2,1),.7,1.3),((2,-1),(1,.1),-.6,.9),((1,2),(2,4),.8,.7)]:
        a,b=((complex(*c)+s*complex(*d))/2,-r*complex(*d)/2)
        D=np.array([[a,b],[a.conjugate(),b.conjugate()]])
        C=[]
        for k in range(4):
            poly=np.array([1.])
            for i in range(3):
                poly=np.convolve(poly,D[int(i<k)])
            C.append(poly)
        v=abs(np.linalg.det(D))
        out.append([v,abs(v-r*abs(c[0]*d[1]-c[1]*d[0])/2),abs(np.linalg.det(C)-np.linalg.det(D)**6)])
    return out

def tilt():
    out=[]
    for a,theta,A in ((.42,.51,0.),(.64,.83,-.75),(.39,1.13,.91)):
        phi=np.arange(12)*pi/6
        x,y,z=sin(theta)*np.cos(phi),sin(theta)*np.sin(phi),cos(theta)
        # Rotate (x,z) with angular rate a. Second derivative of x+i*y is -a^2*x.
        def gaps(phase):
            X2=-phase*a*a*x
            def mode(m):
                return np.mean(X2*np.exp(-1j*m*phi))
            return abs(mode(3)),abs(mode(-1)-.5*a*a*phase.conjugate()*sin(theta))
        # X exp(i phi) = i exp(i phi) X phi. Remove the phase.
        Xphi=-a*z*y/(x*x+y*y)
        beta=2*np.mean(1j*Xphi*np.sin(phi))
        c=2*np.mean(A*y*np.sin(phi))
        det=np.linalg.det([[c,2*beta],[2*(1-a*a)*beta,3*c]])
        ref=3*(A*sin(theta))**2+4*(1-a*a)*(a*cos(theta)/sin(theta))**2
        out.append([*gaps(1j),gaps(1.)[1],abs(det),abs(det-ref)])
    return out

def rows(order,eps):
    rr,wr=leggauss(order)
    mu,wm=leggauss(8)
    col=np.arange(12)*pi/6
    r,m,phi=np.meshgrid((rr+1)/2,mu,col,indexing='ij')
    weights=(r*r*wr[:,None,None]*wm[None,:,None]*pi/12).ravel()
    r,m,phi=(v.ravel() for v in (r,m,phi))
    rt=r*np.sqrt(1-m*m)
    x=np.stack((rt*np.cos(phi),rt*np.sin(phi),r*m),axis=1)
    E=np.eye(3)
    b=np.exp(1-1/(1-r*r))
    db=(-2*b/(1-r*r)**2)[:,None]*x
    y=x[:,0]+1j*x[:,1]+eps
    z=b*y
    dz=b[:,None]*(E[0]+1j*E[1])+y[:,None]*db
    N=np.stack((np.sqrt(1-abs(z)**2),z.real,z.imag),axis=1)
    G=np.stack((-np.real(z.conjugate()[:,None]*dz)/N[:,0,None],dz.real,dz.imag),axis=1)
    weak=[]; direct=[]; bounds=[]
    for i,j in [(3,3),(0,3),(1,3),(2,3),(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]:
        f=b.copy()
        df=db.copy()
        for k in (i,j):
            if k<3:
                df=df*x[:,k,None]+f[:,None]*E[k]
                f*=x[:,k]
        bounds.append(weights @ (np.hypot(1,r)*np.linalg.norm(df,axis=1)+abs(f)))
        for k in range(3):
            part=(weights*f) @ np.cross(N,E[k])
            direct.append(np.r_[-(weights*f) @ G[:,k],-(weights*f) @ np.cross(x,G[:,k]),part])
            weak.append(np.r_[(weights*N[:,k]) @ df,(weights*N[:,k]) @ np.cross(x,df),part])
    return np.array(weak),np.array(direct),np.repeat(bounds,3)

def read():
    # Select once from known calibration profiles. No selection on subsequent readings.
    W0=rows(32,0.)[0]
    W1=rows(32,.1)[0]
    M=np.column_stack([W0[:,:6],W0[:,7:],(W1[:,5]+W1[:,6])/.1])
    ids=[]
    for _ in range(9):
        j=np.argmax(np.linalg.norm(M,axis=1))
        ids.append(int(j))
        v=M[j]/np.linalg.norm(M[j])
        M-=np.outer(M @ v,v)
    out=[]
    for order in (24,48):
        for eps in (0.,.04,.08):
            W,F,L=rows(order,eps)
            W,F=W[ids],F[ids]
            err=np.linalg.norm(W-F,2)
            s=np.linalg.svd(W,compute_uv=False)
            noise=1e-6
            # A second normalized map. The height graph here has slope below one.
            perturbed=rows(order,eps+noise/2)[0][ids]
            diff=abs(s[-1]-np.linalg.svd(perturbed,compute_uv=False)[-1])
            bound=np.linalg.norm(L[ids])*noise
            out.append([order,eps,err,s[-2],s[-1],diff,bound])
    return ids,out

def compute_data():
    ids,out=read()
    return dict(skew=skew(),tilt=tilt(),ids=ids,read=out)

replay_data = compute_data
