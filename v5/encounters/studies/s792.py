"""Local reconstruction and carrier controls, not a global evolution solver."""
import json
from pathlib import Path
from math import comb
import numpy as np

p=Path(__file__).resolve().parents[1]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

I=np.eye(3)
diag=(I+np.roll(I,-1,axis=0))/np.sqrt(2)
dirs=np.vstack((I,-I,diag,-diag))
eta=np.diag([-1.,1.,1.,1.])
upper=np.triu_indices(4)
normal=np.array([1.,2.,-3.])/np.sqrt(14)
rot=2*np.outer(normal,normal)-I

def recover(G,axes=I):
    H=np.linalg.inv(eta+G)
    N=dirs @ axes.T
    b=N @ H[0,1:]
    c=np.sum((N @ H[1:,1:])*N,axis=1)
    t=(-b-np.sqrt(b**2-H[0,0]*c))/H[0,0]
    K=np.column_stack([t,N])
    coeff=(K[:,:,None]*K[:,None,:])[:,upper[0],upper[1]]
    coeff[:,upper[0]!=upper[1]]*=2
    ranks=[int(np.linalg.matrix_rank(coeff[:k])) for k in (6,9,12)]
    x=np.linalg.lstsq(coeff[:,1:],coeff[:,0],rcond=None)[0]
    fit=np.zeros((4,4))
    fit[upper]=np.r_[-1,x]
    fit+=np.triu(fit,1).T
    g=np.linalg.inv(fit)
    g/=np.linalg.eigvalsh(g[1:,1:])[0]
    return g-eta,K,ranks

def field(lam,x,y):
    # First derivatives of (Y,Z) on z=0. The sphere metric here is the identity.
    J=np.array([[.2,x*lam[0],y*lam[1],0],[0.,0.,0.,.3]])
    return J.T @ J

def point(lam):
    true=field(lam,0,0)
    G,K,ranks=recover(true)
    errors=[np.max(abs(true-G))]
    def a(xy,axes):
        g=field(lam,*xy)
        fit=recover(g,axes)[0]
        errors.append(np.max(abs(fit-g)))
        return fit[0,1:3]-fit[0,3]*fit[3,1:3]/fit[3,3]
    D=G[0,0]-G[0,3]**2/G[3,3]
    rows=[]
    for step in (.02,.01,.005):
        for j,axes in enumerate((I,rot)):
            mat=np.array([(a(e*step,axes)-a(-e*step,axes))/(-2*step*D) for e in np.eye(2)])
            rows.append(dict(step=step,rot=j,H=mat.tolist()))
    return dict(lam=lam,gap=max(errors),freq=K[:,0].tolist(),ranks=ranks,rows=rows)

def carrier():
    K=recover(field([0.,0.],0,0))[1]
    nu=K[:,0]
    ids=np.arange(len(K))
    angles=ids**2+ids/7
    amp=np.column_stack([np.cos(angles),np.sin(angles),ids*0])
    phase=np.sqrt(2)*(ids+1)
    c=np.array([(-1)**(21-j)*comb(21,j) for j in range(22)])
    signal=np.sin(phase+np.arange(22)[:,None]*nu) @ amp
    direct=c @ signal
    z=(np.exp(1j*nu)-1)**21
    A=(z*np.exp(1j*phase)/(2j))[:,None]*amp
    formula=2*A.sum(axis=0).real
    # Frequencies of the square, via convolution with conjugates included.
    K2=np.vstack([K,-K])
    a=np.vstack([A,A.conj()])
    pairs=(K2[:,None,:]+K2[None,:,:]).reshape(-1,4)
    coeff=(a @ a.T).ravel()
    sep=[]
    errors=[]
    for k,t in zip(K,z):
        distance=np.linalg.norm(pairs-2*k,axis=1)
        same=distance<1e-12
        sep.append(np.min(distance[~same]))
        errors.append(abs(abs(coeff[same].sum())-abs(t)**2/4))
    circular=np.array([1.,1j,0.])*z[0]/2
    return dict(error=float(np.linalg.norm(direct-formula)),separation=min(sep),
                peak=max(errors),weak=min(abs(z)**2/4),circle=float(abs(circular @ circular)),
                invariant=abs(np.linalg.norm(c @ (signal @ rot))-np.linalg.norm(direct)),
                smooth=float(abs(c @ np.ones(len(c)))))

def compute():
    cases=[point(lam) for lam in [[-.08,-.12],[.08,.12],[-.08,.12],[0.,0.]]]
    control=[]
    for derivative in ([0.,0.,0.,0.],[.2,0.,0.,0.],[0.,0.,0.,.3]):
        g=np.outer(derivative,derivative)
        fit,K,_=recover(g)
        control.append(dict(error=np.max(abs(fit-g)),ratio=(K[0,0]/K[2,0])**2,
                            rank=int(np.linalg.matrix_rank(fit,tol=1.e-10))))
    return dict(cases=cases,carrier=carrier(),control=control)
