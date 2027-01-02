from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

I=np.eye(3)
def hat(w):
    a,b,c=w
    return np.array([[0.,-c,b],[c,0.,-a],[-b,a,0.]])

def rot(w):
    a=np.linalg.norm(w)
    if a==0:
        return I.copy()
    H=hat(w/a)
    return I+m.sin(a)*H+(1-m.cos(a))*(H @ H)

def form(q,v):
    x,y,z=q
    a,b,c=v
    M=np.array([[1.,x,y],[x,1.,z],[y,z,1.]])
    D=np.array([[0.,a,b],[a,0.,c],[b,c,0.]])
    norm=np.linalg.norm(M,axis=0)
    N=M/norm
    V=(D-N*(N*D).sum(axis=0))/norm
    return N,V

def fit(M,N):
    U,s,V=np.linalg.svd(M @ N.T)
    return U @ np.diag([1.,1.,np.linalg.det(U @ V)]) @ V

def loop(i,j,l,n,back=False):
    a,b=l*I[i],l*I[j]
    q=[a*0,a,a+b,b,a*0]
    if back:
        q=q[::-1]
    total=0.
    err=0.
    R=I.copy()
    P=I.copy()
    B=I.copy()
    G=I.copy()
    for x,y in zip(q,q[1:]):
        v=y-x
        for k in range(n):
            pos=x+(k+.5)*v/n
            N,V=form(pos,v)
            w=np.linalg.solve(3*I-N @ N.T,-np.cross(N.T,V.T).sum(axis=0))
            vel=V+hat(w) @ N
            total+=np.sum(vel**2)/n
            err=max(err,np.linalg.norm(np.cross(N.T,vel.T).sum(axis=0)))
            R=R @ rot(w/n)
            T=form(x+(k+1)*v/n,v)[0]
            P=P @ fit(B,T)
            U=rot(np.array([.24,-.31,.48])*(k+1)/n)
            G=G @ fit(B if k==0 else last @ B,U @ T)
            last=U
            B=T
        G=G @ last
    return R,P,np.linalg.norm(P-G),err,total

def compute_data():
    norm=np.linalg.norm
    axes=[]
    orders=[]
    controls=[]
    for l in (.2,.1,.05):
        tests=[loop(i,j,l,32) for i,j in [(0,1),(0,2),(1,2)]]
        axes.append([float(norm(t[0]-I-l*l*hat(np.cross(*[I[r] for r in [(2,1),(2,0),(1,0)][k]])))/(l*l)) for k,t in enumerate(tests)])
        tests.extend([loop(0,1,l,32,True),loop(0,2,l,32,True)])
        A,B,_,X,Y=[t[0] for t in tests]
        K=A @ B @ X @ Y
        cost=[t[4] for t in tests]
        orders.append([l,float(norm(K-I)**2/(2*l**8)),float((K[1,0]-K[0,1])/(2*l**4)),
                       float(norm(A @ B @ Y @ X-I))])
        controls.append([float(max(t[i] for t in tests)) for i in [2,3]]+
                        [float(abs(cost[0]-cost[3])+abs(cost[1]-cost[4]))])
    fits=[]
    for n in (6,12,24,48):
        r,t,*_=loop(0,1,.25,n)
        fits.append(float(norm(r-t)))
    def pair(h):
        return np.array([[m.cos(h),m.cos(h)],[m.sin(h),-m.sin(h)],[0.,0.]])
    two=norm(fit(pair(.3),pair(1.2))-I)
    # Independent histories of two tangent axes along the three columns.
    def frames(R):
        return [R @ np.roll(I,-i-1,axis=1)[:,:2] @ rot(np.array([0.,0.,.37*i+R[1,0]]))[:2,:2]
                for i in range(3)]
    mtx=np.array([[np.linalg.det(L.T @ H) for H in frames(K)] for L in frames(I)])
    return dict(axes=axes,orders=orders,controls=controls,fits=fits,
                probe=[float(two),float(norm(mtx-K))])

replay_data = compute_data
