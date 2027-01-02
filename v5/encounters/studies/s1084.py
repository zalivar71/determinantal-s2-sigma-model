from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def sample(a,r,axis):
    lengths=np.array([1.,1.4,1.9])
    x=lengths*r*np.array(axis)/np.linalg.norm(axis)
    phi=1.2*m.exp(-r*r/(1-r*r))
    grad=-2*phi*x/(lengths**2*(1-r*r)**2)
    L=1+grad @ grad
    k=m.cos(phi)
    l=1-(a*k)**2
    h=m.sqrt(L/l)
    t=1-k-.18
    chi=.1*m.exp(-.1/t)/t**2 if t>0 else 0.
    # Columns for meridian and longitude, rows for P,J,Q3,W dX,M dY.
    mat=np.zeros((13,2))
    mat[:,0]=np.r_[-grad,-np.cross(x,grad),0.,-l*grad,
                    x*chi*m.sin(phi)*L/h]
    mat[6,1]=k
    # Recompute flux through Lambda=(det C C^-1+Pi Pi^t)/H
    def flux(u):
        Pi=np.array([u,a*k*h])
        H=m.sqrt(L+L*u*u+Pi[1]**2)
        V=np.array([L*u,Pi[1]])/H
        lam=(np.diag([1.,L])+np.outer(Pi,Pi))/H
        return -grad*(lam @ (V-np.array([0.,a*k])))[0]
    step=1e-5
    err=np.max(abs((flux(step)-flux(-step))/(2*step)-mat[7:10,0]))
    return mat,np.array([L/h,l/h]),err

def assemble(a,radii):
    dirs=[[1,0,0],[0,1,0],[0,0,1],[1,1,0],[0,1,1],[1,0,1]]
    data=[sample(a,r,axis) for r in radii for axis in dirs]
    return np.hstack([i[0] for i in data]),np.hstack([i[1] for i in data]),max(i[2] for i in data)

def compute_data():
    a=.7
    radii=[.69,.81,.30]
    T,D,error=assemble(a,radii)
    rank=lambda x:int(np.linalg.matrix_rank(x,tol=1.e-9))
    ranks=[rank(T[:,:12]),rank(T[:,:24]),rank(T),rank(assemble(0.,radii)[0])]
    gram=(T/D) @ T.T
    c=np.array([1.,-.3,.2,0.,0.,0.,0.])
    z=np.array([.3,.1,-.4,-.2,.7,.5])
    v=gram[7:,:7] @ np.linalg.solve(gram[:7,:7],c)
    H=gram[7:,7:]-gram[7:,:7] @ np.linalg.solve(gram[:7,:7],gram[:7,7:])
    costs=[]
    checks=[]
    base=c @ np.linalg.solve(gram[:7,:7],c)/2
    for target in (z,-z):
        y=np.r_[c,target]
        f=(T.T @ np.linalg.solve(gram,y))/D
        cost=(D*f) @ f/2
        alt=base+(target-v) @ np.linalg.solve(H,target-v)/2
        costs.append(cost)
        checks.extend([abs(cost-alt),np.linalg.norm(T @ f-y)])
    # Second tangent column is longitude. Null combination of two such columns.
    g=np.zeros(len(D))
    g[1],g[3]=T[6,3],-T[6,1]
    high=max(costs)+1.
    for target,cost in zip((z,-z),costs):
        y=np.r_[c,target]
        f=(T.T @ np.linalg.solve(gram,y))/D
        f+=g*m.sqrt(2*(high-cost)/((D*g) @ g))
        checks.extend([abs((D*f) @ f/2-high),np.linalg.norm(T @ f-y)])
    return dict(ranks=ranks,errors=[float(error),float(max(checks))],
                prices=[float(x) for x in [base,*costs,high]])

replay_data = compute_data
