from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def norm(x):
    return float(np.max(np.abs(x)))

def coeff(n,R,c):
    A,B=np.sqrt([(1-c)/2,(1+c)/2])
    s,w=roots_legendre(n)
    upper=min(R,1.)
    rho=upper*(1+s)/2
    dr=upper*w/2
    r=rho[:,None]
    end=np.sqrt(1-r*r)
    l=end*s
    farg=r*r+l*l
    f=np.exp(-2*farg/(1-farg))
    fp=-2*f/(1-farg)**2
    # Plane integral of the reader and its derivative, using reader units.
    p0=(r/R)**2
    m=np.sqrt(1-p0)
    darg=p0+(m*s)**2
    beta=np.exp(-2*darg**2/(1-darg**2))
    bp=-4*darg*beta/(1-darg**2)**2
    W=((R*m*beta) @ w).ravel()
    Wp=((m/R*bp) @ w).ravel()
    L=(end*f*(l*l-r*r/4)) @ w
    C=-6*np.pi*B*B*(dr @ (rho**3*L*Wp))
    # Independent angular integration after differentiating the source.
    val=np.zeros((2,2))
    for angle in np.arange(12)*np.pi/6:
        x=r*np.cos(angle)
        y=r*np.sin(angle)
        u=A*x+B*l
        pol=[u**3-3*u*y*y,3*u*u*y-y**3]
        dp=[[3*A*(u*u-y*y),6*A*u*y],[-6*u*y,3*(u*u-y*y)]]
        for i,k in enumerate([x,y]):
            for j in range(2):
                v=end*(2*fp*k*pol[j]+f*dp[i][j])
                val[i,j]+=np.pi/6*((dr*rho*W) @ (v @ w))
    return dict(n=n,R=R,c=c,C=float(C),raw=val.tolist(),err=norm(val-np.diag([A*C,C])))

def geom(row):
    c=row['c']
    A,B=np.sqrt([(1-c)/2,(1+c)/2])
    ang=2*np.pi*np.arange(3)/3
    k=np.array([0.,0.,1.])
    e=np.stack([np.cos(ang),np.sin(ang),0*ang],axis=1)
    t=np.cross(k,e)
    v=c*k+np.sqrt(1-c*c)*e
    d=B*k+A*e
    cols=np.column_stack([np.ones(4),np.vstack([k,v])])
    P,Q=np.array(row['raw']).T
    P=(P[0]*d+P[1]*t).T/row['C']
    Q=(Q[0]*d+Q[1]*t).T/row['C']
    tests=np.array([[1.,1.,1.],[1.,-1.,0.],[1.,1.,-2.],[.13,.37,-.41]])
    errors=[]
    for gam in [0.,.713,np.pi/2]:
        M=np.cos(gam)*P+np.sin(gam)*Q
        z=tests @ np.exp(1j*ang)
        u=(A*A*np.cos(gam)+1j*np.sin(gam))*z
        target=np.stack([u.real,u.imag,A*B*np.cos(gam)*tests.sum(1)],axis=1)
        errors.append(norm(tests @ M.T-target))
    refl=np.diag([1.,-1.,1.])
    return dict(P=P.tolist(),Q=Q.tolist(),errors=errors,gram=(P.T @ P).tolist(),
                sv=np.linalg.svd(Q,compute_uv=False).tolist(),zero=norm(Q @ tests[0]),
                reflection=max(norm(refl @ P-P[:,[0,2,1]]),norm(refl @ Q+Q[:,[0,2,1]])),
                det=float(np.linalg.det(cols)),read=norm(tests @ P.T @ d.T/A-tests))

def start():
    phi=np.arange(24)*np.pi/12
    x,y=.71*np.cos(phi),.71*np.sin(phi)
    h=np.array([np.ones_like(x),x,y,x*x,y*y,x*y])
    z=x+1j*y
    L=1+.64*(z**3*np.exp(-.4j)).real
    q0=.78
    e0=math.sqrt(1+q0*q0)-1
    q=q0*np.sqrt(L*(2+L*e0)/(2+e0))
    val=np.sqrt(1+q*q)-1
    return dict(cost=norm(val-e0*L),lower=norm(h @ (val-e0)),third=norm(z**3 @ (val-e0)))

def compute():
    rows=[coeff(n,R,-1/3) for n in (48,96,144) for R in (.25,4.)]
    return dict(rows=rows,geom=geom(rows[-2]),start=start())
