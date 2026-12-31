"""807. Local jets, independent volume and surface integrals, moving cuts."""
import json, math
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jets():
    a,b=.6,.8
    out=[]
    Xdot=np.array([.2,-.4,.7])
    Rdot=.3
    R=1.2
    def probe(y,R):
        return .5*(5-3*y @ y/R**2)*y
    for n in (-1.,-.3,0.,.7,1.):
        K=np.array([math.sqrt(1-n*n),0.])
        for scale in (.2,2.,5.):
            G=scale*np.array([[.4,n-.3,.5],[-.2,1.1,n+.1]])
            pi=np.array([n+.1,.9])
            C=np.eye(2)+G @ G.T
            h=math.sqrt(np.linalg.det(C)+pi @ C @ pi)
            V=C @ pi/h
            T=C-np.outer(V,V)
            d=math.sqrt(np.linalg.det(T))
            La=d*np.linalg.inv(T)
            Z=G.T @ La @ G
            B=np.cross(G[0],G[1])
            S=-G.T @ pi
            err=max(np.linalg.norm(La @ V-pi),abs(h*d-np.linalg.det(C)),
                    np.linalg.norm(h*Z-G.T @ G-np.outer(S,S)-np.eye(3)*(B @ B)+np.outer(B,B)))
            w=h-b-a*K @ pi
            D=b*S+a*G.T @ K
            J=-G.T @ La @ (V-a*K)
            axis=np.array([0.,0.,1.])
            for point in ([0,0,.4],[.3,.4,.1],[1.,0,0],[0.,-1.,0.]):
                y=R*np.array(point)
                t=1e-5
                df=np.stack([(probe(y+t*z,R)-probe(y-t*z,R))/(2*t) for z in np.eye(3)])
                dt=(probe(y-t*Xdot,R+t*Rdot)-probe(y+t*Xdot,R-t*Rdot))/(2*t)
                u=np.cross(axis,y)/R
                xi=y @ y/R**2
                A=.5*(5-3*xi)*np.eye(3)-3*np.outer(y,y)/R**2
                diff=max(np.linalg.norm(dt+A @ Xdot-3*xi*y*Rdot/R),np.linalg.norm(df-A))
                r=w-u @ D
                checks=[r,w-np.linalg.norm(D),256*w*r-np.linalg.norm(J-b*w*u)**2,
                        2*w*r-np.linalg.norm(D-w*u)**2,2*r-(1-xi)*w,
                        2*h*r-(y @ S/R)**2,4*r-y @ Z @ y/R**2,
                        np.sum(A*Z)-np.trace(Z)+12*r,h*np.trace(Z)-D @ D,
                        math.sqrt(2*h*w)+2*w/b-abs(d-b),2*h*w/b-S @ S]
                out.append([float(err),float(diff)]+[float(v) for v in checks])
    return out

def torus(omega,frac,order):
    a,b=.6,.8
    r0=b/(a-omega) if omega!=a else b/a
    eps=frac*r0
    R=r0+eps
    def state(r):
        g=1/r
        d=np.sqrt(1+g*g-omega**2)
        h=(1+g*g)/d
        S=-omega*g/d
        w=h-a*omega/d-b
        return d,w,h,S,b*S+a*g,(a-omega)*g/d
    d,w,h,S,D,J=state(r0)
    local=[float(v) for v in (r0,w,S,D,J)]
    t,wt=np.polynomial.legendre.leggauss(order)
    # Volume by meridian angle, dr=eps*cos(t)dt. Integrate z^2 analytically.
    ang=t*np.pi/2
    r=r0+eps*np.sin(ang)
    zmax=eps*np.cos(ang)
    wtV=2*np.pi*r*2*zmax*zmax*wt*np.pi/2
    d,w,h,S,D,J=state(r)
    W=wtV @ w
    H=wtV @ h
    xi=(r*r+zmax*zmax/3)/R**2
    stress=wtV @ (.5*(5-3*xi)/(d*r*r)+7.5*(1-xi)*(b-d))
    turn=wtV @ (r*D)/(R*W)
    angular=wtV @ (r*S)/(R*W)
    flow=wtV @ (r*J)/(R*W)
    # Boundary by outward normal angle. First moment per unit speed.
    ang=t*np.pi
    nr,nz=np.cos(ang),np.sin(ang)
    r=r0+eps*nr
    z=eps*nz
    xi=(r*r+z*z)/R**2
    d,w,*_=state(r)
    ds=2*np.pi*r*eps*np.pi*wt
    edge=ds @ ((b-d)*.5*(5-3*xi)*(r*nr+z*nz))
    flux=ds @ (-nz*w)
    first=ds @ (-z*nz*w)
    ang=(t-1)*np.pi/2
    r=r0+eps*np.cos(ang)
    ds=2*np.pi*r*eps*np.pi/2*wt
    loss=ds @ (-np.sin(ang)*state(r)[1])
    r=r0+eps*t
    direct=2*np.pi*eps*wt @ (r*state(r)[1])
    fractions=[]
    for move in (0.,1.,2.):
        angle=math.acos(move/2)
        r=r0+eps*np.sin(t*angle)
        z=eps*np.cos(t*angle)
        left=2*np.pi*angle*wt @ (r*state(r)[1]*z*(2*z-eps*move))
        fractions.append(float(left/W))
    # Integrate all meridian forces against normal coordinate z.
    return dict(order=order,omega=omega,frac=frac,local=local,retained=fractions,
                **{k:float(v) for k,v in dict(W=W,E=H,angular=angular,flow=flow,turn=turn,
                     stress=stress/W,edge=edge/W,flux=eps*flux/W,first=first/W,
                     loss=eps*loss/W,direct=eps*direct/W).items()})

def compute():
    return dict(jets=jets(),tori=[torus(u,h,k) for k in (32,64)
                                  for u in (-.2,0.,.2,.6) for h in (1/8,1/64,1/512,1/65536)])
