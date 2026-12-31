"""806. Static moments, differential identities and scalar interval bounds."""
import json, math
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'
R=.75
V=4*math.pi*R**3/3
b=.8
a=.6

def moments():
    x,y,z=np.eye(3)
    out=[]
    for P,l in [(x,0*z),(0*z,z),(x,x),(x,y),(x,y/2),(x,2*y),(x,y+x),(x+y,z+y),(0*x,0*x)]:
        J=R*l
        M=float(np.linalg.norm(np.stack([P,l],1),ord=2))
        shift=np.cross(P,J)/(P @ P) if P @ P else 0*x
        free=float(np.linalg.norm(np.stack([P,(J-np.cross(shift,P))/R],1),ord=2))
        for r in (.6,.74,R):
            U,h,W=np.linalg.svd(np.stack([P,J/r],1),full_matrices=False)
            pairs=[]
            for sign in (-1,1):
                mass=(h[0]+sign*h[1])/2
                if mass<1e-14:
                    continue
                d,f=(U @ np.diag([1.,sign]) @ W).T
                pairs.append((r*np.cross(d,f),mass*d))
            for Q in (-1.,0.,.75*M):
                C=.75*V+Q
                t=C/(V+h[0])
                vals=[]
                for pos,imp in pairs+[(0*x,0*x)]:
                    vol=V/(len(pairs)+1)
                    u=np.linalg.norm(imp)/vol
                    c=1/math.hypot(1,t)
                    s=c*t
                    g=c*math.sqrt(u/(1+s*s*u))*np.array([-1.,1.])
                    q=(s-c*g)/(c+s*g)
                    E=vol*np.mean(np.sqrt((1+g*g)*(1+q*q)))
                    vals.append([pos.tolist(),imp.tolist(),float(-vol*np.mean(q*g)),
                                 float(vol*np.mean(q)),float(E)])
                out.append(dict(P=P.tolist(),J=J.tolist(),Q=Q,M=M,free=free,
                                r=r,mass=float(h[0]),parts=vals))
    return out

def jets():
    axis=np.array([0.,0.,1.])
    def probe(x,l,k):
        return l*axis+k*np.cross(axis,x)/R
    def potential(x,l,k):
        return np.cross(l*axis/2+k*np.cross(axis,x)/(3*R),x)
    def f(x):
        y=x-axis*(axis @ x)
        return (2-y @ y/R**2)*y
    out=[]
    for n in (-1.,-.3,0.,.7,1.):
        K=np.array([math.sqrt(1-n*n),0.])
        for scale in (.2,2.):
            G=scale*np.array([[.4,n-.3,.5],[-.2,1.1,n+.1]])
            pi=np.array([n+.1,.9])
            C=np.eye(2)+G @ G.T
            h=math.sqrt(np.linalg.det(C)+pi @ C @ pi)
            Nt=C @ pi/h
            T=C-np.outer(Nt,Nt)
            d=math.sqrt(np.linalg.det(T))
            La=d*np.linalg.inv(T)
            Z=G.T @ La @ G
            Z0=np.trace(Z)
            B=np.cross(G[0],G[1])
            S=-G.T @ pi
            err=max(np.linalg.norm(La @ Nt-pi),abs(h*d-np.linalg.det(C)),
                    np.linalg.norm(h*Z-G.T @ G-np.outer(S,S)-np.eye(3)*(B @ B)+np.outer(B,B)))
            for s in (-.8,0.,.6):
                c=math.sqrt(1-s*s)
                w=h-c-s*(K @ pi)
                D=c*S+s*G.T @ K
                for l,k in ((0.,1.),(.6,-.8),(1.,0.)):
                    for point in ([0,0,.4],[.3,.4,.1],[1.,0,0]):
                        x=R*np.array(point)
                        t=1e-5
                        m=np.stack([(potential(x+t*z,l,k)-potential(x-t*z,l,k))/(2*t)
                                    for z in np.eye(3)])
                        curl=np.array([m[1,2]-m[2,1],m[2,0]-m[0,2],m[0,1]-m[1,0]])
                        df=np.stack([(f(x+t*z)-f(x-t*z))/(2*t) for z in np.eye(3)])
                        u=probe(x,l,k)
                        y=x-(axis @ x)*axis
                        xi=y @ y/R**2
                        A=(2-xi)*(np.eye(3)-np.outer(axis,axis))-2*np.outer(y,y)/R**2
                        diff=max(np.linalg.norm(df-A),np.linalg.norm(curl-u))
                        v=u/np.linalg.norm(u) if u @ u else axis
                        zt=max(0.,Z0-v @ Z @ v)
                        rv=w-u @ D
                        vel=Nt+c*G @ u-s*K
                        checks=[rv-(B @ B/h+(s*n)**2*h)/2,w-np.linalg.norm(D),
                                2*h*rv-(S @ S-(S @ v)**2),4*rv-zt,2*h-Z0,4*w/c-Z0,
                                np.sum(A*Z)-k*k*xi*Z0+4*zt+4*math.sqrt(zt*Z0),
                                math.sqrt(2*h*w)+2*w/c-abs(d-c),2*h*rv-vel @ vel,
                                np.linalg.norm(x)*math.hypot(l/2,k/3)-np.linalg.norm(potential(x,l,k)),
                                w*2*rv-np.linalg.norm(D-w*u)**2]
                        out.append([float(err),float(diff)]+[float(v) for v in checks])
    return out

def barrier(kind,key):
    C=.75*V+(.75 if kind!='time' else 0.)
    D=math.hypot(V+1,C)
    c=(V+1)/D
    rho=R*2/3
    k=abs(C/D-a)
    def diff(gap):
        E=D+gap
        z=gap/(1-rho)
        if kind=='stress':
            return (8/c+32)*z+(4*math.sqrt(8)+8+4*math.sqrt(2)*R/key)*math.sqrt(E*z)-1/E
        if kind=='time':
            return (R+(1+k*R/2)*key)*math.sqrt(2*E*z)-k*V*key
        constant=2/(16*math.pi**2*(4*math.pi)**(1/3))
        return 2*key*z*E-constant**(-1.5)
    lo,hi=0.,1.
    while diff(hi)<0:
        hi*=2
    for _ in range(90):
        t=(lo+hi)/2
        if diff(t)<0:
            lo=t
        else:
            hi=t
    return dict(kind=kind,key=key,root=hi,below=diff(.99*hi),above=diff(1.01*hi))

def compute():
    return dict(moments=moments(),jets=jets(),
                bounds=[barrier(k,v) for k in ('stress','time','area')
                        for v in ((10.,100.,1000.) if k=='area' else (.5,1.,2.))])
