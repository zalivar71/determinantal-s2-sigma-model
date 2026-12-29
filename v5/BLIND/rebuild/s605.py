from copy import deepcopy
from functools import lru_cache
from itertools import product
from math import fsum, pi, sqrt, atan
import numpy as np

g=0.6/0.8**2
ex,ey,ez=np.eye(3)
norm=np.linalg.norm


def need(x,key):
    if not x:
        raise ValueError(key)


@lru_cache(None)
def gauss(n):
    return np.polynomial.legendre.leggauss(n)


def green(z,v):
    # Positive retardation and slope of the root.
    dot=z@v
    lam=1-v@v
    delay=(dot+np.sqrt(dot**2+lam*(z*z).sum(axis=-1)))/lam
    ray=z+delay[...,None]*v
    return 1/(4*pi*(delay-ray@v))


def force(z,v):
    lam=1-v@v
    h=z@v
    y=lam*z+h[...,None]*v
    q=(z*y).sum(axis=-1)
    return -g*g/(4*pi)*(6*(h*q**(-2.5))[...,None]*v+
                         (3*(v@v)*q**(-2.5)-15*h*h*q**(-3.5))[...,None]*y)


def stencil(fn,z,v1,v2,step):
    def component(e):
        terms=[i*j*k*fn(z+step*(i*v1+j*v2+k*e))
               for i,j,k in product([-1,1],repeat=3)]
        return -g*g*fsum(terms)/(2*step)**3
    return np.array([component(e) for e in (ex,ey,ez)])


def kernel(d,A,B,n):
    lam=1-A@A
    start=(A@d+sqrt((A@d)**2+lam*(d@d)))/lam
    nodes,weights=gauss(n)
    t=(nodes+1)/2
    T=start+t/(1-t)
    h=A-B
    return fsum(weights/2*(green(d+T[:,None]*h,B)/(1-t)**2-green(h,B)/(1-t)))


def started(d,w):
    y=d-w*w*(d[:2]@np.eye(3)[:2])
    q=d@y
    return g*g*w/(8*pi)*(ez/q**1.5-3*d[2]*y/q**2.5)


def fly(offset,D,v,w,n,S):
    nodes,weights=gauss(n)
    end=pi/2 if S==0 else atan(2*w*S/D)
    theta=end*nodes
    z=D*(offset+np.tan(theta)[:,None]*ez)
    wt=weights*end*D/(2*w*np.cos(theta)**2)
    return wt@force(z,v),wt@force(-z,v+2*w*ez)


def compute():
    stat=[]
    v=ez*0.5
    for name,z in [('side',2*ex),('axis',2*ez),('other',2*ex+ez),('zero',2*ex+sqrt(1.5)*ez)]:
        exact=force(z,v)
        t=0.0001
        jac=np.column_stack([(force(z+t*e,v)-force(z-t*e,v))/(2*t) for e in (ex,ey,ez)])
        errs=[]
        for step in (0.02,0.01,0.005):
            est=stencil(lambda d:green(d,v),z,v,v,step)
            errs.append(norm(est-exact)/norm(exact))
        stat.append(dict(place=name,F=exact.tolist(),Fx=exact[0],Fz=exact[2],
                         trace=np.trace((np.eye(3)-np.outer(v,v))@jac),
                         first=errs[0],middle=errs[1],last=errs[2]))
    w=0.4
    d=2*ey-3*ez
    exact=started(d,w)
    initial=[]
    for n in (64,128):
        for step in (0.04,0.02,0.01):
            est=stencil(lambda z:kernel(z,w*ez,-w*ez,n),d,w*ez,-w*ez,step)
            initial.append(dict(n=n,step=step,vector=est.tolist(),Iy=est[1],Iz=est[2],
                                rel=norm(est-exact)/norm(exact)))
    paths=[]
    r=0.04
    for u,D,(axis,e) in product((0.,0.3),(2.,4.),(('y',ey),('x',ex))):
        v=u*ex-w*ez
        pred=g*g*u*u/(2*pi*w*sqrt(1-u*u)*D**3)*(ex if axis=='x' else -ey/(1-u*u))
        row=dict(u=u,D=D,axis=axis,target=pred.tolist(),I=pred@e)
        for n,S,key in [(48,0,'coarse'),(96,0,'fine'),(96,20,'short'),(96,80,'medium'),(96,320,'long')]:
            A,B=fly(e,D,v,w,n,S)
            row[key]=norm(A-pred)
            if S==0:
                row['balance'+str(n)]=norm(A+B)
                row['value'+str(n)]=A.tolist()
            else:
                rhs=(1+norm(v))*S+D+2*r
                start=2*rhs/(1-norm(v))
                row['margin'+str(S)]=(1-norm(v))*start-rhs
        paths.append(row)
    x,y=(2-2*r)**2,(2*r)**2
    return dict(static=stat,initial=initial,exact=exact.tolist(),homogeneity=norm(8*started(2*d,w)-exact),
                paths=paths,shape=[r-0.025-0.01,0.75*x-4*y,2*x-3*0.75*y,x-3*y/(1-0.3**2)])


def audit(d):
    st,init,paths=d['static'],d['initial'],d['paths']
    need((len(st),len(init),len(paths))==(4,6,8),'count')
    for s in st:
        need(s['last']<0.001 and 4*s['last']<s['first'],'point convergence')
        need(abs(s['trace'])<1e-8,'trace')
    need(st[0]['Fx']<0<st[1]['Fz'] and norm(st[-1]['F'])>0,'geometry')
    for i in (0,3):
        need(init[i+2]['rel']<0.002 and 4*init[i+2]['rel']<init[i]['rel'],'start convergence')
        need(init[i+2]['Iy']>0,'sign start')
    diff=norm(np.array(init[2]['vector'])-init[5]['vector'])
    need(diff<1e-6 and d['homogeneity']<1e-12,'start')
    for row in paths:
        need(max(row[k] for k in ('coarse','fine','balance48','balance96'))<1e-9,'pass')
        need(min(row['margin'+str(i)] for i in (20,80,320))>0,'causality')
        if row['u']>0:
            need((1 if row['axis']=='x' else -1)*row['I']>0,'turn')
        else:
            need(row['I']==0,'collinear')
    tail=max(row['long'] for row in paths)
    need(tail<1e-7 and tail*100<max(row['short'] for row in paths),'tail')
    need(min(d['shape'])>0,'smooth')
    return dict(grid=diff,max_tail=tail,max_pass=max(row['fine'] for row in paths),
                max_trace=max(abs(s['trace']) for s in st))


def mutations(d):
    for group,idx,key in [('static',1,'trace'),('initial',2,'rel'),('paths',4,'coarse'),('paths',0,'long')]:
        bad=deepcopy(d)
        bad[group][idx][key]=1.
        yield bad
    bad=deepcopy(d)
    bad['shape'][1]=-1.
    yield bad
