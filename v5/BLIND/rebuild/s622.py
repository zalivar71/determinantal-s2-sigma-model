from copy import deepcopy
from math import pi
import numpy as np


def probe(n,sign,mode):
    a=.4
    b=np.sqrt(1-a*a)
    r,w=np.polynomial.legendre.leggauss(n)
    r=10+2*r
    w=w*r/20
    eta=np.diag([-1.,1.,1.,1.])
    dt=0. if mode=='fixed' else 1.25
    dL=.8
    dw=-.09*sign
    dk=.11*sign if mode=='cut' else 0.
    m=2*sign
    h=0 if sign==1 else -1

    def state(s):
        T=pi/a+dt*s
        L=1.5+dL*s
        om=.72*sign+dw*s
        k=.14*sign+dk*s
        angle=(2*pi*h-(om-a)*T-k*L)/m
        # Orthonormal spatial ordering r, angle, z
        d=np.stack([om+0*r,0*r,m/r,k+0*r],axis=-1)
        g=eta+d[:,:,None]*d[:,None,:]
        H=eta-np.sqrt(-np.linalg.det(g))[:,None,None]*np.linalg.inv(g)
        read=np.sqrt(-np.linalg.det(eta-H))
        return T,L,om,k,angle,H,read,T*(w@(read-b))

    T,L,om,k,angle,H,read,A=state(0.)
    R=np.sqrt(1+k*k+(m/r)**2-om**2)
    p=om/R
    Q=w@(p-a/b)
    E=w@(H[:,0,0]+1-1/b)
    P=w@H[:,0,3]
    J=w@(H[:,0,2]*r)
    err=max(np.max(abs(read-R)),abs(E-w@(R+om*p-1/b)),abs(P+w@(k*p)),abs(J+w@(m*p)))
    # two z faces, length 4, midpoint of time integration of affine trace
    t=T/2
    v=L/T
    def face(z):
        return w@((k/R+v*p)*(dw*t+z*dk))
    side=T*(face(v*t+2)-face(v*t-2))/4
    err=max(err,abs(side-T*dk*(w@(k/R+v*p))))

    def slope(ds):
        hi,lo=state(ds),state(-ds)
        return np.array([hi[i]-lo[i] for i in (4,7)])/(2*ds)

    def estimate(der):
        num=E*dt-P*dL-J*der[0]-der[1]+side
        return num/(a*dt) if dt else num

    for j in (64,128,256,512):
        d=slope(1/j)
        rich=(4*slope(.5/j)-d)/3
        val=estimate(rich)
        yield dict(n=n,sign=sign,mode=mode,j=j,E=E,P=P,J=J,A=A,Q=Q,
                   angle=angle,turn=rich[0],dA=rich[1],side=side,
                   raw=estimate(d),value=val,omit=val-side/(a*dt) if dt else None,
                   err=err)


def compute():
    return dict(rows=[r for n in (12,24,48) for mode in ('fixed','vary','cut')
                      for sign in (1,-1) for r in probe(n,sign,mode)])


def need(test,label):
    if not test:
        raise ValueError(label)


def audit(d):
    rows=d['rows']
    need(len(rows)==72,'inventory')
    mech,err=0.,0.
    raw={256:0.,512:0.}
    def eq(a,b):
        nonlocal mech
        mech=max(mech,abs(a-b))
    for i,r in enumerate(rows):
        if r['n']==48:
            for name in ('E','P','J','A','angle','Q','side','turn','dA','value'):
                eq(r[name],rows[i-24][name])
        mech=max(mech,r['err'])
        need(r['Q']*r['sign']>.2,'sign')
        if r['sign']==1:
            for name in ('E','P','J','A','angle'):
                eq(r[name],rows[i+4][name])
            if r['mode']=='fixed':
                eq(r['turn'],rows[i+4]['turn'])
            else:
                need(abs(r['turn']-rows[i+4]['turn'])>.2,'separation')
        if r['j'] in raw:
            target=0. if r['mode']=='fixed' else r['Q']
            err=max(err,abs(r['value']-target))
            raw[r['j']]=max(raw[r['j']],abs(r['raw']-target))
            if r['mode']=='cut':
                need(abs(r['omit']-r['Q'])>.01,'side')
    need(mech<2e-11,('mechanics',mech))
    need(err<2e-9,('response',err))
    need(raw[256]>3*raw[512]>0,('rate',raw))
    return dict(mech=mech,err=err,raw256=raw[256],raw512=raw[512],ratio=raw[256]/raw[512])


def mutations(d):
    for i,col in [(-1,'value'),(-5,'Q'),(0,'E'),(-1,'omit')]:
        dd=deepcopy(d)
        row=dd['rows'][i]
        if col=='omit':
            row[col]=row['Q']
        elif col=='Q':
            row[col]=-row[col]
        else:
            row[col]+=.5
        yield dd
