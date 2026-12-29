from math import cos, cosh, fsum, hypot, pi, sin, sqrt
from copy import deepcopy
from pathlib import Path
import json

mesh=[16,32,64]
sides=[1.,1.32]
compare=['zz','rr','az','side','kin','long','radius','variance']


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def root():
    lo,hi=.9,1.4
    for _ in range(60):
        t=(lo+hi)/2
        if 2*t*cos(t)>sin(t):
            lo=t
        else:
            hi=t
    return (hi+lo)/2


def evolve(t,j,end):
    a=sin(t)
    o=cos(t)
    p=t*o/a
    period=pi/o
    nt=16*j
    dt=period/nt
    nx=end*j
    require(dt*j<1,'CFL')
    v=[2*a/cosh(a*i/j) for i in range(nx)]+[0.]
    first=[dt*z*(1+dt*dt*(a*a-.5*z*z-1)/6) for z in v]
    prev=[-z for z in first]
    u=[0.]*(nx+1)
    records=[]
    wall=0.
    old=0.
    emax=0.
    pmax=-1.
    pmin=1.
    amin=1.
    errP=0.
    errW=0.
    for l in range(nt+1):
        nxt=[0.]*(nx+1)
        K=J=F=S=0.
        for i in range(nx):
            x=u[i]
            low=u[abs(i-1)]
            high=u[i+1]
            y=sin(x)
            nxt[i]=(2*x-prev[i]+dt*dt*(j*j*(high-2*x+low)-y*cos(x))) if l else first[i]
            speed=(nxt[i]-prev[i])/(2*dt)
            slope=.5*j*(high-low)
            wt=1. if i else .5
            K+=wt*speed*speed
            J+=wt*slope*slope
            F+=wt*y*y
            S-=wt*speed*slope
            if not i:
                mid=(speed*speed-y*y)/(8*a)
        if l:
            wall+=dt*(old+mid)*.5
        old=mid
        P=S/(4*a*j)
        c=a*sin(o*l*dt)/o
        exact=c*cos(o*l*dt)/(2*(1+c*c))
        errP=max(errP,abs(P-exact))
        errW=max(errW,abs(P-wall))
        pmin=min(pmin,P)
        pmax=max(pmax,P)
        K,J,F=[z/(2*a*j) for z in (K,J,F)]
        zz=(K+J-F)*.5
        rr=zz-J
        az=rr+F
        emax=max(emax,abs((K+J+F)*.5-1))
        amin=min(az,amin)
        records.append([zz,rr,az,rr+az,K,J,az*(1-l/nt),2*rr*(1-l/nt)])
        u,prev=nxt,u
    vals=[fsum([col[0]/2,*col[1:-1],col[-1]/2])/nt for col in zip(*records)]
    ref=[0,p-1,p,2*p-1,p,1-p,p/2,p-1]
    error=max(emax,errP,errW,*(abs(x-y) for x,y in zip(vals,ref)))
    return dict(theta=t,j=j,end=end,period=period,p=p,error=error,
                emax=emax,errP=errP,errW=errW,amin=amin,pmin=pmin,pmax=pmax,
                **dict(zip(compare,vals)))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def jets():
    residual=[]
    deleted=[]
    ds=[]
    olderr,oldcut,explanation=[],[],[]
    for n in range(1,121):
        x,y=[[sin(n*i+.7*j)*cos(n*j+.3*i) for j in (1,2,3)] for i in (1,2)]
        a=1+dot(x,x)
        b=dot(x,y)
        c=1+dot(y,y)
        P=(cos(n),sin(.23*n))
        C=(a*P[0]+b*P[1],b*P[0]+c*P[1])
        H=sqrt(a*c-b*b+dot(P,C))
        V=[z/H for z in C]
        S=[-dot(P,g) for g in zip(x,y)]
        w=H-1
        a-=V[0]**2
        b-=V[0]*V[1]
        c-=V[1]**2
        D=a*c-b*b
        require(D>0 and a>0,'det')
        ds.append(D)
        d=sqrt(D)
        U=[(c*u*u-2*b*u*v+a*v*v)/d for u,v in zip(x,y)]
        T=[u+1-d for u in U]
        Q=w+2-(a+c)/d
        B2=sum((x[i-1]*y[i]-y[i-1]*x[i])**2 for i in range(3))
        r=2+(n-.5)/120
        t=18/(r*r)
        old1=Q-sum(U)-d+1
        old2=dot([-1-t,t-1,1],T)-(Q-(2+t)*U[0]+(t-2)*U[1])
        olderr.extend([old1,old2])
        oldcut.append(abs(old2-(t-1)*T[1]))
        explanation.extend([old1+2*(d-1),old2-2*(d-1)])
        t=9/(r*r)
        lhs=dot([-t,t,1],T)
        rhs=Q-(1+t)*U[0]+(t-1)*U[1]
        z=1-2.5/r
        deleted.append(abs(-t*T[0]+T[2]-rhs))
        residual.extend([Q-(w+dot(S,S)+B2)/H,Q-sum(U)+d-1,lhs-rhs,
                         dot([1,z,-1],T)-(U[0]-U[2]+z*T[1]),
                         max(0.,dot(S,S)/w-Q),max(0.,S[2]**2-2*w*U[2])])
    return dict(minD=min(ds),error=max(map(abs,residual)),deleted=max(deleted),
                old=max(map(abs,olderr)),oldcut=max(oldcut),explain=max(map(abs,explanation)))


def compute():
    t=root()
    return dict(main=[evolve(t,j,18) for j in mesh],extended=evolve(t,32,22),
                sides=[evolve(z,32,18) for z in sides],jets=jets())


def dist(r,s):
    return max(abs(r[k]-s[k]) for k in compare)


def audit(data):
    q=data['main']
    e=data['extended']
    s=data['sides']
    require([(r['theta'],r['j'],r['end']) for r in q+[e]+s]==
            [(root(),j,18) for j in mesh]+[(root(),32,22)]+[(z,32,18) for z in sides],'layout')
    require(abs(2*root()*cos(root())/sin(root())-1)<1e-13,'root')
    require(s[0]['side']>.1 and s[1]['side']<-.1,'side')
    for r in q+[e]+s:
        require(r['pmin']<-.08 and r['pmax']>.08,'return')
        require(r['amin']>.02 and r['radius']>.02,'radial')
        require(r['variance']<-.02,'width')
        p=r['theta']*cos(r['theta'])/sin(r['theta'])
        ref=[0,p-1,p,2*p-1,p,1-p,p/2,p-1]
        error=max(r['emax'],r['errP'],r['errW'],*(abs(r[k]-v) for k,v in zip(compare,ref)))
        require(r['error']==error,'errors')
    ratios=[a['error']/b['error'] for a,b in zip(q,q[1:])]
    require(min(ratios)>2.8 and max(ratios)<5.2,'order')
    edge=dist(e,q[1])
    change=dist(q[1],q[-1])
    require(q[-1]['error']<.003 and change<.004 and edge<1.e-6 and
            max(r['error'] for r in s)<.02,'precision')
    j=data['jets']
    require(j['minD']>0 and j['error']<1e-11 and j['deleted']>.05,'geometry')
    before=json.loads((Path(__file__).parent/'663-first.json').read_text())
    require(j['explain']<1e-11 and abs(j['old']-before['jets']['error'])<1e-12
            and abs(j['oldcut']-before['jets']['deleted'])<1e-12
            and all(before[k]==data[k] for k in ('extended','main','sides')),'first')
    return dict(ratios=ratios,edge=edge,change=change)


def mutations(data):
    for k in ('pmin','amin','variance'):
        d=deepcopy(data)
        d['main'][-1][k]=0
        yield d
    d=deepcopy(data)
    d['sides'][1]['side']*=-1
    yield d
    d=deepcopy(data)
    d['jets']['deleted']=0
    yield d
