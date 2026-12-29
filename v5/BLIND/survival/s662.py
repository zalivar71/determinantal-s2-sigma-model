from math import sin, cos, sqrt, fsum, hypot, pi, atan
from pathlib import Path
from copy import deepcopy
import json

mesh=[32,64,128,256]
ms=[2.**(-j) for j in range(6)]
signs=[1,-1]


def require(condition,name):
    if not condition:
        raise ValueError(name)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])


def jet(G,V):
    x,y=G
    a=1+dot(x,x)-V[0]**2
    b=dot(x,y)-V[0]*V[1]
    c=1+dot(y,y)-V[1]**2
    require(a>0 and a*c>b*b,'D')
    d=sqrt(a*c-b*b)

    def L(z):
        return ((c*z[0]-b*z[1])/d,(a*z[1]-b*z[0])/d)

    p=L(V)
    w=d-1+dot(p,V)
    S=[-dot(p,pair) for pair in zip(x,y)]
    return w,S,d,L,(a+c)/d


def basis(r,u,phi):
    X=(r*sqrt(1-u*u)*cos(phi),r*sqrt(1-u*u)*sin(phi),r*u)
    # q inverse times dq, in body axes
    cols=[]
    for j in range(3):
        e=[int(i==j) for i in range(3)]
        b=cross(X,e)
        cols.append([-2*((1-r*r)*e[i]+2*X[i]*X[j]+2*b[i])/(1+r*r)**2 for i in range(3)])
    jac=-dot(cols[0],cross(cols[1],cols[2]))/(2*pi*pi)
    return [[2*z[1] for z in cols],[-2*z[0] for z in cols]],jac


def samples(n):
    for j in range(n):
        y=(j+.5)/n
        r=y/(1-y)
        for u,wt in [(-sqrt(.6),5/9),(0.,8/9),(sqrt(.6),5/9)]:
            for i in range(4):
                G,H=basis(r,u,pi*i/2+.21)
                yield G,H,r*r*wt*pi/(2*n*(1-y)**2)


def price(n,m,sign,grid):
    v=sqrt(1-m*m)
    scale=1/(m*m+2*v*v/3)
    A=16*pi*pi
    J=scale**3*m**4
    rows=[]
    for D,H,dvol in grid:
        G=[(sign*x/(scale*m),y/(scale*m),z/(scale*m*m)) for x,y,z in D]
        V=[-v*g[2] for g in G]
        w,S,*_=jet(G,V)
        wt=dvol*J/A
        rows.append((w*wt,*(p*wt for p in S),(w-S[2])*wt,sign*H*dvol))
    E,X,Y,P,gap,H=map(fsum,zip(*rows))
    M=sqrt(E*E-P*P)
    return dict(n=n,m=m,sign=sign,E=E,X=X,Y=Y,P=P,gap=gap,H=H,M=M,
                gapScale=gap/(E*m*m),massScale=M/(E*m))


def local():
    err=[]
    displaced=[]
    for l in range(48):
        G=[[.7*sin((l+1)*(i+1)+.6*j) for j in range(3)] for i in range(2)]
        v=.8*cos(l)
        x,y=G
        g=(x[2],y[2])
        X=x[:2]+[g[0]*sqrt(1-v*v)]
        Y=y[:2]+[g[1]*sqrt(1-v*v)]
        static=sqrt((1+dot(X,X))*(1+dot(Y,Y))-dot(X,Y)**2)-1
        for shift in (0,1):
            V=(-v*g[0]+shift*.07,-v*g[1]-shift*.04)
            w,S,d,L,tr=jet(G,V)
            U=(V[0]+g[0],V[1]+g[1])
            T=dot(g,L(g))+1-d
            err.extend([w*w-dot(S,S)-hypot(*cross(x,y))**2-(1+w)*(tr-2),
                        w-2*S[2]+T-dot(U,L(U))])
            gap=w-v*S[2]-static
            (displaced if shift else err).append(gap)
    return dict(error=max(map(abs,err)),minimum=min(displaced))


def wall(n):
    def E(t):
        return pi/4-atan(2*t)/2-t/(1+4*t*t)

    def I(t):
        return .5/(1+4*t*t)-2*t*E(t)

    delta=fsum(2*E((j+.5)/n)/n for j in range(n))
    flux=fsum(2/(1+4*((j+.5)/n)**2)**2/n for j in range(n))
    return dict(n=n,delta=delta,flux=flux,loss=E(0)-E(1),moment=I(0)-I(1),
                lossGap=2*flux,fixed=flux/2)


def compute():
    price_rows=[]
    for n in mesh:
        grid=list(samples(n))
        price_rows.extend(price(n,m,s,grid) for m in ms for s in signs)
    return dict(price=price_rows,local=local(),wall=[wall(n) for n in mesh])


def audit(data):
    q=data['price']
    require([(r['n'],r['m'],r['sign']) for r in q]==[(n,m,s) for n in mesh for m in ms for s in signs],'layout')
    errors=[]
    changes=[]
    ratios=[]
    for m in ms:
        v=sqrt(1-m*m)
        p=2*v/(2+m*m)
        for s in signs:
            part=[r for r in q if r['m']==m and r['sign']==s]
            a,b=part[-2:]
            require(abs(b['H']-s)<5e-5,'orientation')
            require(max(abs(b['P']-p),hypot(b['X'],b['Y']))<5e-5,'momentum')
            require(abs(b['gap']/(1-p)-1)<5e-5,'gap')
            if m<=ms[-2]:
                require(.98<b['gapScale']<1.02 and 1.38<b['massScale']<1.45,'scales')
            errors.extend([abs(b['E']-1),abs(b['M']-sqrt(1-p*p)),abs(b['H']-s),
                           abs(b['gap']/(1-p)-1),abs(b['P']-p),hypot(b['X'],b['Y'])])
            changes.extend(abs(b[k]-a[k])/(1-p if k=='gap' else 1) for k in ['E','M','P','X','Y','H','gap'])
            ratios.extend(abs((r['E']-1)/(t['E']-1)) for r,t in zip(part[1:3],part[2:]))
    same=max(abs(r[k]-s[k]) for r,s in zip(q[::2],q[1::2]) for k in ['E','P','X','Y'])
    require(same<1e-9 and max(errors)<5e-5 and max(changes)<2e-4 and 3<min(ratios)<=max(ratios)<5,'precision')
    require(data['local']['error']<1e-11 and data['local']['minimum']>1e-5,'velocity')
    require([r['n'] for r in data['wall']]==mesh,'wall grids')
    a,b=data['wall'][-2:]
    wallerr=max(abs(b['delta']-b['moment']),abs(b['loss']-b['flux']),abs(2*b['loss']-b['lossGap']))
    wallchange=max(abs(b[k]-a[k]) for k in ['delta','flux','lossGap'])
    require(wallerr<5e-5 and wallchange<2e-4 and abs(b['fixed']-b['loss'])>.1,'wall')
    return dict(error=max(errors),change=max(changes),same=same,low=min(ratios),high=max(ratios),
                wallerr=wallerr,wallchange=wallchange)


def mutations(data):
    for key in ('H','P','gap'):
        d=deepcopy(data)
        d['price'][-1][key]*={'H':-1,'P':0,'gap':2}[key]
        yield d
    d=deepcopy(data)
    d['local']['minimum']=0
    yield d
    d=deepcopy(data)
    d['wall'][-1]['flux']=d['wall'][-1]['fixed']
    yield d
