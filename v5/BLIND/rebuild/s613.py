from copy import deepcopy
from itertools import product
from math import sqrt
import numpy as np


def need(x,key):
    if not x:
        raise ValueError(key)


# Dense total-degree Taylor coefficients (t,x,y,z), no factorials in products.
D=6
idx=[v for v in product(range(D+1),repeat=4) if sum(v)<=D]
ix={v:i for i,v in enumerate(idx)}
N=len(idx)
V=np.array(idx)
a0,b0=np.nonzero(V.sum(1)[:,None]+V.sum(1)[None,:]<=D)
dest=np.array([ix[tuple(v)] for v in V[a0]+V[b0]])
one=np.zeros(N)
one[0]=1.
zero=one*0


def mul(x,y):
    return np.bincount(dest,weights=x[a0]*y[b0],minlength=N)


def deriv(x,j):
    q=np.zeros(N)
    m=V[:,j]>0
    q[drop[j]]=V[m,j]*x[m]
    return q


def unit(j):
    u=np.zeros(N)
    u[ix[tuple(np.eye(4,dtype=int)[j])]]=1.
    return u


def series(x,co):
    q=zero
    for v in co[::-1]:
        q=mul(q,x)+one*v
    return q


drop=[np.array([ix[tuple(v-np.eye(4,dtype=int)[j])] for v in V[V[:,j]>0]]) for j in range(4)]
T,X,Y,Z=[unit(j) for j in range(4)]


def phase(kind,sig,nu):
    if kind=='basic':
        return X+mul(X,Y)+sig*mul(Z,mul(Z,Z))/6
    if kind=='plane':
        return Z
    x,y=X,Y
    # Invert x0=x+(z-H)H_x, y0=y+(z-H)H_y in the jet algebra.
    for _ in range(7):
        xx,yy=mul(x,x),mul(y,y)
        h=xx/2+yy+(mul(xx,x)+sig*mul(yy,y))/6
        hx,hy=x+xx/2,2*y+sig*yy/2
        x,y=X+mul(Z-h,hx),Y+mul(Z-h,hy)
    norm=series(mul(hx,hx)+mul(hy,hy),[1,.5,-1/8,1/16])
    s=mul(Z-h,norm)
    return s+.5*nu*mul(s,s)


def dot(x,y):
    return sum(mul(a,b) for a,b in zip(x,y))


def det3(m):
    a,b,c=m
    return sum(mul(a[i],mul(b[(i+1)%3],c[(i+2)%3])-mul(b[(i+2)%3],c[(i+1)%3])) for i in range(3))


def equation(n):
    v=[[deriv(z,i) for z in n] for i in range(4)]
    gram=[[dot(r,s) for s in v] for r in v]
    g=[[gram[i][j]+one*((-1 if i==0 else 1) if i==j else 0)
        for j in range(4)] for i in range(4)]
    adj=[[(-1)**(i+j)*det3([[g[k][l] for l in range(4) if l!=i]
                             for k in range(4) if k!=j]) for j in range(4)] for i in range(4)]
    source=sum(mul(adj[i][j],gram[i][j]) for i in range(4) for j in range(4))
    res=[mul(source,n[k])+sum(mul(adj[i][j],deriv(v[i][k],j))
                              for i in range(4) for j in range(4)) for k in range(3)]
    p2=sum(mul(adj[0][i],v[i][1]) for i in range(4))
    return np.array(res),p2


def grads(f):
    return np.array([[f[ix[tuple(row)]] for row in np.eye(4,dtype=int)[1:]+[j,0,0,0]]
                     for j in range(6)])


def jet(kind,sig,nu,a):
    b=sqrt(1-a*a)
    f=phase(kind,sig,nu)
    c=series(f,[1,0,-.5,0,1/24,0,-1/720])
    s=series(f,[0,1,0,-1/6,0,1/120])
    n=np.array([a*mul(T,c),a*mul(T,s),one])
    for j in range(4):
        res,_=equation(n)
        mask=(V[:,0]==j)&(V.sum(1)<=4)
        ids=[ix[tuple(row+[2,0,0,0])] for row in V[mask]]
        n[:,ids]=-res[:,mask]/((j+1)*(j+2))
    res,p2=equation(n)
    m=(V[:,0]<=3)&(V.sum(1)<=4)
    err=float(np.max(abs(res[:,m])))
    m=V[:,0]<=5
    norm=float(np.max(abs((dot(n,n)-one)[m])))
    dx,dy,_=map(grads,n)
    dp=grads(p2)[:5]-dy[1:]
    area=np.zeros((9,3))
    for j,k in product(range(1,6),repeat=2):
        if j+k<=8:
            area[j+k]+=np.cross(dx[j],dy[k])
    def jac(k):
        return float(sum(area[k-j]@dp[j] for j in (2,4)))
    # Oriented projection N1,N2 has the same first nonzero coefficient as Omega.
    i=2 if kind=='basic' else 1
    sign=1 if i==2 else -1
    return dict(case=kind,sig=sig,nu=nu,a=a,err=err,norm=norm,
                m4=float(sign*area[4,i]),m6=float(sign*area[6,i]),
                j6=jac(6),j8=jac(8) if kind!='basic' else None,
                check0=float(np.max(abs(dp[0]))),
                pred4=a*a*b*b/3 if kind=='basic' else 0.,
                pred6=a*a*b**4*(12-6*nu)/180 if kind=='surface' else 0.,
                predj6=sig*a**3*b**4/9 if kind=='basic' else 0.,
                predj8=-sig*a**3*b**6/90 if kind=='surface' else 0.)


def arrival(n,R,b,c):
    a=.8
    u,w=np.polynomial.legendre.leggauss(80)
    I=w@(u*np.sin(a*u))/2
    J=w@(u*(1-u*u)*np.sin(a*u))/4
    K=w@((1-u*u)*np.cos(a*u))/4
    # Independent quadrature with z polar axis and Cartesian translations.
    z,v=np.polynomial.legendre.leggauss(n)
    angle=np.arange(2*n)*np.pi/n
    ring=np.sqrt(1-z[:,None]**2)
    rays=np.array([ring*np.cos(angle),ring*np.sin(angle),z[:,None]*np.ones_like(angle)])
    def avg(t,p):
        r=t*rays+p[:,None,None]
        length=np.sqrt(np.sum(r*r,axis=0))
        x,y,z=r/length
        s=length/R-1
        need(np.max(abs(s))<.1,'plateau')
        f=a*x+b*s*x*y+c*s*s*z/2
        return t*np.sum(v[:,None]*np.exp(1j*f))/(4*n)
    h=.32*R/n
    def grad(t):
        return np.array([(avg(t,h*e)-avg(t,-h*e))/(2*h) for e in np.eye(3)])
    g=grad(R)
    r=(grad(R+h)-grad(R-h))/(2*h)
    area=np.cross(g.real,g.imag)
    return dict(n=n,R=R,beta=b,gamma=c,area=float(area[2]),jac=float(area @ r.imag),
                split=float(r[2].imag),target=float(2*b*I*J),triple=float(2*b*c*I*J*K/R),
                speed=float(c*K/R))


def compute():
    cases=[('basic',s,0) for s in (1,-1)]+[('surface',s,m) for s in (1,-1) for m in (0,1)]
    cases.append(('plane',0,0))
    return dict(jets=[jet(*args,a) for a in (.6,.8) for args in cases],
                recv=[arrival(n,R,b,c) for R in (1,2) for b,c in ((1.2,.7),(1.2,-.7),(1.2,0),(0,.7))
                      for n in (16,32,64)])


def audit(d):
    need(len(d['jets'])==14 and len(d['recv'])==24,'rows')
    ab=[]
    rel=[]
    for r in d['jets']:
        need(max(r['err'],r['norm'],r['check0'])<2e-10,'residual')
        keys=[('m4','pred4'),('j6','predj6')]
        if r['case']!='basic':
            keys+=[('m6','pred6'),('j8','predj8')]
        for name,p in keys:
            ab.append(abs(r[name]-r[p]))
            if r[p]:
                rel.append(abs(r[name]/r[p]-1))
    need(max(ab)<2e-10 and max(rel)<1e-7,'jet')
    fine=[]
    grid=[]
    for i in range(2,len(d['recv']),3):
        q=d['recv'][i]
        for k,p in [('area','target'),('jac','triple'),('split','speed')]:
            if q[p]:
                fine.append(abs(q[k]/q[p]-1))
                grid.append(abs(d['recv'][i-1][k]/q[k]-1))
            else:
                need(abs(q[k])<1e-8,'zero')
    need(max(fine)<.003 and max(grid)<.005,'convergence')
    need(abs(d['recv'][2]['jac']/d['recv'][14]['jac']-2)<1e-7,'radius')
    return dict(jetAbs=max(ab),jetRel=max(rel),arrival=max(fine),grid=max(grid))


def mutations(d):
    for i in range(5):
        x=deepcopy(d)
        if i==0:
            x['jets'][0]['j6']*=-1
        if i==1:
            x['jets'][2]['j8']=0.
        if i==2:
            x['jets'][6]['m4']=1.
        if i==3:
            x['recv'][2]['jac']*=-1
        if i==4:
            x['recv'][8]['split']=.4
        yield x
