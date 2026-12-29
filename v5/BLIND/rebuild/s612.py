from copy import deepcopy
from math import sin, cos, pi
import numpy as np
from numpy.polynomial import polynomial as poly

L0=2*pi
G=.5
H=np.array([0.,0.,1.])


def need(x,key):
    if not x:
        raise ValueError(key)


def prim(f):
    return np.r_[0.,f/np.arange(1,len(f)+1)]


def series(f,factor,count):
    # Polynomial in x after exp(factor*J_x).
    out=np.zeros(len(f)+count)
    z=f
    for k in range(count):
        out[:len(z)]+=z
        z=prim(z)*factor/(k+1)
    return out


def series_at(f,x,factor,count):
    # Taylor coefficients in t of exp(t*factor*J_x) f at x.
    result=[]
    for k in range(count):
        result.append(poly.polyval(x,f))
        f=prim(f)*factor/(k+1)
    return np.array(result)


def coeff(S,count):
    d=L0-S
    b=np.array([0.,1.,-1.,0.])
    f0=np.array([0.,-.5,1.5,-1.])
    u=series(f0,-S*L0,count)
    v=series(b,-S*L0,count)
    alpha=-u.sum()/v.sum()
    f=f0+alpha*b
    g=u+alpha*v
    def read(z):
        # J on reversed argument integrates from x to 1.
        p=[]
        for i in range(count):
            p.append(z[0])
            z=-prim(z)
            z[0]=-z.sum()
            z*=S/(i+1)
        p=np.array(p)
        q=series_at(p,d,-1.,count)
        K=q[0]+2*q[2]
        Y=poly.polyval(G,q)-q[0]*cos(G)-q[1]*sin(G)
        mid=poly.polyval(d/2,poly.polyadd(p,poly.polyder(p,2)))
        dp=poly.polyder(p)
        price=.5*poly.polyval(d,prim(poly.polyadd(poly.polymul(p,p),poly.polymul(dp,dp))))
        return np.array([K,Y,mid,price])
    a=read(g)
    c=read(f)
    lead=S*S*L0/120
    y=series_at(np.array([0.,1.]),d,-1.,count)
    return dict(S=S,count=count,alpha=float(alpha),act=float(a[0]),ctrl=float(c[0]),
                K=float(a[0]-c[0]),Y=float(a[1]-c[1]),mid=float(a[2]-c[2]),
                price=float(a[3]),smallK=lead*(d+d**3/6),
                smallY=float(lead*(poly.polyval(G,y)-d*cos(G)+.5*d*d*sin(G))))


def arc(t):
    return np.stack((np.cos(t),np.sin(t),np.zeros_like(t)),axis=-1)


def err(x):
    return float(np.max(np.abs(x)))


def rect(c,w):
    n=len(c)-1
    m=len(w)-1
    need(err(c[0]-w[0])<1e-10,'corner')
    g=np.empty((n+1,m+1,3))
    g[:,0]=c
    g[0]=w
    for k in range(2,n+m+1):
        a=np.arange(max(1,k-m),min(n,k-1)+1)
        b=k-a
        x=g[a-1,b-1]
        y=g[a,b-1]+g[a-1,b]
        t=2*np.einsum('ij,ij->i',x,y)/np.einsum('ij,ij->i',y,y)
        g[a,b]=y*t[:,None]-x
    return g[:,-1].copy(),g[-1].copy(),err(np.einsum('ijk,ijk->ij',g,g)-1)


def inputs(n,S,eps):
    x=np.arange(n+1)/n
    m=arc(S)
    e=np.array([-sin(S),cos(S),0.])
    def build(params):
        L,alpha=params
        y=eps*x*(1-x)*(x-.5+alpha)
        c=arc(S*x)*np.sqrt(1-y*y)[:,None]+y[:,None]*H
        _,w,_=rect(c,arc(L*x))
        return np.array([w[-1]@e,w[-1,2]/eps]),c[::-1],w
    z=np.array([L0,coeff(S,28)['alpha']])
    for step in range(8):
        residual,c,w=build(z)
        if err(residual)<1.e-11:
            break
        jac=np.column_stack([(build(z+v)[0]-build(z-v)[0])/2.e-5
                              for v in np.eye(2)*1.e-5])
        z-=np.linalg.solve(jac,residual)
    return z,c,w,err(w[-1]-m)


def segments(path):
    cross=np.cross(path[:-1],path[1:])
    sn=np.linalg.norm(cross,axis=1)
    cs=np.sum(path[:-1]*path[1:],axis=1)
    return np.arctan2(sn,cs),cross/sn[:,None]


def read_D(d):
    h=H.copy()
    K=0.
    for x,y in zip(d[:-1],d[1:]):
        cs=x@y
        sn=np.linalg.norm(y-cs*x)
        K+=h@y*np.arctan2(sn,cs)/sn
        h-=(x+y)*((h@y)/(1+cs))
    l,j=segments(d)
    charge=.5*(l*np.sum((j-H)**2,axis=1)).sum()
    M=len(d)//2
    x,y,z=d[M-1:M+2]
    mid=np.cross(x,y)@z/(sin(l[M])**3)
    return float(K),h,float(charge),float(mid)


def qh(p):
    l,j=segments(p)
    return float(l@j[:,2])


def forward(n,S,eps,save=False):
    (L,alpha),c,w,close=inputs(n,S,eps)
    x=np.arange(n+1)/n
    z=G*np.r_[x,x[-2::-1]]
    folded=arc(S+L*np.minimum(x,1-x))
    d=arc(S+(L0-S)*x)
    e=arc(z)
    def trial(initial,active):
        star,after,u1=rect(c,initial)
        ebefore,wend,u2=rect(e,after)
        cend,dnew,u3=rect(star,d)
        p,dend,u4=rect(ebefore,dnew)
        K,h,B,mid=read_D(dnew)
        return dict(K=K,Y=float(p[n]@h),mid=mid,B=B,priceC=qh(cend)-qh(star),
                    unit=max(u1,u2,u3,u4),direct=err(ebefore-arc(z+(L if active else 0))),
                    returned=max(err(dend-dnew),err(wend-after),err(p-p[::-1])),
                    Wout=err(after-arc(L*x)) if active else err(star-c))
    a=trial(w,True)
    b=trial(folded,False)
    r=dict(n=n,S=S,eps=eps,L=float(L),alpha=float(alpha),close=close,
           lengths=err(segments(w)[0]-segments(folded)[0]),act=a,ctrl=b,
           K=(a['K']-b['K'])/eps,Y=(a['Y']-b['Y'])/eps,mid=(a['mid']-b['mid'])/eps,
           price=a['B']/eps**2)
    if save:
        r['W']=w.tolist()
    return r


def compute():
    cases=[(n,.125,.005) for n in (48,96,192)]
    cases.extend([(192,.125,-.005),(192,.125,.0025),(96,.25,.005)])
    return dict(linear=[coeff(S,k) for k in (20,28) for S in (.25,.125,.0625,.03125)],
                direct=[forward(*args,save=i==2) for i,args in enumerate(cases)])


def audit(d):
    rows=d['direct']
    q=d['linear']
    need(len(rows)==6 and len(q)==8 and len(rows[2]['W'])==193,'inventory')
    stats={}
    for k in ('K','Y'):
        need(max(abs(q[j][k]/q[j+4][k]-1) for j in range(4))<1e-8,'series')
        need(abs(q[-1][k]/q[-1]['small'+k]-1)<.1,'small')
        stats['grid'+k]=abs(rows[1][k]/rows[2][k]-1)
        need(stats['grid'+k]<.02,'mesh')
        need(abs(rows[3][k]/rows[2][k]-1)<1e-5,'reflection')
    for k,tol in [('K',.03),('Y',.03),('mid',.05),('price',.05)]:
        stats['error'+k]=abs(rows[4][k]/q[5][k]-1)
        need(stats['error'+k]<tol,'coefficient '+k)
    for r in q:
        need(r['act']>0>r['ctrl'] and r['mid']>0,'linear sign')
    for r in rows:
        need(r['act']['K']*r['eps']>0>r['ctrl']['K']*r['eps'] and r['mid']>0,'sign')
        need(r['close']<1e-10 and r['lengths']<1e-8,'inverse')
        for side in ('act','ctrl'):
            a=r[side]
            need(max(a['unit'],a['direct'],a['returned'],a['Wout'])<1e-8,'bypass')
            need(a['B']>0 and abs(a['B']-a['priceC'])<1e-8,'price')
    stats['bypass']=max(r[k]['direct'] for r in rows for k in ('act','ctrl'))
    stats['budget']=max(abs(r[k]['B']-r[k]['priceC']) for r in rows for k in ('act','ctrl'))
    return stats


def mutations(d):
    for k in ('mid','direct','K','priceC','close'):
        b=deepcopy(d)
        row=b['direct'][4]
        if k in ('direct','priceC'):
            row['act'][k]=1.
        else:
            row[k]=-1. if k!='close' else .1
        yield b
