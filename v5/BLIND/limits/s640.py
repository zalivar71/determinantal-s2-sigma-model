from copy import deepcopy
import numpy as np

pi=np.pi
sin,cos=np.sin,np.cos
eta=np.diag([-1.,1.,1.,1.])
meshes=[16,32,64]


def err(a,b):
    return float(np.max(abs(a-b)/(1+abs(a)+abs(b))))


def jets():
    rng=np.random.default_rng(640)
    out=[]
    for i in range(96):
        scale=[.02,.3,1.,2.][i%4]
        G=rng.normal(size=(2,3))*scale
        P=rng.normal(size=2)*scale
        theta=rng.uniform(0,pi)
        Y=rng.normal(size=2)
        Y*=sin(theta)/np.linalg.norm(Y)
        n=rng.normal(size=3)
        n/=np.linalg.norm(n)
        r=10**rng.uniform(-1,2)
        U=1-cos(theta)
        F=np.eye(2)+G @ G.T
        H=np.sqrt(np.linalg.det(F)+P @ F @ P)
        V=F @ P/H
        J=np.column_stack([V,G])
        g=eta+J.T @ J
        D=np.sqrt(-np.linalg.det(g))
        current=-D*J @ np.linalg.inv(g)
        C=F-np.outer(V,V)
        d=np.sqrt(np.linalg.det(C))
        Amap=d*np.linalg.inv(C)
        Bmat=Amap @ G
        A=P @ V
        B=np.sum(G*Bmat)
        E=H-1
        S=-P @ G
        Z=np.trace(Amap)-2
        rho=np.linalg.eigvalsh(Amap)[-1]
        tau=(rho-1)/(rho+1)
        gr=G @ n
        br=Bmat @ n
        Br=gr @ br
        chk=max(err(D,d),err(current[:,0],P),err(-current[:,1:],Bmat),
                err(Amap @ V,P),err(E,current[:,0]@V+D-1),err(S,-current[:,0]@G),
                err(A+B,2*E-Z),err(B-A,2*d-2-Z))
        bound=max(0.,Z-tau*(A+B),np.linalg.norm(S)-E,
                  np.linalg.norm(br-gr)**2-Z*Br)/(1+E)
        beta=.6/(1+r)+4/(10+r)
        dbeta=-.6/(1+r)**2-4/(10+r)**2
        chi=(1+r)**(-.6)*(10+r)**(-.4)
        dp=chi*(beta-1)/r
        lap=chi*(dbeta/r-beta*(1-beta)/r**2)
        T=G.T @ Bmat+(1-d)*np.eye(3)
        DX=chi*np.eye(3)+r*dp*np.outer(n,n)
        left=np.sum(T*DX)+chi*cos(theta)*(B-A)+dp*Y @ br
        right=chi*(beta*E+(1-beta)*(B-Br)-(1+beta)*Z-U*(B-A))+dp*Y@(br-gr)
        loss=2*Z+U*max(0.,B-A)+np.sqrt(2*E*Z)/(1+r)
        bad=max(0.,chi*(beta*E-loss)-right+lap*U,loss-10*E)/(1+E)
        out.append(dict(i=i,scale=scale,r=r,E=E,Z=Z,loss=loss,chk=chk,
                        bound=bound,law=err(left,right+dp*Y @ gr),bad=bad))
    return out


def probe(d):
    F=np.array([[np.sqrt(d*d-1),0.,0.],[0.,0.,0.]])
    C=np.eye(2)+F @ F.T
    z=np.sqrt(np.linalg.det(C))*np.trace(np.linalg.inv(C))-2
    return d-1-2*z


def null():
    v=np.array([7.,0.])
    G=np.column_stack([v,np.zeros((2,2))])
    C=np.eye(2)+G @ G.T-np.outer(v,v)
    d=np.sqrt(np.linalg.det(C))
    A=d*np.linalg.inv(C)
    return dict(E=v @ A @ v+d-1,Z=np.trace(A)-2)


def wave(r,t):
    w=.08*sin(r)*cos(t)
    P=.08*cos(r)*cos(t)
    Q=-.08*sin(r)*sin(t)
    Pt=-.08*cos(r)*sin(t)
    p=Q/r
    v=(P-w/r)/r
    return w,P,Q,Pt,p,v


def flux(r,t):
    p,v=wave(r,t)[-2:]
    d=np.sqrt(1+v*v-p*p)
    return p/d,r*r*v/d


def diff(F,x,h):
    return (F(x-2*h)-8*F(x-h)+8*F(x+h)-F(x+2*h))/(12*h)


def local(r,t,h):
    w,P,Q,Pt,p,v=wave(r,t)
    d=np.sqrt(1+v*v-p*p)
    vt=(Pt-p)/r
    vr=(-w-2*v)/r
    pt=-w/r
    L=-(1+v*v)*pt+2*p*v*vt+(1-p*p)*vr+2*d*d*v/r
    M=-(1-p*p)*w+2*p*v*Pt+(1+v*v)*w-2*v*(p*p-v*v)
    eq=diff(lambda s:flux(r,s)[0],t,h)-diff(lambda s:flux(s,t)[1],r,h)/r**2
    return dict(r=r,t=t,h=h,L=L,M=M,fd=-d**3*eq)


def box(y,h):
    return h*(y.sum()-.5*(y[0]+y[-1]))


def sim(y,h):
    return h*(y[0]+y[-1]+4*y[1:-1:2].sum()+2*y[2:-1:2].sum())/3


def grad(r):
    return cos(r)-np.sinc(r/pi)


def price(m,N):
    L=N*pi
    r=np.linspace(0,2*L,2*N*m+1)
    s=r/L
    cut=(s<=1).astype(float)
    slope=np.zeros_like(s)
    mid=(s>1)&(s<2)
    a=s[mid]-1
    b=2-s[mid]
    cut[mid]=1/(1+np.exp(np.clip(1/b-1/a,-600,600)))
    slope[mid]=-cut[mid]*(1-cut[mid])*(a**-2+b**-2)
    cost=2*pi*box((cut*grad(r)+slope*sin(r)/L)**2,pi/m)
    C=box(cut**2,1/(m*N))
    return dict(m=m,N=N,C=C,cost=cost,ratio=cost/(pi*L*C))


def exchange(m,t):
    r=np.linspace(0,pi/2,m//2+1)
    der=4*pi*sin(t)*cos(t)*sim(sin(r)**2-grad(r)**2,pi/m)
    out=4*pi*sin(t)*cos(t)*sin(r[-1])*grad(r[-1])
    return dict(m=m,t=t,der=der,out=out)


def ball(m,n,t):
    r=np.linspace(0,pi,n*m+1)
    p=-sin(n*t)*np.sinc(n*r/pi)
    rv=cos(n*t)*grad(n*r)/n
    W=2*pi*sim((r*p)**2+rv**2,pi/(n*m))
    return dict(m=m,n=n,t=t,p=p[0],W=W,scaled=n*n*W)


def compute():
    return dict(jets=jets(),static=[probe(1.5),probe(3.)],null=null(),
                local=[local(r,t,h) for r in (.7,1.3,5.1) for t in (.3,.9,2.)
                       for h in (.02,.01,.005)],
                price=[price(m,N) for N in (16,32,64) for m in meshes],
                exchange=[exchange(m,t) for t in (pi/4,3*pi/4) for m in meshes],
                ball=[ball(m,n,t) for n in (1,5,9) for t in (0.,pi/2,1.1) for m in meshes])


def need(x,key):
    if not x:
        raise ValueError(key)


def change(rows,key,relative=False):
    return max(abs(r[key]/s[key]-1) if relative else abs(r[key]-s[key])
               for r,s in zip(rows[1::3],rows[2::3]))


def audit(d):
    jets,local,price,ex,ball=[d[k] for k in ('jets','local','price','exchange','ball')]
    need(list(map(len,[jets,local,price,ex,ball]))==[96,27,9,6,27],'count')
    tab=[]
    for sc in (.02,.3,1.,2.):
        part=[r for r in jets if r['scale']==sc]
        checks={k:max(r[k] for r in part) for k in ('chk','bound','law','bad')}
        need(max(checks.values())<2e-9,'identity')
        tab.append(dict(scale=sc,**checks))
    need(d['static'][0]>0>d['static'][1] and abs(d['null']['E']-49)<1e-10
         and abs(d['null']['Z'])<1e-10,'counter')
    need(max(abs(r['M']-r['r']*r['L']) for r in local)<2e-12 and
         max(abs(r['L']) for r in local)>1e-7,'radial')
    grids=[]
    for i,m in enumerate(meshes):
        grids.append(dict(m=m,h=local[i]['h'],fd=max(abs(r['fd']-r['L']) for r in local[i::3]),
                          flow=max(abs(r['out']+r['der']) for r in ex[i::3]),
                          ball=max(abs(r['scaled']-pi**2) for r in ball[i::3])))
    need(max(grids[-1]['fd'],change(local,'fd'))<2e-7,'current')
    need(max(change(price,'C',True),change(price,'cost',True))<1e-7 and
         abs(price[-1]['ratio']-1)<.003,'cost')
    need(grids[-1]['flow']<1e-5 and ex[2]['out']<0<ex[5]['out'],'flow')
    need(max(change(ball,'scaled'),grids[-1]['ball'])<1e-5 and
         max(abs(r['p']+1) for r in ball if r['t']==pi/2)<1e-12,'contrast')
    return dict(jet=tab,grids=grids,cchange=change(price,'C',True),
                pchange=change(price,'cost',True),bchange=change(ball,'scaled'),
                fchange=change(local,'fd'))


def mutations(d):
    for group,i,f in [('jets',1,'law'),('local',2,'fd'),('price',8,'cost'),('ball',2,'scaled')]:
        bad=deepcopy(d)
        bad[group][i][f]+=1.
        yield bad
