from copy import deepcopy
import numpy as np
from numpy.polynomial.legendre import leggauss

pi=np.pi
sin,cos=np.sin,np.cos
steps=[256,512,1024]


def root(n):
    z,w=leggauss(n)
    v=sin((z+1)*pi/4)**2
    low,high=0.,1.
    for _ in range(60):
        k=.5*(low+high)
        P=pi/2*(w@(1-k*k*v)**(-.5))
        if P<2*pi:
            low=k
        else:
            high=k
    return dict(n=n,k=k,P=P)


def metric(a,k,theta):
    b=np.sqrt(1-a*a)
    lam=k*a/b
    c,s=cos(theta),sin(theta)
    dt=a*np.sqrt(1-k*k*s*s)
    N=np.array([c,s,0.])
    T=np.array([-s,c,0.])
    V=dt*T
    X=np.array([0.,0.,lam*s])
    J=np.stack([V,np.zeros(3),np.zeros(3),X])
    g=np.diag([-1.,1.,1.,1.])+J @ J.T
    D=-np.linalg.det(g)
    A=np.linalg.inv(g)
    p=-np.sqrt(D)*A[0]@J
    tt=-a*a*k*k*s*c*T-dt**2*N
    zz=np.array([0.,-lam*lam*s,0.])
    U=A[0,0]*tt+A[3,3]*zz
    return dict(a=a,k=k,theta=theta,D=D,derr=abs(D-b*b*(1+lam**2*s*s)**2),
                H=p @ V+np.sqrt(D),flow=-p @ X,law=np.linalg.norm(U-N*(N @ U)))


def rhs(k,Y):
    v,s=Y
    return np.array([s,-k*k*cos(v)*sin(v)])


def rk(k,n):
    h=2*pi/n
    y=np.array([0.*k,1+0.*k])
    data={}
    cons=0.
    for i in range(1,2*n+1):
        a=h*rhs(k,y)
        b=h*rhs(k,y+a/2)
        c=h*rhs(k,y+b/2)
        d=h*rhs(k,y+c)
        y=y+(a+2*b+2*c+d)/6
        cons=max(cons,np.max(abs(y[1]**2+(k*sin(y[0]))**2-1)))
        if i in (n//8,3*n//8,5*n//8,7*n//8,n,2*n):
            data[i/n]=y[0].copy()
    return data,cons


def dot(a,b):
    return np.einsum('...i,...i->...',a,b)


def tri(a,b,c):
    return 2*np.arctan2(dot(a,np.cross(b,c)),1+dot(a,b)+dot(b,c)+dot(c,a))


def surface(n,t,theta,lo,hi):
    phi=pi*np.linspace(lo,hi,round(n/8*(hi-lo))+1)
    g=theta[:,None]
    N=np.stack([cos(g)+0*phi,sin(g)*cos(phi),sin(g)*sin(phi)],axis=-1)
    a,b,c,d=N[:-1,:-1],N[1:,:-1],N[1:,1:],N[:-1,1:]
    area=np.sum(tri(a,b,c)+tri(a,c,d))/(4*pi)
    edge=np.concatenate([N[:-1,0],N[-1,:-1],N[:0:-1,-1],N[0,:0:-1]])
    z=edge[:,0]+1j*edge[:,1]
    u=edge[:,2]
    dphi=np.angle(np.roll(z,-1)*np.conj(z))
    m=dphi.sum()/(2*pi)
    h=area+np.sum((u+np.roll(u,-1))*.5*dphi)/(4*pi)
    target=(cos(theta[0])-cos(theta[-1]))*(hi-lo)/4
    return dict(n=n,t=t,lo=lo,hi=hi,left=theta[0],right=theta[-1],
                gap=np.min(abs(z)),area=area,target=target,m=m,north=h+m/2,south=h-m/2)


def grid(n,k):
    v=np.linspace(0.,1.,n//8+1)
    shots,err=rk(k*v,n)
    out=[surface(n,t,s,-1.,1.) for t,s in shots.items()]
    out.extend(surface(n,1.,shots[1.],l,r) for l,r in [(-1.,0.),(0.,1.),(-.75,.75)])
    return dict(n=n,err=err,out=out)


def diamond(n,kstar):
    h=2*pi/n
    cases=[(k,.7,0.,'ref') for k in (.6,kstar)]
    cases.extend((k,Y,L,side) for k in (.6,kstar) for L in (pi/16,pi/32)
                 for side in ('A','B') for Y in (.7,-.7))
    k,Y,L=[np.array([v[j] for v in cases]) for j in range(3)]
    ideal=rk(k,n)[0][1.]
    s=(2*np.arange(n)+1-n)[:,None]*h
    peak=Y+s*k
    mask=np.ones_like(peak)
    cols=L>0
    u=abs(s)/L[cols]-1
    t=np.clip(u,.0001,.9999)
    mask[:,cols]=1/(1+np.exp(np.clip(1/t-1/(1-t),-600,600)))
    f=mask*peak*np.where(np.array([c[-1]=='B' for c in cases]),np.sign(s),1.)
    old=np.zeros((n+1,len(k),3))
    old[:,:,0]=1.
    now=np.stack([cos(h)+0*f,sin(h)*cos(f),sin(h)*sin(f)],axis=-1)
    norm=0.
    for _ in range(1,n):
        axis=now[:-1]+now[1:]
        prev=old[1:-1]
        new=axis*(2*dot(prev,axis)/dot(axis,axis))[...,None]-prev
        norm=max(norm,np.max(abs(dot(new,new)-1)))
        old,now=now,new
    goal=np.stack([cos(ideal),sin(ideal)*cos(Y),sin(ideal)*sin(Y)],axis=-1)
    return dict(n=n,norm=norm,cases=[dict(k=K,Y=y,L=l,side=b,N=t.tolist(),
                         diff=np.linalg.norm(t-w))
                    for (K,y,l,b),t,w in zip(cases,now[0],goal)])


def compute():
    roots=[root(n) for n in (32,64,128)]
    k=roots[-1]['k']
    return dict(roots=roots,metric=[metric(a,K,t) for a in (.4,.75) for K in (0.,.6,k)
                                    for t in (.3,1.3,2.4)],
                grid=[grid(n,k) for n in steps],diamond=[diamond(n,k) for n in steps])


def need(x,key):
    if not x:
        raise ValueError(key)


def distance(r,s):
    return np.linalg.norm(np.array(r['N'])-s['N'])


def audit(d):
    root,metric,G,Q=[d[f] for f in ('roots','metric','grid','diamond')]
    need(list(map(len,[root,metric,G,Q]))==[3,18,3,3],'coverage')
    dk=abs(root[-1]['k']-root[-2]['k'])
    need(dk<1e-10 and abs(root[-1]['P']-2*pi)<1e-10,'root')
    dm=max(max(r['law'],r['derr'],abs(r['flow']),abs(r['H']-1/np.sqrt(1-r['a']**2))) for r in metric)
    need(dm<1e-10,'metric')
    rows=[]
    for j,(g,q) in enumerate(zip(G,Q)):
        out=g['out']
        need(len(out)==9 and len(q['cases'])==18,'cases')
        err,move=0.,0.
        for i,r in enumerate(out):
            v=(np.sign(cos(r['left']))-np.sign(cos(r['right'])))/2
            north,south=[(1,0),(0,1),(1,1)][i-6] if i>=6 else (v,v)
            err=max(err,abs(r['north']-north),abs(r['south']-south),abs(r['area']-r['target']))
            need(r['gap']>.1 and abs(r['m']-(north-south))<1e-10,'edge')
            if j:
                s=G[j-1]['out'][i]
                move=max(move,max(abs(r[key]-s[key]) for key in ('area','north','south')))
        angle=max(abs(out[4]['left']-2*pi),abs(out[4]['right']-pi))
        if j==2:
            need(max(err,move)<.003,'degrees')
            need(max(angle,g['err'],abs(out[4]['right']-G[1]['out'][4]['right']))<2e-6,'time')
        cases=q['cases']
        ref=max(r['diff'] for r in cases[:2])
        even=max(distance(cases[i],cases[i+1]) for i in (4,8,12,16))
        need(max(even,q['norm'])<1e-8,'reflection')
        if j:
            shifts=[distance(u,v) for u,v in zip(cases,Q[j-1]['cases'])]
        else:
            shifts=[0.]*18
        rows.append(dict(n=g['n'],err=err,move=move,angle=angle,cons=g['err'],
                         ref=ref,even=even,norm=q['norm'],refgrid=max(shifts[:2]),
                         gapgrid=max(shifts[2:])))
    need(max(rows[-1]['ref'],rows[-1]['refgrid'])<.005,'plane')
    return dict(dk=dk,dm=dm,rows=rows,resolved=bool(rows[-1]['gapgrid']<.05))


def mutations(d):
    for group in range(4):
        bad=deepcopy(d)
        if group==0:
            bad['metric'][0]['D']+=1
            bad['metric'][0]['derr']+=1
        if group==1:
            bad['grid'][-1]['out'][4]['north']=0.
        if group==2:
            bad['diamond'][-1]['cases'][0]['diff']=1.
        if group==3:
            bad['diamond'][-1]['cases'][4]['N'][0]+=1.
        yield bad
