from copy import deepcopy
import numpy as np
from math import sqrt

eta=np.diag([-1.,1.,1.,1.])
steps=[.02,.01,.005,.0025]
pairs=[(.6,.6),(.8,.4),(.45,.85)]
basis=np.eye(4)
offset=np.arange(-2,3,dtype=float)
one=np.array([1.,-8.,0.,8.,-1.])/12
two=np.array([-1.,16.,-30.,16.,-1.])/12
shifts=offset[:,None,None]*basis
double=shifts[:,:,None,None,:]+shifts[None,None,:,:,:]


def arrow(q,a,k,mode,d,v0):
    t,x,y,z=np.moveaxis(q,-1,0)
    w=sqrt(1-k*k)
    h=a*k/sqrt(1-a*a)
    if mode=='rigid':
        u=h*(x+2*y-2*z)/3
        v=a*w*t+v0
    elif mode=='curve':
        r=y+1j*z
        f=d*r+.13j*r**2
        u=h*x+f.real
        v=a*w*t+v0+f.imag
    else:
        ang=.4 if mode=='oblique' else 0.
        u=sqrt(h*h+d*d)*(x*np.cos(ang)+y*np.sin(ang))
        v=a*w*t+v0+d*(y*np.cos(ang)-x*np.sin(ang))
    p=np.sin(v)/w
    H=np.cosh(u)**2+k*k*p*p
    b=np.exp(1j*a*t)*(1-2*p*(p+1j*np.cos(v))/H)
    return np.stack((b.real,b.imag,-2*p*np.sinh(u)/H),axis=-1)


def measure(q,eps,*args):
    n=arrow(q,*args)
    A=arrow(q+eps*shifts,*args)
    B=arrow(q+eps*double,*args)
    norm=max(np.max(abs((a*a).sum(axis=-1)-1)) for a in (A,B,n))
    V=np.einsum('a,aic->ic',one,A)/eps
    g=eta+V @ V.T
    D=-np.linalg.det(g)
    W=np.einsum('a,b,aibjc->ijc',one,one,B)/eps**2
    W[np.arange(4),np.arange(4)]=np.einsum('a,aic->ic',two,A)/eps**2
    tangent=np.eye(3)-np.outer(n,n)
    R=D*tangent @ np.einsum('ij,ijc->c',np.linalg.inv(g),W)
    jets=np.einsum('b,aibjc->aijc',one,B)/eps
    G=eta+jets @ jets.swapaxes(-1,-2)
    P=-np.sqrt(-np.linalg.det(G))[...,None,None]*(np.linalg.inv(G)@jets)
    div=np.einsum('a,aiic->c',one,P)/eps
    flux=-sqrt(D)*(np.eye(3)+V.T @ eta @ V)@tangent @ div
    e=np.array([-n[1],n[0],0.])
    return dict(D=D,norm=norm,err=np.linalg.norm(R-flux),r=e @ R,
                size=np.linalg.norm(R),acc=e @ R/np.linalg.det(g[1:,1:]))


def obs(a,k,mode,d,v,eps):
    q=np.zeros(4)
    if mode=='off':
        q=np.array([.17,.46,-.2,.13])
    u,b=[measure(q,eps,a,k,'rigid' if mode=='off' else mode,d,j*v) for j in (1,-1)]
    return dict(mode=mode,d=d,v=v,a=a,k=k,step=eps,
                D=min(u['D'],b['D']),norm=max(u['norm'],b['norm']),
                err=max(u['err'],b['err']),size=max(u['size'],b['size']),
                odd=(u['r']-b['r'])/2,even=(u['r']+b['r'])/2,
                acc=(u['acc']-b['acc'])/2)


def predict(r):
    a,k,v,d=[r[f] for f in ('a','k','v','d')]
    w=sqrt(1-k*k)
    p=np.sin(v)/w
    H=1+k*k*p*p
    s2=1-a*a
    A=(a*k)**2/s2+d*d
    R=4*p*np.cos(v)/H**2*d*d/w**2*(s2+4*A*(1+k*k*s2*p*p)/H**2)
    return R,R/((1+4*A*p*p/H**2)*(1+4*d*d/(w*H)**2))


def tail(a,k,L,j,sig):
    w=sqrt(1-k*k)
    c=.11
    v=2*np.pi*np.arange(j)/j
    p=np.sin(v)/w
    pt=a*np.cos(v)
    u=sig*L
    H=np.cosh(u)**2+k*k*p*p
    Ht=2*(np.cosh(u)*np.sinh(u)*c+k*k*p*pt)
    n=-2*p*np.sinh(u)/H
    nt=-2*(pt*np.sinh(u)+p*c*np.cosh(u))/H-n*Ht/H
    val=-2*a*np.mean(n*nt)*np.exp(2*L)
    return dict(a=a,k=k,L=L,j=j,sig=sig,val=val)


def limit(a,k,L):
    w=sqrt(1-k*k)
    u=.37*a*k/sqrt(1-a*a)+.11j*L/(a*w)
    v=.55+1j*L
    p=np.sin(v)/w
    H=np.cosh(u)**2+k*k*p*p
    m=np.array([1-2*p*p/H,-2*p*np.cos(v)/H,-2*p*np.sinh(u)/H])
    return dict(a=a,k=k,L=L,real=m.real.tolist(),imag=m.imag.tolist())


def compute():
    f=np.array([.4,-.5])
    G=np.eye(2)-np.outer(f,f)
    A=sqrt(np.linalg.det(G))*np.linalg.inv(G)
    J=np.eye(2)+np.linalg.det(A)*np.linalg.inv(A)
    cases=[('rigid',0.),('off',0.),('curve',.16)]
    cases.extend((m,b*d) for m in ['ramp','oblique'] for d in [.16,.08,.04] for b in [1,-1])
    return dict(chart=np.max(abs(J @ A @ J.T-np.eye(2)*np.linalg.det(J))),
                centre=[obs(a,k,m,d,v,e) for a,k in pairs for v in [.55,1.08]
                        for m,d in cases for e in steps],
                tail=[tail(a,k,L,j,sig) for a,k in pairs for sig in [1,-1]
                      for L in [5,7,9] for j in [64,128]],
                limit=[limit(a,k,L) for a,k in pairs for L in [8,12,16]])


def need(x,key):
    if not x:
        raise ValueError(key)


def audit(d):
    need(d['chart']<1e-12,'chart')
    rows=d['centre']
    need(len(rows)==360 and len(d['tail'])==36 and len(d['limit'])==9,'count')
    tab=[]
    for i,e in enumerate(steps):
        group=rows[i::4]
        need(all(r['step']==e and r['D']>.05 and r['norm']<1e-12 for r in group),'domain')
        err=max(max(abs(r['odd']-predict(r)[0]),abs(r['acc']-predict(r)[1]),r['err'],
                    r['size'] if r['d']==0 else 0.) for r in group)
        tab.append(dict(step=e,maxerr=err,Dmin=min(r['D'] for r in group),
                        flux=max(r['err'] for r in group)))
    dif=max(abs(r[f]-b[f]) for r,b in zip(rows[2::4],rows[3::4])
            for f in ('odd','even','acc','size','err','D'))
    need(tab[-1]['maxerr']<3e-6 and max(dif,tab[-2]['maxerr'])<2e-5,'centre')
    last=rows[3::4]
    ramps=[r for r in last if r['mode'] in ['ramp','oblique']]
    need(min(r['acc'] for r in ramps)>1e-5 and
         max(abs(r['acc']-b['acc']) for r,b in zip(ramps[::2],ramps[1::2]))<3e-6,'both signs')
    need(max(abs(r['even']) for r in last if r['mode']=='curve')>.001,'even')
    tailrows=d['tail']
    mesh=max(abs(r['val']-b['val']) for r,b in zip(tailrows[::2],tailrows[1::2]))
    span=max(abs(r['val']-b['val']) for r,b in zip(tailrows[3::6],tailrows[5::6]))
    terr=max(abs(r['val']-16*r['sig']*r['a']*.11/(1-r['k']**2)) for r in tailrows[5::6])
    need(mesh<1e-8 and max(span,terr)<.001,'tail')
    out=[]
    for r in d['limit']:
        f=2*np.arctanh(sqrt(1-r['k']**2))
        err=max(abs(np.array(r['real'])+1j*np.array(r['imag'])-[-np.cosh(f),1j*np.sinh(f),0]))
        out.append(dict(a=r['a'],k=r['k'],L=r['L'],err=err))
    for a,b,c in zip(out[::3],out[1::3],out[2::3]):
        need(a['err']>=10*b['err']>=100*c['err'] and c['err']<2e-5,'limit')
    return dict(grids=tab,dif=dif,mesh=mesh,span=span,terr=terr,imaginary=out)


def mutations(d):
    for group,i,f in [('centre',3,'size'),('centre',15,'odd'),('tail',5,'val')]:
        bad=deepcopy(d)
        bad[group][i][f]+=1.
        yield bad
    bad=deepcopy(d)
    bad['limit'][2]['real'][0]+=1.
    yield bad
