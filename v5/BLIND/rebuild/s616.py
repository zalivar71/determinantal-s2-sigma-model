from copy import deepcopy
from math import sqrt, atanh, atan, pi
import numpy as np


def need(v, name):
    if not v:
        raise ValueError(name)


def norm(x):
    return float(np.max(np.abs(x)))


sets={'empty':[], 'A':[.6,.8], 'B':[12/35], 'C':[2/3,12/17],
      'other':[.6,.8], 'one':[.6]}
hs=[.6,.8]


def omega(k):
    return sqrt(1-k*k)


def angle(k,h):
    return -4*atan(omega(k)*h/omega(h))


def A(p,q):
    return ((p-q)/(p+q))**2


def data(name,passes,done=()):
    rows=[]
    for i,k in enumerate(sets[name]):
        p=k+1j*omega(k)
        modulus,phi=([1.4,.7][i],[1.1,.3][i]) if name=='other' else (1.,[.37,-.52][i])
        c=modulus*np.exp(1j*(phi+sum(angle(k,h) for h in done)))
        rows.extend([(0.,p,c),(0.,p.conjugate(),c.conjugate())])
    for h,t in passes:
        for sign in (-1,1):
            v=sign*omega(h)
            rows.append((v,complex((1-v)/h),complex(np.exp(v*t/h))))
    p=np.asarray([r[1] for r in rows])
    c=np.asarray([r[2] for r in rows])
    for i,(v,s,z) in enumerate(rows):
        for w,q,d in rows:
            if w>v:
                c[i]/=A(s,q)
    return p,c


def sheet(pair,t,x,full=False):
    p,c=pair
    k=(p+1/p)/2
    g=(p-1/p)/2
    ids=np.arange(1<<len(p))
    mask=((ids[:,None]>>np.arange(len(p)))&1).astype(float)
    coef=(1j)**mask.sum(axis=1)
    for i in range(len(p)):
        for j in range(i):
            coef[(mask[:,i]*mask[:,j])>0]*=A(p[i],p[j])
    U=mask@(1/k)
    K=mask@k
    G=mask@g
    # Common real scaling cancels in all logarithmic derivatives.
    arg=np.log(c)+g*t
    shift=np.maximum((arg[:,None]+k[:,None]*x).real,0).sum(axis=0)
    z=coef[:,None]*np.exp((mask@arg)[:,None]+K[:,None]*x-shift)
    tau=z.sum(axis=0)
    need(np.min(abs(tau))>0,'nonzero')
    z/=tau
    def val(l):
        return l@z
    d=val(U)
    if not full:
        return 2*d.imag
    f=val(G)
    l=val(K)
    w=tau/tau.conj()
    r=val(G*G-K*K)-f*f+l*l-(w.conj()**2-1)/4
    return dict(S=w.imag,C=w.real,tT=2*f.imag,n3=2*d.imag,
                rho=2*(val(U*K)-l*d).real,j=-2*(val(U*G)-f*d).real,
                residual=norm(r))


def frame(R,n):
    x=np.arange(-2*n*R,2*n*R+1)/(2*n)
    d=sheet(data('one',[(.6,0.)]),0.,x,True)
    H=np.zeros((len(x),3,3))
    H[:,2,0]=d['S']
    H[:,2,1]=d['tT']
    H[:,0,2]=-d['S']
    H[:,1,2]=-d['tT']
    Q=np.zeros((len(x)//2+1,3,3))
    Q[0]=np.eye(3)
    h=1/n
    for i in range(len(Q)-1):
        q=Q[i]
        m=q@H[2*i]
        l=(q+.5*h*m)@H[2*i+1]
        r=(q+.5*h*l)@H[2*i+1]
        u=(q+h*r)@H[2*i+2]
        Q[i+1]=q+h/6*(m+2*l+2*r+u)
    a=.6
    b=.8
    N=Q[:,:,0]
    V=a*d['C'][::2,None]*Q[:,:,1]
    Y=a/b*d['S'][::2,None]*Q[:,:,2]
    def dot(l,r):
        return (l*r).sum(axis=1,keepdims=True)
    D=(1+dot(Y,Y))*(1-dot(V,V))+dot(V,Y)**2
    need(np.min(D)>0,'det')
    Pi=((1+dot(Y,Y))*V-dot(V,Y)*Y)/np.sqrt(D)
    Ly=-((1-dot(V,V))*Y+dot(V,Y)*V)/np.sqrt(D)
    rho=1-b/a*np.cross(N,Pi)[:,2]
    j=-np.cross(N,Ly)[:,2]/a
    mass=h*(rho.sum()-.5*(rho[0]+rho[-1]))
    errors=dict(height=norm(N[:,2]-d['n3'][::2]),density=norm(rho-d['rho'][::2]),
                flux=norm(j-d['j'][::2]),end=norm(Q[-1]-np.eye(3)),
                det=norm(np.sqrt(D[:,0])-(b*b+a*a*d['S'][::2]**2)/b),
                sumerr=float(abs(mass-4*(1/.6+.6))))
    return dict(R=R,n=n,mass=float(mass),Dmin=float(D.min()),res=d['residual'],
                error=max(errors.values()),**errors)


def offset(pair,T,h,sign,n):
    u=np.arange(-20*n,20*n+1)/n
    x=u+sign*omega(h)*(T-(0 if h==.6 else 80))
    w=sheet(pair,T,x)**2
    w[[0,-1]]*=.5
    return float(u@w/w.sum())


def scan():
    shots={s:data(s,[(.6,0.),(.8,80.)]) for s in ('empty','A','B','C','other')}
    output=[]
    for t in (600,750):
        for n in (8,16):
            for h in hs:
                for sign in (-1,1):
                    for name,pair in shots.items():
                        inp=offset(pair,-t,h,sign,n)
                        out=offset(pair,t,h,sign,n)
                        if name=='empty':
                            base=out
                        goal=sign*4*h*sum(atanh(h*k) for k in sets[name])
                        output.append(dict(name=name,t=t,n=n,h=h,sign=sign,incoming=inp,
                                           out=out,base=base,dx=out-base,ref=goal))
    return output


def recover(rows,name):
    sel=[r for r in rows if r['name']==name and r['sign']==1 and r['t']==750 and r['n']==16]
    h=np.array([r['h'] for r in sel])
    g=np.exp(np.array([r['dx'] for r in sel])/(2*h))
    s,p=np.linalg.solve(np.column_stack([h*(1+g),h*h*(1-g)]),g-1)
    ans=np.sort(np.roots([1,-s,p]))
    need(np.isrealobj(ans),'inverse')
    return dict(name=name,k1=float(ans[0]),k2=float(ans[1]),error=norm(ans-sets[name]))


def center(T,L,done):
    x=np.linspace(-4,4,129)
    full=sheet(data('A',[(.6,0),(.8,L)]),T,x)
    isolated=data('A',[],done)
    m=sheet(isolated,T,x,True)
    m2=sheet(isolated,T+10*pi,x,True)
    before=sheet(data('A',[]),T,x)
    phase=3*sum(angle(.6,h) for h in done)-4*sum(angle(.8,h) for h in done)
    return dict(T=T,L=L,cleared=norm(full-m['n3']),unchanged=norm(full-before),
                relative=float(abs(np.exp(1j*phase)-1)),
                repeat=max(norm(m[k]-m2[k]) for k in ('n3','rho')))


def tail():
    k=.6
    w=omega(k)
    h=.8
    v=omega(h)
    P=k+1j*w
    r=complex((1-v)/h)
    rows=[]
    for T0 in [100.,110.]:
        vals=[]
        for first in [False,True]:
            def build(L):
                return data('one',([(.6,0.)] if first else [])+[(h,L)])
            p,c=build(80.)
            i=len(p)-1  # data appends the left member first, the right member last
            def output(c):
                ce=c[i]
                for l,q in enumerate(p):
                    if l!=i and (l<2 or (q.imag==0 and q.real>1)):
                        ce*=A(p[i],q)
                return -h*np.log(abs(ce))
            L=80.+(output(c)+80*v)/v
            p,c=build(L)
            need(abs(output(c)+80*v)<1e-10,'line')
            post=data('one',[],([.6] if first else [])+[h])
            passes=(p[2:],np.array([a*A(q,p[0])*A(q,p[1]) for a,q in zip(c[2:],p[2:])]))
            B=A(P,r)
            W=1/(post[1][0]*A(P,P.conjugate()))
            coeff=W*(1/k-h)*(1/B-1)
            t=T0+np.arange(64)*(2*pi/w)/64
            mixed=[]
            for T in t:
                x=np.array([v*(T-80)])
                y,z,bg=(sheet(d,T,x)[0] for d in [(p,c),post,passes])
                mixed.append((y-bg-z)*np.exp(k*x[0]))
            phase=np.exp(1j*w*t)
            error=norm(mixed-2*(coeff*phase.conj()).real)
            vals.append(np.mean(mixed*phase))
            rows.append(dict(start=T0,first=int(first),L=float(L),amplitude=float(abs(vals[-1])),
                             re=float(vals[-1].real),im=float(vals[-1].imag),residual=error))
        rat=vals[1]/vals[0]
        for a in rows[-2:]:
            a.update(real=float(rat.real),imag=float(rat.imag))
    return rows


def compute():
    rows=scan()
    return dict(tails=tail(),frame=[frame(R,n) for R in [36,48] for n in [16,32,64]],
                scan=rows,inverse=[recover(rows,name) for name in ('A','C')],
                core=[center(40,80,[.6]),center(60,120,[.6]),center(160,80,hs)])


def audit(d):
    f=d['frame']
    need([len(d[k]) for k in ('frame','scan','inverse','core')]==[6,80,2,3],'layout')
    for i,r in enumerate(f):
        need(r['Dmin']>0 and r['res']<1e-9 and
             r['error']==max(r[k] for k in ('height','density','flux','end','det','sumerr')),'direct')
        if r['n']==64:
            need(r['error']<2e-6,'map')
        if r['R']==48 and r['n']>16:
            need(r['error']<max(f[i-1]['error']/5,1e-9),'order')
    need(abs(f[2]['mass']-f[5]['mass'])<2e-6,'radius')
    by={(r['name'],r['t'],r['n'],r['h'],r['sign']):r['dx'] for r in d['scan']}
    need(len(by)==80,'keys')
    errors=[]
    for r in d['scan']:
        name,t,n,h,sign=[r[k] for k in ('name','t','n','h','sign')]
        errors.extend([abs(r['incoming']),abs(r['dx']-r['ref']),
                       abs(r['dx']-by[name,t,24-n,h,sign])])
        if name=='A':
            errors.append(abs(r['dx']-by['other',t,n,h,sign]))
            need(sign*(r['dx']-by['B',t,n,h,sign])>.1,'equal price')
    need(max(errors)<2e-6,'shifts')
    for r in d['inverse']:
        need(norm(np.array([r['k1'],r['k2']])-sets[r['name']])<1e-4 and
             r==recover(d['scan'],r['name']),'inverse')
    for r in d['core']:
        need(r['cleared']<.002 and r['repeat']<1e-10,'late')
        if r['T']<r['L']:
            need(r['unchanged']>.005 and r['relative']>.001,'phase')
    tails=d['tails']
    need(len(tails)==4,'tails')
    for i,r in enumerate(tails):
        need(r['amplitude']>.05,'mixed')
        if i>=2:
            need(r['residual']<min(.003,max(tails[i-2]['residual'],1e-5)),'decay')
            need(abs(complex(r['real'],r['imag'])-np.exp(-1j*angle(.6,.6)))<.005,'relative phase')
    return dict(frame=max(f[i]['error'] for i in [2,5]),scan=max(errors),
                inverse=max(r['error'] for r in d['inverse']),
                after=max(r['cleared'] for r in d['core']))


def mutations(d):
    for key,i,field,z in [('frame',5,'height',.2),('scan',6,'dx',-1.),
                          ('inverse',0,'k1',.1),('core',0,'relative',0.),('tails',3,'real',1.)]:
        b=deepcopy(d)
        b[key][i][field]=z
        if key=='tails':
            b[key][i]['imag']=0.
        yield b
