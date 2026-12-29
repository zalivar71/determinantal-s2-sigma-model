from copy import deepcopy
import numpy as np


def need(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def dot(x,y):
    return (x*y).sum(axis=-1)


def scale(s,x):
    return np.asarray(s)[...,None]*x


def current(n,U,Y,a):
    b=np.sqrt(1-a*a)
    D=(1+dot(Y,Y))*(1-dot(U,U))+dot(Y,U)**2
    need(np.min(D)>0,'graph')
    sd=np.sqrt(D)
    H=(1+dot(Y,Y))/sd
    Pi=scale(H,U)-scale(dot(Y,U)/sd,Y)
    LY=-scale((1-dot(U,U))/sd,Y)-scale(dot(U,Y)/sd,U)
    p=-dot(Pi,Y)
    w=H-a*np.cross(n,Pi)[...,2]-b
    F=p-a*np.cross(n,LY)[...,2]
    return w/H,F-p/H*w,a*np.cross(U,Y)[...,2]/H,H,p,D


def gpair(k,t):
    c=np.sqrt(abs(k*k-1))
    if k==1:
        return t,1.
    sine,cosine=(np.sin,np.cos) if k<1 else (np.sinh,np.cosh)
    return k*sine(c*t)/c,k*cosine(c*t)


def exact(k,t,x):
    g,gp=gpair(k,t)
    d=np.tanh(k*x)
    h=1/np.cosh(k*x)
    m=g*h
    C=(1-m*m)/(1+m*m)
    S=2*m/(1+m*m)
    R=d*d*S*S+h*h*(1+C)
    F=S*d*(2*gp*h/(1+m*m))/k
    G=-d*S*S*C/k
    return R,F,G,.5*(1+d/(1+m*m))


def frame(k,steps):
    a=.6
    b=np.sqrt(1-a*a)
    T=2.3
    h=.32/steps
    x=np.linspace(-2,2,17)
    xx=(x[:,None]+h*np.arange(-2,3)).ravel()
    f=4*np.arctan(np.exp(k*xx))
    n=np.zeros((len(f),3))
    n[:,0]=1
    E=np.column_stack([np.zeros_like(f),np.cos(f),np.sin(f)])
    state=np.stack([n,E,np.cross(n,E)])

    def rhs(t,state):
        n,E,A=state
        theta=2*np.arctan(gpair(k,t)[0]/np.cosh(k*xx))
        C=np.cos(theta)[:,None]
        tx=(-k*np.tanh(k*xx)*np.sin(theta))[:,None]
        return np.stack([C*E,-C*n+tx*A,-tx*E])

    dt=T/steps
    for i in range(steps):
        t=i*dt
        m=rhs(t,state)
        l=rhs(t+dt/2,state+dt*m/2)
        r=rhs(t+dt/2,state+dt*l/2)
        u=rhs(t+dt,state+dt*r)
        state+=dt/6*(m+2*l+2*r+u)
    gram=np.einsum('ijk,ljk->jil',state,state)
    n=state[0].reshape(len(x),5,3)
    Y=(a/b)*(n[:,0]-8*n[:,1]+8*n[:,3]-n[:,4])/(12*h)
    U=a*rhs(T,state)[0,2::5]
    rho,j,G,H,p,D=current(n[:,2],U,Y,a)
    ref=exact(k,T,x)
    e=[err(v-ref[i]) for i,v in enumerate([rho/a**2,j/a**2,G/a**3])]
    return dict(k=k,steps=steps,dr=e[0],df=e[1],dg=e[2],error=max(e),
                gram=err(gram-np.eye(3)),Dmin=float(min(D)))


def cycle(k,L,nt):
    omega=np.sqrt(1-k*k)
    t=np.arange(nt)[:,None]*np.pi/(omega*nt)
    x=np.linspace(0,L,L*(nt//4)+1)
    R,F,G,M=exact(k,t,x)
    w=np.ones_like(x)
    w[1:-1:2]=4
    w[2:-1:2]=2
    conv=-np.sum(G.mean(axis=0)*w)*x[1]/3
    side=.5*np.mean(R[:,0]-R[:,-1])
    return dict(k=k,L=L,nt=nt,conv=float(conv),balance=float(side),
                top=float(G.max()),bottom=float(G.min()),net=err(F[:,-1].mean()),
                keep=float((2*M[:,-1]-1).min()),omega=float(omega),
                passes=int(np.floor(2*L*omega/np.pi))+1)


def travel(k,t):
    nu=np.sqrt(k*k-1)
    v=nu/k
    z=np.log(2*t) if k==1 else v*t+np.log(k/nu)/k
    y=np.linspace(-2,2,41)
    R,F,G,M=exact(k,t,z+y)
    ref=1/np.cosh(k*y)**2
    profile=max(err(R-ref),err(F-v*ref),err(G+np.tanh(k*y)*ref/k))
    slow=2*exact(k,t,1.)[3]-1
    fast=M[30]-M[10]
    R0,_,G0,_=exact(k,t,z+4)
    slope=abs(2*G0/((1-v*v)*R0))
    return dict(k=k,t=t,center=float(z),v=float(v),fixed=float(slow),
                moving=float(fast),profile=profile,slope=float(slope))


def jets():
    rng=np.random.default_rng(614)
    def unit(x):
        return scale(1/np.sqrt(dot(x,x)),x)
    n=unit(rng.normal(size=(4096,3)))
    d=rng.uniform(-.85,.99,(2,len(n)))
    ok=d.sum(axis=0)>.6
    n=n[ok]
    dp,dm=d[:,ok]
    a=rng.choice([0.,.1,.6,.93],size=len(n))
    b=np.sqrt(1-a*a)
    def tan(d):
        return scale(np.sqrt(1-d*d),unit(np.cross(n,rng.normal(size=n.shape))))
    up,um=tan(dp),tan(dm)
    J,V=(dp+dm)/2,(dm-dp)/2
    Y=scale(.5/J,um-up)
    U=(um+up)/2-scale(V,Y)
    r,f,G,H,p,D=current(n,U,Y,a)
    plus=1-b*dp-a*np.cross(n,up)[:,2]
    minus=1-b*dm-a*np.cross(n,um)[:,2]
    c2=1-np.minimum(dp*dp,dm*dm)
    return dict(count=len(a),negative=int((np.minimum(dp,dm)<0).sum()),
                zero=int((a==0).sum()),Dmin=float(D.min()),
                over=float(np.max(G*G-c2*(r*r-f*f))),
                low=float(np.min(r-abs(f))),
                error=max(err(r+f-plus),err(r-f-minus),err(H*J-1),err(p*J-V),
                          err(G-.5*a*np.cross(up,um)[:,2])))


def phase():
    x=np.linspace(-.99,.99,101)
    psi=.2*np.exp(-1/(1-x*x))
    s=-2*x*psi/(1-x*x)**2
    n=np.stack([np.cos(psi),np.sin(psi),x*0],axis=1)
    K=np.cross([0,0,1],n)
    rows=[]
    for a in [0.,.6,.93]:
        b=np.sqrt(1-a*a)
        r,f,G,H,p,D=current(n,scale(a-b*s,K),scale(s,K),a)
        rows.append(dict(a=a,wmax=float(max(r*H)),Dmin=float(min(D)),
                    error=max(err(r*H-s*s/(b+a*s)),err(f-r),err(G),err((p+1)/H-b))))
    return rows


def compute():
    a=.6
    b=np.sqrt(1-a*a)
    obs=[]
    for beta in [0.,-.4,.4]:
        speed=-beta*(1-b)/(1/b-1)
        obs.append(dict(beta=beta,speed=float(speed),old=float(max(0,1-abs(speed)*24/(8*b)))))
    return dict(frames=[frame(k,n) for k in [.8,1.,1.25] for n in [40,80,160]],
                periods=[cycle(k,L,nt) for k in [.6,.8] for L in [4,8,16] for nt in [128,256]],
                windows=[travel(k,t) for k,times in [(1.,[256,1024]),(1.25,[16,24])] for t in times],
                jets=jets(),phase=phase(),observers=obs)


def audit(d):
    need([len(d[k]) for k in ('frames','periods','windows','phase','observers')]==[9,12,4,3,3],'layout')
    for i,row in enumerate(d['frames']):
        need(row['Dmin']>0 and row['error']==max(row[s] for s in ('dr','df','dg')),'direct')
        if i%3:
            need(row['error']<max(1e-9,d['frames'][i-1]['error']/6),'refinement')
        if i%3==2:
            need(max(row['error'],row['gram'])<2e-6,'map')
    for i,r in enumerate(d['periods']):
        k,L=r['k'],r['L']
        z=k*L
        keep=np.tanh(z)/(1+(k/r['omega']/np.cosh(z))**2)
        need(abs(keep-r['keep'])<1e-12 and r['keep']>0 and r['passes']*np.pi/r['omega']>2*L,'residents')
        need((r['top']>1e-8)==(k==.8) and r['bottom']<0,'reversal')
        need(abs(r['balance']-r['conv'])<2e-6 and r['net']<1e-12,'transfer')
        if i%2:
            need(abs(r['conv']-d['periods'][i-1]['conv'])<2e-6,'mesh')
        if L==16:
            need(abs(r['conv']-r['omega'])<2e-6,'radius')
    def limit(r):
        return max(abs(r['fixed']),abs(r['moving']-.5*np.tanh(r['k'])),r['profile'])
    for i,r in enumerate(d['windows']):
        need(abs(r['v']-np.sqrt(1-1/r['k']**2))<1e-13,'speed')
        if i%2:
            need(limit(r)<min(.003,max(1e-10,limit(d['windows'][i-1]))) and
                 abs(r['slope']-2*r['k'])<.02,'late')
    j=d['jets']
    need(j['count']>=500 and min(j['negative'],j['zero'],j['Dmin'])>0 and
         max(j['over'],-j['low'],j['error'])<1e-9,'jets')
    for r in d['phase']:
        need(r['Dmin']>0 and r['wmax']>0 and r['error']<1e-10,'edge')
    for r in d['observers']:
        need(abs(r['speed']+.8*r['beta'])<1e-12 and r['old']==int(r['beta']==0),'observer')
    return dict(max_last=max(r['error'] for r in d['frames'][2::3]),
                max_balance=max(abs(r['conv']-r['balance']) for r in d['periods']),
                max_late=max(limit(r) for r in d['windows'][1::2]))


def mutations(d):
    for name,i,key,val in [('periods',1,'conv',-1.),('windows',3,'v',0.),
                           ('frames',2,'error',1.),('observers',1,'old',1.)]:
        b=deepcopy(d)
        b[name][i][key]=val
        yield b
