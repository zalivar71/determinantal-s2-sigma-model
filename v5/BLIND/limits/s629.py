from copy import deepcopy
import numpy as np

eta=np.diag([-1.,1.,1.,1.])


def tensor(d):
    g=eta+d @ d.swapaxes(-1,-2)
    D=-np.linalg.det(g)
    if np.min(D)<=0:
        raise ValueError('D')
    return D,eta-np.sqrt(D)[...,None,None]*np.linalg.inv(g),g


def jet(a,s):
    p=np.sum(a*a,axis=-1,keepdims=True)
    k=np.sum(s*s,axis=-1,keepdims=True)
    d=np.zeros(a.shape[:-1]+(4,2))
    d[...,0,:]=((1-k)*a+(1-p)*s)/(1-p*k)
    d[...,3,:]=(-(1+k)*a+(1+p)*s)/(1-p*k)
    return d


def jets():
    err=0.
    count=0
    for p in (0.,.013,.1):
        for k in (0.,.25,1.,4.):
            for angle in (0.,.43,np.pi/2,np.pi):
                a=np.sqrt(p)*np.array([1.,0.])
                s=np.sqrt(k)*np.array([np.cos(angle),np.sin(angle)])
                D,T,g=tensor(jet(a,s))
                e,S,Z=T[0,0],T[0,3],T[3,3]
                rr=(e+S)/2
                ll=(e-S)/2
                cp=(S+1)/(1+e)
                cm=(S-1)/(1+e)
                residual=[D-((1+p*k-2*a @ s)/(1-p*k))**2,
                          rr-p*(1+k)/(1-p*k),ll-k*(1+p)/(1-p*k),
                          cp-(1-k)/(1+k),cm-(p-1)/(1+p),
                          (S+Z)/2-cp*rr,(S-Z)/2-cm*ll]
                count+=1
                err=max(err,max(map(abs,residual)))
    full=0.
    for i,d in enumerate(([[0,0],[1,0],[0,0],[0,0]],
                          [[.41,-.43],[.71,.19],[.6,-.9],[-.65,.32]],
                          [[.12,.52],[1.3,-.93],[.71,.18],[1.4,.61]])):
        D,T,g=tensor(np.array(d,dtype=float))
        e,S,Z=T[0,0],T[0,3],T[3,3]
        C=np.linalg.det(g[1:3,1:3])
        for sig in (1,-1):
            rho=(e+sig*S)/2
            c=(S+sig*np.sqrt(C))/(1+e)
            missing=c*rho-(S+sig*Z)/2
            target=sig*((np.sqrt(C)-1)*rho+(C-1)/2)/(1+e)
            if not i and sig==1:
                static=missing
            full=max(full,abs(missing-target))
    return dict(count=count,plane=err,full=full,static=static)


def switch(t):
    x=np.clip(t,1e-4,1-1e-4)
    a=np.exp(-1/x)
    b=np.exp(-1/(1-x))
    return a/(a+b)


def acc(y,x):
    return np.r_[0.,np.cumsum((y[1:]+y[:-1])*.5*np.diff(x))]


def case(n,v,ortho,eps,Q):
    r=np.linspace(2.,4.,n+1)
    f=np.sin(np.pi*(r-3))*np.exp(1-1/np.maximum(1-(r-3)**2,1e-4))
    # Integrate the ramp on its own closed interval.
    x=np.linspace(0.,1.,n+1)
    rise=Q*np.trapezoid(switch(x)**2,x)
    c=1-ortho
    base=1-(v*f)**2
    limit=np.trapezoid(.25*f*f/base**1.5+.75*(v*c*f*f)**2/base**2.5,r)
    rows=[]
    for lam in (-eps,0.,eps):
        vel=f[:,None]*np.array([v+c*lam,ortho*lam])
        m=.5*(1/np.sqrt(1-np.sum(vel**2,axis=1))-1)
        M=acc(m,r)
        P=M[-1]
        if Q>1:
            # At crossing use any representative with the transported lengths.
            # Parallel launches use the actual signed equatorial derivatives.
            p=m/(1+m)
            a=vel*((1+p)*.5)[:,None]
            s=np.zeros_like(a)
            s[:,0]=np.sqrt(Q)
            D,T,g=tensor(jet(a,s))
            S,Z=T[:,0,3],T[:,3,3]
            weight=1/(Q-1)-m
            flatS=-Q
            flatZ=Q
            U=-np.trapezoid((S-flatS)*weight,r)
            J=np.trapezoid((Z-flatZ)*weight,r)
            right=-np.trapezoid(.5*(S+Z)*weight,r)
            t=10+(10-rise-r)/(Q-1)+M
            Ainc=acc(.5*(S+Z)[::-1],t[::-1])
            Binc=acc(-.5*(S-Z)[::-1],t[::-1])
            label=np.max(np.abs(4+t[::-1]-t[-1]-Ainc-Binc-r[::-1]))
            if not (np.all(np.diff(t)<0) and t[-1]>10.5 and t[0]<15):
                raise ValueError('window')
        else:
            t=15+3*x
            a=np.zeros_like(vel)
            s=np.zeros_like(vel)
            s[:,0]=np.sqrt(Q)*switch(17-t+P)
            D,T,g=tensor(jet(a,s))
            S,Z=T[:,0,3],T[:,3,3]
            q0=Q*switch(17-t)**2
            U=-np.trapezoid(S+q0,t)
            J=np.trapezoid(Z-q0,t)
            right=-np.trapezoid(.5*(S+Z),t)
            label=0.
        rows.append([P,U,J,right,label])
    data=np.array(rows)
    P,U,J,R=(data[2,:4]+data[0,:4])/2-data[1,:4]
    odd=(data[2,:4]-data[0,:4])/2
    expected=[5.,3.,1.] if Q>1 else [.25,.25,0.]
    err=np.max(abs(data[:,1:4]-data[:,:1]*expected))
    odd_err=np.max(abs(odd[1:]-odd[0]*np.array(expected)))
    return dict(n=n,v=v,cross=ortho,eps=eps,Q=Q,rise=rise,delta=P,odd=odd[0],
                limit=limit,rel=abs(P/eps**2/limit-1),U=U/P,J=J/P,R=R/P,
                label=max(data[:,4]),err=err,odd_err=odd_err,launches=rows,
                first=10.5-rise-.5*Q,last=15-rise-5*Q,pause=65-2*rise-6*Q)


def compute():
    return dict(jets=jets(),runs=[case(n,v,o,e,Q)
                for Q in (.25,4.) for v in (0.,.2) for o in (0,1)
                for e in (.04,.02,.01) for n in (512,1024,2048)])


def require(ok,key):
    if not ok:
        raise ValueError(key)


def audit(d):
    j=d['jets']
    require(j['count']==48 and max(abs(j['full']),abs(j['plane']))<2e-11
            and j['static']>.1,'jet')
    rows=d['runs']
    require(len(rows)==72,'inventory')
    ratio=shift=label=asym=0.
    for i,h in enumerate(rows):
        Q=h['Q']
        expected=(5.,3.,1.) if Q>1 else (.25,.25,0.)
        require(h['first']>4 and h['pause']>4
                and (h['last']<2 if Q>1 else h['last']>4),'cover')
        require(h['delta']>0 and max(h['err'],h['odd_err'])<2e-10,'balance')
        require((abs(h['odd'])<1e-13 if h['cross'] or not h['v'] else h['odd']>0),'odd')
        a=max(abs(h[k]-y) for k,y in zip('UJR',expected))
        ratio=max(ratio,a)
        require(a<2e-7,'ratio')
        if h['n']==2048:
            g=rows[i-1]
            diff=max(abs(h[k]-g[k]) for k in 'UJR')
            shift=max(shift,diff)
            require(diff<2e-7 and max(abs(h[k]-g[k]) for k in ('rise','delta'))<2e-10,'grid')
            label=max(label,h['label'])
            require(h['label']<2e-7 and (h['label']<1e-11 or 3*h['label']<=g['label']),'label')
            if h['eps']==.01:
                asym=max(asym,h['rel'])
                require(h['rel']<3e-4 and 3*h['rel']<=rows[i-3]['rel'],'limit')
    return dict(ratio=ratio,shift=shift,label=label,asym=asym)


def mutations(d):
    x=deepcopy(d)
    x['jets']['full']=x['jets']['static']
    yield x
    for key in ('J','R','label'):
        x=deepcopy(d)
        row=x['runs'][-1]
        row[key]={'J':-row['J'],'R':row['U'],'label':1.}[key]
        yield x
