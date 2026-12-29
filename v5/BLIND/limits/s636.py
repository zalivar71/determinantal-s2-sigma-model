from copy import deepcopy
import numpy as np


def shells(n):
    z,w=np.polynomial.legendre.leggauss(n)
    r=(1+z)/2
    g=-2*r*np.exp(1-1/(1-r*r))/(1-r*r)**2
    weights=np.pi*(w*r*r)[:,None]*w[None,:]
    kappa=(2*np.pi/3)*np.sum(w*r*r*g*g)

    def shell(x,v,t):
        slope=t*g[:,None]
        m=-v*slope*z[None,:]
        p=-m*slope*z[None,:]
        # Integrate the normalized stress energy without cancellation.
        H2m1=m*m+slope*slope+(m*slope)**2
        W=np.sum(weights*H2m1/(1+np.sqrt(1+H2m1)))
        P=np.sum(weights*p)
        Q=np.sum(weights*m)
        J=np.sum(weights*(x*p))
        return np.array([W,P,Q,J])

    rows=[]
    for R in (12,48,192):
        for t in (.2,.1,.05):
            left=shell(3,1,t)+shell(-3,-1,t)
            far=t*np.sqrt(3/R)
            right=shell(R,-1,far)+shell(-R,1,far)
            rows.append(dict(n=n,R=R,t=t,k=kappa,near=left[3],far=right[3],
                             Psum=left[1]+right[1],Qsum=left[2]+right[2],
                             W=right[0],ratio=right[0]/(4*kappa*far*far)))
    return rows


def blocks(rng):
    def draw(*shape):
        return rng.uniform(-1,1,shape)
    matrices=draw(6,10,11)
    basis=np.linalg.svd(matrices,full_matrices=True)[2][:,-1,:]
    err=np.max(abs(matrices @ basis[:,:,None]))
    s=basis*basis
    L=np.einsum('ijk,ij->ki',draw(6,11,6),s)
    J=np.einsum('ijk,ij->ki',draw(6,11,3),s)
    core=draw(3,6)
    target=draw(3)
    ideal=np.c_[np.eye(3),-np.eye(3)]
    result=[]
    for R in (100,1000,10000):
        A=np.block([[np.eye(6),L/R],[core,ideal+J/R]])
        b=np.r_[np.zeros(6),-target]
        last=3*np.ones(3)
        sol=np.linalg.solve(A[:,:9],b-A[:,9:]@last)
        result.append(dict(R=R,kernel=err,residual=max(abs(A @ np.r_[sol,last]-b)),
                           amin=min(sol[6:]),y=np.linalg.norm(sol[:6]),alpha=sol[6:].tolist()))
    return dict(rows=result,missing=np.linalg.solve(ideal[:,:3],-np.ones(3)).tolist())


def jet_checks(rng):
    rows=[]
    I=np.eye(2)
    for a in (0.,.6,.95):
        b=np.sqrt(1-a*a)
        err=0.
        lower=1e10
        for scale in np.geomspace(.01,30,128):
            G=rng.normal(size=(2,3))*scale
            m=rng.normal(size=2)*scale
            K=np.array([np.sqrt(1-rng.uniform(-1,1)**2),0.])
            C=I+G @ G.T
            H=np.sqrt(np.linalg.det(C)+m @ C @ m)
            V=C @ m/H
            d=np.linalg.det(C)/H
            lam=d*np.linalg.inv(C-np.outer(V,V))
            U=G.T @ lam @ G
            w=H-a*(K @ m)-b
            h=np.sqrt(1+m @ m)
            B2=np.linalg.det(G @ G.T)
            observed=2*w-np.trace(U)
            predicted=2*(h-a*(K @ m)-b)+((H-h)**2-B2)/H
            trace=(np.sum(G*G)+2*B2+np.sum((G.T @ m)**2))/H
            err=max(err,abs(predicted-observed)/(1+H),abs(np.trace(U)-trace)/(1+H))
            lower=min(lower,observed/(1+H))
        rows.append(dict(a=a,error=err,lower=lower))
    return rows


def edge_checks(rng):
    rows=[]
    for a in (.6,.95):
        b=np.sqrt(1-a*a)
        err=change=0.
        lower=1e10
        for i in range(129):
            n=rng.uniform(-.02,.02)
            X=rng.uniform(-.02,.02,(2,2))
            Z=rng.uniform(-.02,.02,2)
            if i==128:
                n,X,Z=0.,np.zeros((2,2)),np.array([.01,0.])
            K=np.array([np.sqrt(1-n*n),0.])
            def reduced(t):
                C=np.eye(2)+X @ X.T+t*t*np.outer(Z,Z)
                V=a*K-t*b*Z
                return np.sqrt(np.linalg.det(C-np.outer(V,V)))
            V=a*K-b*Z
            C=np.eye(2)+X @ X.T+np.outer(Z,Z)
            d=reduced(1)
            m=np.linalg.det(C)*np.linalg.solve(C,V)/d
            H=np.sqrt(np.linalg.det(C)+m @ C @ m)
            Uzz=d*(Z @ np.linalg.solve(C-np.outer(V,V),Z))
            value=H-a*(K @ m)-b-Uzz
            observed=[d-b-(reduced(1+s)-reduced(1-s))/(2*s) for s in (1e-4,5e-5)]
            err=max(err,abs(value-observed[1]))
            change=max(change,abs(observed[0]-observed[1]))
            if i<128:
                lower=min(lower,value/(n*n+np.sum(X*X)))
            else:
                null=abs(value)
        rows.append(dict(a=a,error=err,change=change,ratio=lower,null=null))
    return rows


def compute():
    rng=np.random.default_rng(636)
    return dict(shells=[shells(n) for n in (48,96,192)],blocks=blocks(rng),
                jets=jet_checks(rng),edge=edge_checks(rng))


def require(x,label):
    if not x:
        raise ValueError(label)


def audit(d):
    require([len(x) for x in d['shells']]==[9]*3,'shells')
    exact=0.
    grid=0.
    for r,s in zip(*d['shells'][-2:]):
        p=6*s['k']*s['t']**2
        require(s['near']>0 and s['far']<0,'moment')
        exact=max(exact,abs(s['near']-p),abs(s['far']+p),abs(s['Qsum']),abs(s['Psum']))
        grid=max(grid,abs(r['k']-s['k']),abs(r['ratio']-s['ratio']))
        require(abs(s['W']-s['ratio']*4*s['k']*s['t']**2*3/s['R'])<1e-12,'price')
    require(exact<2e-9 and grid<2e-8,'precision')
    for i in (0,3,6):
        r,s=d['shells'][-1][i+1:i+3]
        require(abs(s['ratio']-1)<max(1e-9,abs(r['ratio']-1)/3),'slope')
    require(len(d['blocks']['rows'])==3 and max(d['blocks']['missing'])<0,'rank')
    for r in d['blocks']['rows']:
        require(r['amin']>0 and min(r['alpha'])>0 and r['y']<100/r['R'],'weights')
        require(max(r['kernel'],r['residual'])<1e-10,'solution')
    require(len(d['jets'])==3 and len(d['edge'])==2,'jet count')
    for r in d['jets']:
        require(r['error']<2e-8 and r['lower']>=-2e-8,'trace')
    for r in d['edge']:
        require(max(r['error'],r['change'])<2e-8 and r['ratio']>0 and r['null']<1e-10,'edge')
    return dict(exact=exact,grid=grid)


def mutations(d):
    for i in range(4):
        t=deepcopy(d)
        if i==0:
            t['shells'][-1][-1]['near']=0.
        if i==1:
            t['shells'][-1][-1]['W']=t['shells'][-1][2]['W']
        if i==2:
            t['blocks']['rows'][0]['alpha'][0]=-1
        if i==3:
            t['edge'][0]['ratio']=-1.
        yield t
