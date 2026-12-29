from copy import deepcopy
import numpy as np


def mesh(n,breaks):
    x,w=np.polynomial.legendre.leggauss(n)
    pairs=list(zip(breaks,breaks[1:]))
    return (np.concatenate([(a+b+(b-a)*x)/2 for a,b in pairs]),
            np.concatenate([w*(b-a)/2 for a,b in pairs]))


def cutoff(s):
    t=np.clip(2*s-2,1e-5,1-1e-5)
    a=np.exp(-1/t)
    b=np.exp(-1/(1-t))
    return b/(a+b),-2*(b/(a+b))*(a/(a+b))*(t**-2+(1-t)**-2)


def static(n):
    z,wz=mesh(n,[0.,np.sqrt(2.),np.sqrt(3.)])
    q,wq=mesh(n,[0.,1.,1.5])
    z=z[:,None]
    s=.5*z*z
    volume=4*np.pi*np.outer(wz,wq)
    c,dc=cutoff(s)
    f,df=cutoff(q)
    u=s*c*f
    uz=z*(c+s*dc)*f
    radial2=2*q*(s*c*df)**2
    h=np.sqrt(1+uz**2+radial2)
    E=np.sum(volume*(h-1))
    I=np.sum(volume*uz**2/h)
    Ix=np.sum(volume*.5*radial2/h)
    trace=np.sum(volume*((uz**2+radial2)/h+3*(1-h)))
    marker=np.sum(volume*2*np.sin(u/2)**2)
    return dict(n=n,E=E,I=I,Ix=Ix,trace=trace,ratio=E/min(I,Ix),marker=marker)


def patch(n,base,eps,scale):
    I=base['I']
    q,wq=mesh(n,[0.,.5])
    t=1-2*q
    c=np.exp(1-1/t)
    cq=-2*c/t**2
    E=P=fit=arrow=F=direct=kernel=0.
    for centre,factor,sign in ((.25,1,1),(.75,scale,-1)):
        width=.125/factor
        z,wz=mesh(n,[np.sqrt(2*(centre-width)),np.sqrt(2*(centre+width))])
        z=z[:,None]
        s=z**2/2
        t=1-((s-centre)/width)**2
        ts=-2*(s-centre)/width**2
        b=sign*factor*np.exp(1-1/t)
        bs=b*ts/t**2
        bss=b*((ts/t**2)**2-2/(width*t)**2-2*ts**2/t**3)
        w=b*c
        wz1=z*bs*c
        wzz=(bs+z**2*bss)*c
        p=eps*w
        pz=eps*wz1
        pzz=eps*wzz
        volume=4*np.pi*np.outer(wz,wq)
        h=np.sqrt(1+z**2)
        W=1/h
        Wz=-z/h**3
        hz=z/h
        U=np.sqrt(1+p**2)
        v=h*p/U
        vz=hz*p/U+h*pz/U**3
        vzz=p/(U*h**3)+2*hz*pz/U**3+h*(pzz/U**3-3*p*pz**2/U**5)
        grad=2*q*(h*eps*b*cq/U**3)**2
        acc=(1-v*v+2*v*z*vz)/h**2
        az=2*z*(vz*vz+v*vzz-acc)/h**2
        # The transverse divergence term is integrated by parts at fixed z.
        jerk=(2*v*(vz**2+2*grad)+2*v*z*az-2*v*acc+(1-v*v)*vzz)/h**2
        F+=np.sum(volume*(W*z*jerk-3*Wz*v*acc))
        P-=np.sum(volume*p*z)
        E+=np.sum(volume*h*(U-1))
        fit-=np.sum(volume*W*z*v)/I
        arrow+=np.sum(volume*z*np.sin(s)*v)/base['marker']
        v1=h*w
        v1zz=w/h**3+2*hz*wz1+h*wzz
        a=1/h**2
        j1=v1zz/h**2+(-2*a**2-4*z*z/h**6)*v1
        direct-=np.sum(volume*(W*z*j1-3*Wz*v1*a))/(6*I)
        kernel-=np.sum(volume*z*(s-4/3)/(1+2*s)**3*w)/I
    return dict(n=n,eps=eps,scale=scale,E=base['E']+E,P=P,work=P/(base['E']+E),
                fit=fit,arrow=arrow,B=kernel,direct=direct,cubic=-F/(6*eps*I),
                err=abs(-F/(6*eps*I)-kernel))


def hessian(s,axis):
    b=np.eye(2)[axis]
    z=np.array([s,0.])
    def grad(x):
        r=np.sqrt(1+x @ x)
        return b/r-x*(b @ x)/r**3
    step=1e-5
    H=np.array([(grad(z+u*step)-grad(z-u*step))/(2*step) for u in np.eye(2)])
    h=np.sqrt(1+s*s)
    return dict(s=s,axis=axis,first=H[0,0]*h**3,second=H[1,1]*h,mixed=H[0,1])


def compute():
    static_rows=[static(n) for n in (32,64,128,256)]
    return dict(base=static_rows,rows=[patch(g['n'],g,e,j)
                   for g in static_rows for j in (1,2) for e in (.1,.05,.025)],
                matrices=[hessian(s,i) for s in (.4,1.3) for i in (0,1)])


def need(x,key):
    if not x:
        raise ValueError(key)


def audit(d):
    base,r,m=d['base'],d['rows'],d['matrices']
    need((len(base),len(r),len(m))==(4,24,4),'inventory')
    g,b=base[-1],base[-2]
    need(min(g['I'],g['Ix'],g['E'])>0 and g['I']+2*g['Ix']<=2*g['E']
         and g['ratio']>=1.5,'trace bound')
    trace_error=abs(g['I']+2*g['Ix']-3*g['E']-g['trace'])/(1+abs(g['trace']))
    need(trace_error<2e-8,'trace identity')
    grid=max(abs(g[t]-b[t])/(1+abs(g[t])) for t in ('I','Ix','E'))
    for i,x in enumerate(r[-6:]):
        old=r[-12+i]
        grid=max(grid,*(abs(x[t]-old[t])/(1+abs(x[t])) for t in ('E','B')))
        need(abs(x['P'])<2e-10 and x['E']>g['E'],'integrals')
        if x['scale']==1:
            grid=max(grid,*(abs(x[t]-old[t])/(1+abs(x[t])) for t in ("direct","cubic")))
            need(abs(x['fit'])<2e-10 and x['arrow']<0,'positions')
            need(x['B']>0 and abs(x['B']-x['direct'])/(1+x['B'])<2e-8,'kernel')
        else:
            need(abs(x['fit'])>1e-13,'width')
    need(grid<2e-8,'grid')
    a=r[-4]
    need(a['err']<1e-9 or 3*a['err']<r[-5]['err'],'cubic')
    ratio=abs(r[-2]['fit']/r[-1]['fit'])
    need(7<ratio<9,'amplitude')
    for x in m:
        s,i=x['s'],x['axis']
        y=-(1-i)*s/(1+s*s)
        need(max(abs(x['first']-3*y),abs(x['second']-y),
                 abs(x['mixed']+i*s/(1+s*s)**1.5))<2e-7,'Hessian')
    return dict(trace=trace_error,grid=grid,ratio=ratio)


def mutations(d):
    x=deepcopy(d)
    x['base'][-1]['trace']=0.
    yield x
    x=deepcopy(d)
    x['rows'][-4]['cubic']*=-1
    row=x['rows'][-4]
    row['err']=abs(row['cubic']-row['B'])
    yield x
    x=deepcopy(d)
    x['rows'][-1]['fit']=0.
    yield x
    x=deepcopy(d)
    x['matrices'][0]['first']=x['matrices'][0]['second']
    yield x
