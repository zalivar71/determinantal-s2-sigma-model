from math import sqrt,sin,cos,pi
from copy import deepcopy
import numpy as np
from numpy.polynomial.legendre import leggauss

eta=np.diag([-1.,1.,1.,1.])
O,c,R=-.6,.24,1.2


def require(cond,key):
    if not cond:
        raise ValueError(key)


def rhs(r,Y):
    f,p=Y
    s=sin(f)
    L=1/r**2-O**2
    M=1+L*s*s
    return np.array([p,(1+p*p)*(L*s*cos(f)/M-p*(1/r-s*s/(r**3*M)))])


def profile(h):
    d3=-c**3/12-O*O*c*(1-c*c)/8
    Y=np.array([c*h+d3*h**3,c+3*d3*h*h])
    rows=[(0.,c),Y]
    for i in range(1,round(R/h)):
        x=i*h
        a=rhs(x,Y)
        b=rhs(x+h/2,Y+a*h/2)
        d=rhs(x+h/2,Y+b*h/2)
        e=rhs(x+h,Y+d*h)
        Y=Y+(h/6)*(a+2*b+2*d+e)
        rows.append(Y)
    return np.array(rows).T


def boost(axis,u):
    gamma=1/sqrt(1-u*u)
    A=np.eye(4)
    A[0,0]=A[axis,axis]=gamma
    A[axis,0]=A[0,axis]=u*gamma
    return A


def layer(h):
    f,p=profile(h)
    r=np.arange(len(f))*h
    s=np.sin(f)
    g=np.divide(s,r,out=np.full_like(s,c),where=r>0)
    ell=np.sqrt((1+g*g-O*O*s*s)/(1+p*p))
    def integ(x):
        return 4*pi*h*(np.sum(r[1:-1]*x[1:-1])+.5*r[-1]*x[-1])
    volume=2*pi*R*R
    a1=abs(O)*sqrt(integ(s*s)/volume)
    # Derivatives in the original three target coordinates at azimuth zero.
    P=np.zeros((len(f),4,3))
    P[:,0,1]=O*s
    P[:,1,0]=p*np.cos(f)
    P[:,1,2]=-p*s
    P[:,2,1]=g
    metric=eta+P @ P.transpose(0,2,1)
    D=-np.linalg.det(metric)
    B=np.sqrt(D)[:,None,None]*np.linalg.inv(metric)
    full=-B
    U=full[:,1:,1:]+np.sqrt(D)[:,None,None]*np.eye(3)
    K=integ(ell*p*p+g*g/ell)/2
    radial=integ((full[:,1,1]+full[:,2,2])/2)
    axial=integ(full[:,3,3])
    energy=integ(full[:,0,0])
    Y=np.diag([energy,radial,radial,axial])
    response=[]
    errors=[]
    u=.02
    gamma=1/sqrt(1-u*u)
    for i in (1,2,3):
        moment=[]
        for t in (u,-u):
            M=boost(i,t)
            moment.append((M @ Y @ M.T)[0,i]/gamma)
            if i==3:
                F=M @ full @ M.T
                errors.append(max(abs(F[:,3,3]+np.sqrt(D)-t*F[:,0,3])))
        response.append((moment[0]-moment[1])/(2*u*gamma))
        errors.append(abs(response[-1]-energy-Y[i,i]))
    errors.extend([max(abs(U[:,0,0]-p*p*ell)),max(abs(U[:,1,1]-g*g/ell)),
                   max(abs(full[:,1,1]+ell)),max(abs(full[:,2,2]+ell+ell*p*p-g*g/ell))])
    data=[]
    for a in (a1,.6):
        b=sqrt(1-a*a)
        flat=radial+b*volume
        axis=axial+b*volume
        E=energy-volume/b
        wall=b-ell[-1]
        A=volume*wall
        gap=max(abs(flat-A),abs(axis-A+K))
        data.append(dict(a=a,E=E,wall=wall,A=A,flat=flat,axis=axis,gap=gap,
                    extra=a*a*volume/b,mx=response[0],mz=response[2],
                    check=max(abs(response[0]-E-a*a*volume/b-flat),
                              abs(response[2]-E-a*a*volume/b-axis))))
    w=full[:,0,0]-.6*O*s*s/ell-.8
    j=1.2*s*g/ell
    left=round(.4/h)
    def band(x):
        return 4*pi*h*(np.sum(r[left+1:-1]*x[left+1:-1])+
                       .5*(r[left]*x[left]+r[-1]*x[-1]))
    period=max(2*pi*r[left:]*w[left:]/j[left:])
    mass=band(w)
    return dict(h=h,K=K,det=min(D),algebra=max(errors),data=data,
                band=dict(H=period,W=mass,bound=mass*(2*pi*.4/period)**2,
                          observed=band(j*j/w),space=2*band(U[:,0,0]+U[:,1,1]),
                          time=2*band((O-.6)**2*s*s/ell)))


def jets():
    rng=np.random.default_rng(648)
    samples=[]
    groups=[]
    accum=np.zeros((3,3))
    for i,scale in enumerate(np.geomspace(.01,100.,128)):
        a=(0.,.6,.95)[i%3]
        b=sqrt(1-a*a)
        f=rng.uniform(-pi/2,pi/2)
        K=np.array([0.,cos(f)])
        G=rng.normal(size=(2,3))*scale
        P=rng.normal(size=2)*scale
        C=np.eye(2)+G @ G.T
        det=np.linalg.det(C)
        H=sqrt(det+P @ C @ P)
        V=C @ P/H
        # Hamiltonian expression avoids a loss of precision in M at large scales.
        L=(np.array([[C[1,1],-C[1,0]],[-C[0,1],C[0,0]]])+np.outer(P,P))/H
        U=G.T @ L @ G
        w=H-a*K @ P-b
        k=(V-a*K)@L@(V-a*K)
        J=-G.T @ L@(V-a*K)
        delta=np.linalg.eigvalsh(k*U-np.outer(J,J))[0]
        bad=max(0.,-w,-k,k-2*w,np.trace(U)-2*w,-np.linalg.eigvalsh(U)[0])/(1+H)
        err=max(bad,-delta/(1+H*H),np.linalg.norm(L @ V-P)/(1+H))
        samples.append(dict(i=i,a=a,scale=scale,w=w,k=k,tr=np.trace(U),err=err))
        accum+=U
        if i%8==7:
            m=np.linalg.eigvalsh(accum)[-1]
            gap=m*np.eye(3)-accum
            price=(3*m-np.trace(accum))/2
            groups.append(dict(price=price,eigen=m,
               err=max(abs(np.trace(gap)-2*price),-np.linalg.eigvalsh(gap)[0])/(1+m)))
            accum=np.zeros((3,3))
    return dict(samples=samples,groups=groups)


def patch(n):
    z,w=leggauss(n)
    r=(1+z[:,None])/2
    q=z[None,:]
    dV=pi*w[:,None]*w[None,:]*r*r
    profile=np.exp(1-1/(1-r*r))
    der=-2*r*profile/(1-r*r)**2
    chi=profile/np.sum(dV*profile)
    a,b=.6,.8
    turns=[]
    pressures=[]
    for R0 in (8,32,128):
        for delta in (.5,.25,.125):
            axial=der**2*q*q/delta**2
            side=der**2*(1-q*q)
            norm=b/np.sum(delta*dV*(axial+side))
            x=norm*axial/R0**3
            y=norm*side/R0**3
            d=b*np.sqrt(1+x+y)
            vol=delta*dV*R0**3
            W=np.sum(vol*((x+y)/(b*(np.sqrt(1+x+y)+1))))
            alt=np.sum(vol*((y+x)/(b*(np.sqrt(1+y+x)+1))))
            U1=np.sum(vol*x/d)
            U2=np.sum(vol*y/(2*d))
            goal=(1-delta**2)/(1+2*delta**2)
            turns.append(dict(n=n,R=R0,delta=delta,W=W,alt=alt,axial=U1,
                              side=U2,split=U1-U2,goal=goal))
        for tau in (-1.,1.):
            pi0=a/b
            delta=tau*chi/R0**3
            H=np.sqrt(1+(pi0+delta)**2)
            pressure=np.sum(dV*R0**3*(2*pi0+delta)*delta*b/(H*(H+1/b)))
            W=np.sum(dV*R0**3*(b*delta)**2/(H+1/b+a*delta))
            pressures.append(dict(n=n,R=R0,tau=tau,W=W,pressure=pressure,goal=a*b*b*tau))
    return dict(n=n,turns=turns,pressures=pressures)


def compute():
    return dict(layers=[layer(h) for h in (.01,.005,.0025)],jets=jets(),
                patches=[patch(n) for n in (48,96,192)])


def audit(d):
    layers=d['layers']
    require(len(layers)==3,'levels')
    rows=[]
    prev=None
    for l in layers:
        C=l['data']
        gap=max(t['gap'] for t in C)
        err=max([l['algebra']]+[t['check'] for t in C])
        require(l['det']>0 and l['K']>0 and err<1e-10,'tensor')
        require(abs(C[0]['wall'])<5e-5 and C[1]['wall']<0,'wall')
        require(all(abs(t['mx']-t['mz']-l['K'])<1e-10 for t in C),'response')
        band=l['band']
        require(0<band['bound']<=band['observed']<=min(band['space'],band['time']),'paths')
        change=0.
        if prev is not None:
            change=max([abs(l['K']-prev['K'])]+[abs(x[k]-y[k])
                   for x,y in zip(C,prev['data']) for k in ('A','mx','mz','a')])
        rows.append(dict(h=l['h'],K=l['K'],gap=gap,err=err,change=change,det=l['det']))
        prev=l
    require(max(change,gap)<5e-5 and (gap<1e-10 or gap<rows[1]['gap']*.5),'resolution')
    points=d['jets']['samples']
    blocks=d['jets']['groups']
    require(len(points)==128 and len(blocks)==16,'jets')
    jet=max(t['err'] for t in points+blocks)
    require(jet<1e-9,'Gram')
    data=d['patches']
    require(len(data)==3 and all(len(t['turns'])==9 and len(t['pressures'])==6 for t in data),'patches')
    grid=max(abs(x[k]-y[k]) for family in ('turns','pressures')
             for x,y in zip(data[-1][family],data[-2][family]) for k in x if k!='n')
    require(grid<1e-7,'quadrature')
    t=data[-1]['turns']
    q=data[-1]['pressures']
    for z in t:
        require(abs(z['W']-z['alt'])<1e-10 and z['split']>0,'rotation')
    for records,count,names in ((t,3,('W','split')),(q,2,('W','pressure'))):
        for old,new in zip(records[:count],records[-count:]):
            for k in names:
                target=(.5 if count==3 else 0.) if k=='W' else new['goal']
                diff=abs(new[k]-target)
                require(diff<2e-4 and (diff<1e-10 or diff<abs(old[k]-target)),'limit')
    return dict(rows=rows,jet=jet,grid=grid)


def mutations(d):
    for i in range(5):
        e=deepcopy(d)
        if i==0:
            e['layers'][-1]['data'][0]['wall']=1.
        elif i==1:
            e['layers'][-1]['data'][0]['mx']+=.1
        elif i==2:
            e['jets']['samples'][0]['err']=1.
        elif i==3:
            for z in e['patches']:
                z['turns'][-1]['split']+=1.
        else:
            for z in e['patches']:
                z['pressures'][-1]['W']+=1.
        yield e
