from copy import deepcopy
from math import sin,cos,exp,sqrt,pi
import numpy as np
from numpy.polynomial.legendre import leggauss

norm=np.linalg.norm
a,b,k,u=.6,.8,.75,.4
gamma=1/sqrt(1-u*u)
eta=np.diag([-1.,1.,1.,1.])


def point(f,theta,df,dt,rate=a):
    c,s=cos(f),sin(f)
    cp,sp=cos(theta),sin(theta)
    N=np.array([c*cp,c*sp,s])
    frame=np.array([[-s*cp,-s*sp,c],[-sp,cp,0.]])
    deriv=np.array([df,c*np.asarray(dt)])
    full=deriv.T @ frame
    g=eta+full @ full.T
    D=-np.linalg.det(g)
    d=sqrt(D)
    B=d*np.linalg.inv(g)
    U=B @ full
    mom=-U[0]
    A=rate*c*frame[1]
    w=-B[0,0]-A @ mom-sqrt(1-rate*rate)
    J=-B[0,1:]+U[1:]@A
    Y=full[0]+(J/w)@full[1:]
    M=np.eye(2)+deriv @ eta @ deriv.T
    L=d*np.linalg.inv(M)
    V=deriv[:,0]
    R=V-np.array([0.,rate*c])
    H=d+R @ L @ V-sqrt(1-rate*rate)
    Q=np.sum(U*full)
    Z=full[:,2]@U[:,2]
    error=max(abs(w-H),abs(np.linalg.det(M)-D),abs(Q-2*d+np.trace(L)),
              norm(L @ V-frame @ mom),norm(J+deriv[:,1:].T @ L @ R),
              abs(w*Y[2]-c*((L-sqrt(1-rate**2)*np.eye(2))@R)[0]),
              max(0.,rate*abs(s*mom[2])-w))
    return dict(N=N,U=U,D=D,d=d,w=w,J=J,Y=Y,Q=Q,Z=Z,error=error,
                source=Z-Q*s*s,current=s*U[:,2],spin=frame[1]@Y)


def shape(q,sign):
    if abs(q)>=1:
        return 0.,0.
    h=1-q*q
    g=sign*.3*exp(1-1/h)
    return g,-2*q*g/(h*h)


def slope(f,c=b):
    return sqrt(1+k*k*cos(f)**2-c*c)/c


def rk(fun,x,y,h):
    p=fun(x,y)
    q=fun(x+h/2,y+p*h/2)
    r=fun(x+h/2,y+q*h/2)
    s=fun(x+h,y+r*h)
    return y+h*(p+2*q+2*r+s)/6


def wave(f,q,sign,y=0.,c=b):
    g,p=shape(q,sign)
    return point(f,k*y+g,slope(f,c)*np.array([-gamma*u,gamma,0.,0.]),
                 np.array([-gamma*p,gamma*u*p,k,p]))


def jets(f,q,sign):
    h=wave(f,q,sign)
    C=cos(f)
    P=slope(f)**2
    p=shape(q,sign)[1]
    w=b*P*gamma**2+C*C/b*gamma*p*(gamma*p+a)
    J=np.array([u*w,C*C/b*k*(gamma*p+a),C*C/b*p*(gamma*p+a)])
    spin=a*(C*C*k*k-a*gamma*p)/(b*w)
    error=max(h['error'],abs(h['w']-w),norm(h['J']-J),abs(h['spin']-C*spin),
              abs(h['Y'][2]),abs(h['Q']-(a*a+2*k*k*C*C)/b),max(0.,-h['Z']))
    return dict(f=f,q=q,sign=sign,w=w,spin=spin,Z=h['Z'],err=error,D=h['D'])


def divergence(f,q,sign,h):
    def offset(i,t):
        X=gamma*(-u,1,0.,0.)[i]*t
        F=rk(lambda x,g:slope(g),0.,f,X)
        Q=q+(-gamma,gamma*u,0.,1.)[i]*t
        return wave(F,Q,sign,t if i==2 else 0.)
    ref=wave(f,q,sign)
    vec=np.zeros(3)
    flow=0.
    for i in range(4):
        plus=offset(i,h)
        minus=offset(i,-h)
        vec+=(plus['U'][i]-minus['U'][i])/(2*h)
        flow+=(plus['current'][i]-minus['current'][i])/(2*h)
    return dict(f=f,q=q,sign=sign,law=norm(vec+ref['Q']*ref['N']),
                balance=abs(flow-ref['source']))


def transit(f,sign,n,I):
    c=cos(f)
    P=slope(f)**2
    w0=b*P*gamma**2
    v0=a*c*c*k/(b*w0)
    dz=c*c*I/(b*b*P)
    dy=-gamma*v0*dz
    T=gamma*(2+dz)
    def rhs(t,yz):
        q=1+yz[1]-t/gamma
        g,p=shape(q,sign)
        V=np.array([-gamma*u,gamma,0.,0.])*sqrt(P)
        U=c*np.array([-gamma*p,gamma*u*p,k,p])
        G=eta+np.outer(V,V)+np.outer(U,U)
        B=sqrt(-np.linalg.det(G))*np.linalg.inv(G)
        w=-B[0,0]+a*c*(B[0]@U)-b
        return (-B[0,2:]+a*c*(B[2:]@U))/w
    Y=np.zeros(2)
    for i in range(n):
        Y=rk(rhs,i*T/n,Y,T/n)
    y,z=Y
    return dict(f=f,sign=sign,T=T,z=z,y=y-v0*T,dz=dz,dy=dy,
                end=1+z-T/gamma,phase=k*(y-v0*T)+shape(1+z-T/gamma,sign)[0])


def torus(h):
    r,f,m,O=3.,.6,2.,.1
    C,S=cos(f),sin(f)
    L=m*m/(r*r)-O*O
    l=sqrt(1+C*C*L)
    K=S*C*L/l**2
    j=K/2
    def speed(x):
        t=f-.5*j*(x-r)**2
        q=point(t,0.,[0.,-j*(x-r),0.,0.],[O,0.,m/x,0.])
        return q['spin']/cos(t),q
    v,q=speed(r)
    alt=O+m*m*C*C*(a-O)/(r*r*l*q['w'])
    err=max(q['error'],abs(l*(-j-(K-j))+S*C*L/l),abs(v-alt),abs(q['Y'][2]))
    return dict(curve1=-j,curve2=-K+j,v=v,h=h,
                slope=(speed(r+h)[0]-speed(r-h)[0])/(2*h),err=err,D=q['D'])


def pole(rate,sign):
    d0=1/sqrt(1-rate*rate)+.7
    c=sqrt(1-rate*rate)
    t=.4
    x=sqrt(d0/c-1+t*t)
    y=sqrt(c*d0-1)
    def one(j):
        # Use the pole frame directly, since longitude has no chart there.
        F=np.array([[t,x,0.,0.],[0.,0.,y*j,0.]])
        g=eta+F.T @ F
        d=sqrt(-np.linalg.det(g))
        B=d*np.linalg.inv(g)
        w=-B[0,0]-c
        v=-B[0,1:]/w
        Y=np.array([-sign,1])*(F[:,0]+F[:,1:]@v)
        Q=np.sum(B*(g-eta))
        return d,w,v,norm(Y),Q
    d,w,v,Y,Q=one(1.)
    err=max(abs(d-d0),Y,abs(w-(d-c+c*t*t)),abs(Q-2*d+c+1/c),
            abs(v @ v+(x*y/w)**2-1+rate**2/(c*w)))
    return dict(rate=rate,sign=sign,d=d,w=w,Q=Q,speed=norm(v),
                err=err,defect=one(1.1)[3],scalar=0.,D=d*d)


def compute():
    angles=[(f,q,s) for f in (0.,.8,pi/2) for q in (-.5,0.,.5) for s in (-1,1)]
    levels=[]
    for i in range(3):
        n=64*2**i
        h=.004/2**i
        nodes,weights=leggauss(n)
        I=sum(w*shape(z,1)[1]**2 for z,w in zip(nodes,weights))
        levels.append(dict(n=n,h=h,I=I,div=[divergence(*args,h) for args in angles],
                      torus=torus(h),shift=[transit(f,s,2*n,I) for f in (0.,.8,1.3) for s in (-1,1)]))
    weak=[]
    for f in (-.05,.05):
        for ft in (-.02,.02):
            m=point(f,0.,[ft,0.,0.,0.],[a,0.,0.,0.])
            weak.append(dict(Q=m['Q'],D=m['D'],err=m['error']))
    breakage=[]
    for c in (.75,.85):
        m=wave(.8,0.,1,c=c)
        val=m['w']*m['Y'][2]
        breakage.append(dict(c=c,val=val,D=m['D'],
             err=max(m['error'],abs(val+(c-b)*cos(.8)*gamma*u*slope(.8,c)))))
    return dict(jets=[jets(*args) for args in angles],weak=weak,levels=levels,
                poles=[pole(A,S) for A in (0.,.6,.8) for S in (-1,1)],offset=breakage)


def need(x,key):
    if not x:
        raise ValueError(key)


def audit(d):
    rows=[]
    J,P,L=d['jets'],d['poles'],d['levels']
    need((len(J),len(P),len(L))==(18,6,3),'coverage')
    tests=J+P+d['weak']+d['offset']+[l['torus'] for l in L]
    err=max(t['err'] for t in tests)
    det=min(t['D'] for t in tests)
    need(err<1e-10 and det>0,'metric')
    need(max(q['Q'] for q in d['weak'])<0,'weak')
    need(d['offset'][0]['val']*d['offset'][1]['val']<0,'offset')
    need(min(p['defect'] for p in P)>1e-5 and all(p['scalar']==0 for p in P),'poles')
    for i,l in enumerate(L):
        D,S,A=l['div'],l['shift'],l['torus']
        need(len(D)==18 and len(S)==6 and max(A['curve1'],A['curve2'])<0,'torus')
        law=max(q['law'] for q in D)
        bal=max(q['balance'] for q in D)
        shift=max(max(abs(t['z']-t['dz']),abs(t['y']-t['dy']),abs(t['end']+1),
                      abs(t['phase']-k*t['dy'])) for t in S)
        flip=max(abs(S[j][key]-S[j+1][key]) for j in (0,2,4) for key in ('y','z'))
        move=change=turn=0.
        if i:
            old=L[i-1]
            move=max([abs(t[key]-z[key]) for t,z in zip(S,old['shift']) for key in ('y','z')]
                      +[abs(l['I']-old['I'])])
            change=max(abs(t[key]-z[key]) for t,z in zip(D,old['div']) for key in ('law','balance'))
            turn=abs(A['slope']-old['torus']['slope'])
        rows.append(dict(n=l['n'],h=l['h'],I=l['I'],law=law,bal=bal,change=change,
                         shift=shift,move=move,flip=flip,slope=A['slope'],turn=turn))
    need(max(law,bal,change)<2e-4 and max(law,bal)<.5*max(rows[1]['law'],rows[1]['bal']),'PDE')
    need(max(shift,move,flip)<2e-6 and S[0]['z']>S[2]['z']>S[4]['z']>0,'paths')
    need(abs(A['slope'])>1e-5 and turn<1e-5,'derivative')
    spin=[q['spin'] for q in J if q['f']==.8]
    need(min(spin)>0,'preserve first failure')
    return dict(rows=rows,err=err,det=det,first_min=min(spin),first_spin_grid=False)


def mutations(d):
    for i in range(4):
        bad=deepcopy(d)
        if i==0:
            bad['jets'][0]['err']+=1
        if i==1:
            bad['levels'][-1]['div'][0]['law']+=1
        if i==2:
            bad['levels'][-1]['shift'][0]['z']+=1
        if i==3:
            bad['poles'][0]['defect']=0.
        yield bad

def sweep(n,sign):
    f=.8
    c=cos(f)
    threshold=c*c*k*k/(a*gamma)
    def angular(q):
        return wave(f,q,sign)['spin']/c
    coords=np.linspace(-1,1,n+1)
    rates=[angular(x) for x in coords]
    def discrepancy(q):
        data=wave(f,q,sign)
        return abs(data['spin']/c-a*(c*c*k*k-a*gamma*shape(q,sign)[1])/(b*data['w']))
    roots=[]
    for i in range(n):
        if rates[i]*rates[i+1]<0:
            left,right=coords[i],coords[i+1]
            for _ in range(48):
                mid=(left+right)*.5
                if rates[i]*angular(mid)>0:
                    left=mid
                else:
                    right=mid
            roots.append((left+right)*.5)
    peak=shape(-sign*3**(-.25),sign)[1]
    return dict(n=n,sign=sign,low=min(rates),high=max(rates),rates=rates,
                peak=peak,threshold=threshold,err=max(map(discrepancy,coords)),
                count=len(roots),roots=roots)


def polar(rate,S,factor):
    b0=sqrt(1-rate**2)
    d=1/b0+.7
    N=np.array([0.,0.,float(S)])
    e1=np.array([1.,0.,0.])
    e2=np.cross(N,e1)
    F=np.array([.4*e1,sqrt(d/b0-1+.4**2)*e1,sqrt(b0*d-1)*factor*e2,0.*N])
    g=eta+F @ F.T
    D=-np.linalg.det(g)
    B=sqrt(D)*np.linalg.inv(g)
    J=-B[0,1:]
    w=-B[0,0]-b0
    Y=F[0]+J @ F[1:]/w
    return dict(rate=rate,sign=S,factor=factor,scalar=w*Y[2],speed=norm(J)/w,Y=norm(Y),
                d=sqrt(D),w=w,Q=np.sum((B @ F)*F))


def extra():
    return dict(sweeps=[sweep(n,s) for n in (32,64,128) for s in (-1,1)],
                polar=[polar(A,S,t) for A in (0.,.6,.8) for S in (-1,1) for t in (1.,1.1)])


def confirm(s,d):
    samples=s['sweeps']
    need(len(samples)==6 and len(s['polar'])==12,'extra')
    for j,r in enumerate(samples):
        n=r['n']
        need(len(r['rates'])==n+1 and r['err']<1e-10,'extra samples')
        need(min(r['rates'])==r['low'] and max(r['rates'])==r['high'],'extra range')
        need(r['count']==len(r['roots'])==(2 if r['peak']>r['threshold'] else 0),'stationary')
        for q in r['roots']:
            need(abs(shape(q,r['sign'])[1]-r['threshold'])<1e-10,'extra root')
        for old in d['jets']:
            if old['f']==.8 and old['sign']==r['sign']:
                need(abs(old['spin']-r['rates'][round((old['q']+1)*n/2)])<1e-10,'coarse')
        if j>=4:
            z=samples[j-2]
            need(z['count']==r['count'] and all(abs(x-y)<1e-9 for x,y in zip(z['roots'],r['roots'])),'refine')
    errors=[]
    for i,q in enumerate(s['polar']):
        old=d['poles'][i//2]
        errors.extend([abs(q['scalar']),abs(q['Y']-(old['defect'] if i%2 else 0.))])
        if i%2==0:
            errors.extend(abs(q[key]-old[key]) for key in ('Q','d','w','speed'))
    need(max(errors)<1e-10,'polar 3D')
    return dict(polar_error=max(errors),root_count=[r['count'] for r in samples])
