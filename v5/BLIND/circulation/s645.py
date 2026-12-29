from copy import deepcopy
import numpy as np
from numpy.polynomial.legendre import leggauss

pi=np.pi
norm=np.linalg.norm
sqrt=np.sqrt
eta=np.diag([-1.,1.,1.,1.])


def jet(G,V,A,a):
    G,V,A=map(np.asarray,(G,V,A))
    b=sqrt(1-a*a)
    Q=np.column_stack([V,G])
    g=eta+Q.T @ Q
    D=-np.linalg.det(g)
    B=sqrt(D)*np.linalg.inv(g)
    mom=-Q @ B[:,0]
    w=-B[0,0]-mom @ A-b
    J=-B[0,1:]+A @ Q @ B[:,1:]
    M=np.eye(2)+G @ G.T-np.outer(V,V)
    d=sqrt(np.linalg.det(M))
    L=d*np.linalg.inv(M)
    K=w*np.eye(2)-G @ G.T @ L
    R=V-A
    slip=w*R+G @ J
    err=max(abs(D-d*d),norm(mom-L @ V),abs(w-d-R @ L @ V+b),
            norm(J+G.T @ L @ R),norm(slip-K @ R))
    return dict(D=D,err=err,w=w,J=J,K=K,slip=slip)


def stops():
    out=[]
    for a in (0.,.6,.9):
        for m in (1.,.5):
            for l in (.5,2.):
                c=a*m
                G=sqrt(l)*np.array([[sqrt(1-c*c),0.,0.],[0.,1.,0.]])
                q=jet(G,[c,0],[c,0],a)
                k=sqrt(1-c*c)-sqrt(1-a*a)
                out.append(dict(a=a,m=m,l=l,w=q['w'],k=k,D=q['D'],
                                err=max(q['err'],norm(q['K']-k*np.eye(2)),norm(q['J']))))
    return out


def winding(z):
    return np.angle(np.roll(z,-1)*np.conj(z)).sum()/(2*pi)


def disk(n):
    r=.5
    phi=np.arange(n)*2*pi/n
    x=r*np.cos(phi)
    y=r*np.sin(phi)
    z=sqrt(1-r*r)
    N=np.stack([x,y,x*0+z],axis=-1)
    A=np.cross([0,0,.6],N)
    R=np.cross([0,0,.1],N)
    e=np.stack([1-x*x/(1+z),-x*y/(1+z),-x],axis=-1)
    f=np.cross(N,e)
    def turn(h):
        return winding(np.sum(R*h,axis=1)+1j*np.sum(R*np.cross(N,h),axis=1))
    value=turn(e)
    errors=[]
    for i in range(n):
        U=np.stack([e[i],f[i]])
        G=U @ np.array([[1.,0.,0.],[0.,1.,0.],[-x[i]/z,-y[i]/z,0.]])
        q=jet(G,U@(A[i]+R[i]),U @ A[i],.6)
        errors.append([q['err'],q['D'],norm(q['slip'])])
    G=np.eye(2,3)
    q=jet(G,[0,0],[0,0],.6)
    err,D,slip=np.array(errors).T
    out=[]
    for axis in (2,0):
        c=np.eye(3)[axis]
        v=np.cross(c,N)
        m=turn(v/norm(v,axis=1)[:,None])
        degrees=[int(p[2]>0 and norm(p[:2])<r) for p in (c,-c)]
        out.append(dict(n=n,axis=axis+1,north=degrees[0],south=degrees[1],m=m,I=m+sum(degrees),
                        direct=value,err=max(max(err),q['err'],norm(q['slip'])),
                        D=min(min(D),q['D']),slip=min(slip)))
    return out


def latitude(r):
    a=.6
    m=2/(1+r*r)
    q=jet(m*np.eye(2,3),[0,0],[0,a*r*m],a)
    value=m*q['J'][:2]/q['w']
    speed=value[1]/(r*m)
    return dict(r=r,D=q['D'],speed=speed,err=max(q['err'],abs(value[0]),
                abs(speed-a*m*m/(1+m*m-sqrt(1-a*a)))))


def spherical(r,k,t,n):
    c,w=leggauss(n)
    angle=np.arange(2*n)*pi/n
    u=sqrt(1-c[:,None]**2)*np.cos(angle)
    v=sqrt(1-c[:,None]**2)*np.sin(angle)
    x=r+t*u
    y=t*v
    z=np.hypot(x,y)
    g=1/sqrt(1-(k*z)**2)
    rt=(x*u+y*v)/z
    rx=x/z
    rtt=(u*u+v*v-rt*rt)/z
    rtx=(u-rx*rt)/z
    second=k*k*z*g**3
    vt=2*g*rt+t*(second*rt*rt+g*rtt)-k*z*g-t*k*g**3*rt
    vx=g*rx+t*(second*rx*rt+g*rtx)-t*k*g**3*rx
    def avg(F):
        return w @ np.mean(F,axis=1)/2
    # The imaginary part i*z_axial is unchanged by the free wave.
    return -avg(vt)**2+avg(vx)**2-1


def ring(r,i):
    k=.35
    g=1/sqrt(1-(k*r)**2)
    scale=2/(1+(np.arcsin(k*r)/k)**2)
    G=scale*np.array([[g,0.,0.],[0.,0.,1.]])
    q=jet(G,[-k*r*g*scale,0],[0,0],0.)
    speed=q['J'][0]/q['w']
    beta=norm(np.cross(G[0],G[1]))/q['w']
    P=2*pi*r/beta
    n=64*2**i
    phi=np.arange(n)*2*pi/n
    rad=np.stack([np.cos(phi),np.sin(phi)],axis=-1)
    ang=np.stack([-np.sin(phi),np.cos(phi)],axis=-1)
    def deriv(sign):
        p=speed*rad+sign*beta*ang
        return norm((np.roll(p,-1,axis=0)-np.roll(p,1,axis=0))/(2*P/n),axis=1)
    curve=deriv(1)*deriv(-1)
    vt=-k*r*g
    err=max(q['err'],norm(q['slip']),abs(speed-k*r),abs(beta-1/g),
            abs(P-2*pi*g*r),abs(g*g-1-vt*vt),abs(-vt*g**3/r-g*k*g**3))
    h=.04/2**i
    C=(spherical(r,k,h,12*2**i)+spherical(r,k,-h,12*2**i))/(2*h*h)
    return dict(r=r,n=n,P=P,h=h,curve=min(curve),target=1/(g*r)**2,C=C,
                goal=-2*g*g/r**2,D=q['D'],err=err)


def passage(a,n):
    b=sqrt(1-a*a)
    k=.3
    q=jet([[k,0,0],[0,0,0]],[a-b*k,0],[a,0],a)
    w=q['w']
    err=max(q['err'],abs(q['J'][0]/w-b),norm(q['slip']),abs(w-k*k/(b+a*k)))
    def obs(t):
        x=np.linspace(-.5,.5,n+1)+b*t
        Z=np.exp(1j*(a*t+k*(x-b*t)+np.array([[.2],[-.2]])))
        u=(Z*np.exp(-1j*a*t)).imag
        d=u[0]-u[1]
        return w*(d[1:-1].sum()+.5*(d[0]+d[-1]))/n
    return dict(a=a,n=n,D=q['D'],err=err,w=w,T=12/b,initial=obs(0.),
                final=obs(12/b),target=2*w*np.sin(.2)*np.sin(.15)/.15,
                bound=2*w*np.sin(.2)*np.cos(.15))


def compute():
    return dict(stops=stops(),latitude=[latitude(r) for r in (.5,1.5)],
                levels=[dict(disk=disk(32*2**i),ring=[ring(r,i) for r in (.7,1.,1.4)],
                             plane=[passage(a,32*2**i) for a in (0.,.6,.9)]) for i in range(3)])


def need(x,key):
    if not x:
        raise ValueError(key)


def rel(x,y):
    return abs(x/y-1)


def audit(d):
    rows=[]
    jets=d['stops']+d['latitude']
    need(len(jets)==14 and len(d['levels'])==3,'cases')
    need(abs(d['latitude'][0]['speed']-d['latitude'][1]['speed'])>1e-6,'rotation')
    for i,L in enumerate(d['levels']):
        D,R,W=L['disk'],L['ring'],L['plane']
        need((len(D),len(R),len(W))==(2,3,3),'grid')
        jets=jets+D+R+W
        for j,q in enumerate(D):
            need(q['north']==1-j and q['south']==0 and abs(q['m']-j)<1e-10
                 and abs(q['I']-1)<1e-10 and abs(q['direct']-1)<1e-10,'index')
            need(q['slip']>1e-6,'cap')
        for q in W:
            need(q['bound']>.02*q['w'] and min(q['initial'],q['final'])>q['bound'],'record')
        cur=max(rel(q['curve'],q['target']) for q in R)
        wave=max(rel(q['C'],q['goal']) for q in R)
        phase=max(max(rel(q[k],q['target']) for k in ('initial','final')) for q in W)
        dc=dw=dp=0.
        if i:
            old=d['levels'][i-1]
            dc=max(rel(q['curve'],z['curve']) for q,z in zip(R,old['ring']))
            dw=max(rel(q['C'],z['C']) for q,z in zip(R,old['ring']))
            dp=max(rel(q['final'],z['final']) for q,z in zip(W,old['plane']))
        rows.append(dict(n=D[0]['n'],cur=cur,wave=wave,phase=phase,dc=dc,dw=dw,dp=dp))
    err=max(q['err'] for q in jets)
    det=min(q['D'] for q in jets)
    need(err<1e-10 and det>0,'jets')
    need(max(cur,wave,dc,dw)<.003,'ring')
    need(max(phase,dp)<1e-5,'plane')
    return dict(rows=rows,err=err,det=det)


def mutations(d):
    for i in range(4):
        bad=deepcopy(d)
        L=bad['levels'][-1]
        if i==0:
            L['disk'][1]['I']=0.
        if i==1:
            L['ring'][0]['curve']=0.
        if i==2:
            L['ring'][0]['C']=0.
        if i==3:
            L['plane'][1]['final']=0.
        yield bad
