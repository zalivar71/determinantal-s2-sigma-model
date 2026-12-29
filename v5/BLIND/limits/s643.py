from copy import deepcopy
from math import factorial
import numpy as np
from numpy.polynomial.legendre import leggauss

pi=np.pi
a,b=.6,.8
eta=np.diag([-1.,1.,1.,1.])


def tensor(f,df,phase):
    g=eta+np.outer(df,df)+np.cos(f)**2*np.outer(phase,phase)
    D=-np.linalg.det(g)
    B=np.sqrt(D)*np.linalg.inv(g)
    T=eta-B
    read=eta-T
    M=np.sqrt(-np.linalg.det(read))*np.linalg.inv(read)[1,1]-1
    current=-np.cos(f)**2*(B @ phase)
    return D,M,T,current


def jet(a0,e):
    c=np.sqrt(1-a0*a0)
    h=.7
    d=np.array([-.3,.5,.2,-.6])
    u=np.array([.25,-.4,.35,.15])
    phase=np.array([a0,0.,0.,0.])+e**2*u
    D,M,T,J=tensor(e*h,e*d,phase)
    s=d[1:]@d[1:]
    theory=np.r_[(u[0]+a0/2*(d[0]**2+c*c*s-(1+c*c)*h*h))/c**3,
                 -(u[1:]+a0*d[0]*d[1:])/c,-(a0*u[1]+d[0]*d[1])/c,
                 a0*u[0]/c+c*d[1]**2+(d[0]**2-c*c*s-a0*a0*h*h)/(2*c)]
    read=np.r_[J-np.array([a0/c,0,0,0]),T[0,1],T[1,1]-(1-c)]/e**2
    phase[1]=0.
    even=tensor(e*h,e*d*np.array([1,0,1,1]),phase)
    odd=tensor(0.,e*d*np.array([0,1,0,0]),phase)
    return dict(a=a0,e=e,D=min(D,even[0],odd[0]),M=M,
                error=max(abs(M-(e*d[1])**2-(np.cos(e*h)*e**2*u[1])**2),
                          abs(odd[1]-even[1]-(e*d[1])**2)),
                law=max(abs(theory-read)),read=read.tolist(),theory=theory.tolist())


def gauss(n,length):
    x,w=leggauss(n)
    return (x+1)*length/2,w*length/2


def profile(n):
    x,w=gauss(n,2.)
    x=x-1
    w*=np.exp(-8/(1-x*x))
    return x,w/w.sum()


def integral(level,x,w):
    s,h=gauss(12,.5)
    k=(np.arange(256+64*level)[:,None]*.5+s).ravel()
    weight=np.tile(h,256+64*level)/pi
    F=np.cos(np.outer(k,x))@w
    t,dt=gauss(48+24*level,pi/2)
    result=[]
    for p in (0.,.8):
        m=np.hypot(a,b*p)
        rho=(b*p/m)**2
        omega=np.hypot(m,b*k)
        kap=m/b*np.sin(t)
        imag=np.cosh(np.outer(kap,x))@w
        for j in (0,1):
            values=weight*F**2*k**(4*j)
            P=values@(k/omega)/(4*b*b)
            for R in (2,4,8):
                direct=values*np.cos(2*k*R)
                Iv=direct@(k/(b*omega))
                Iu=direct@(a*a/(b*b*omega*(omega+b*k)))
                E=dt@(imag**2*kap**(4*j+1)*np.exp(-2*kap*R))/(4*pi*b**3)
                lead=factorial(4*j+1)/(4*pi*b*b*m*(2*R)**(4*j+2))
                result.append(dict(p=p,j=j,R=R,Iv=Iv,Iu=Iu,I=Iv+Iu,
                                   E=E,P=P,target=-4*b*rho*E,ratio=E/lead))
    return result


def simpson(n):
    W=np.ones(n+1)
    W[1:-1:2]=4.
    W[2:-1:2]=2.
    return W/3


def finite(level,x,w,p,T):
    R=2
    m=np.hypot(a,b*p)
    rate=(10,16,24)[level]
    t=np.arange(T*rate+1)/rate
    W=simpson(T*rate)/rate
    k=np.arange(64*(48+16*level)+1)*pi/64
    F=np.cos(np.outer(k,x))@w/64
    F[[0,-1]]*=.5
    om=np.hypot(m,b*k)
    c=np.cos(k*R)*F
    s=np.sin(k*R)*F
    vv=[]
    for part in np.array_split(t,len(t)//64+1):
        sin=np.sin(np.outer(part,om))/om
        v=sin @ c
        vt=np.cos(np.outer(part,om))@c
        vx=sin@(-k*s)
        shift=b*(T-part)
        w1=(sin*np.cos(np.outer(shift+R,k)))@F
        w2=(sin*np.cos(np.outer(shift-R,k)))@F
        vv.append(np.column_stack([2/b*(vt**2-b*b*vx**2-m*m*v**2),4*a*a/b*w1*w2]))
    v,u=W @ np.vstack(vv)
    check=None
    if T==16:
        def data(offset):
            X=np.outer(t+offset,k)
            return np.cos(X)@(F*np.cos(T*om)),np.sin(X)@(-F*k*np.sin(T*om)/om)
        lt,lx=data(R)
        rt,rx=data(-R)
        check=-2/b*(W@(lt*rx+rt*lx))
    return dict(p=p,T=T,v=v,u=u,total=u+v,half=check)


def compute():
    grids=[]
    for level in range(3):
        x,w=profile(192+64*level)
        grids.append(dict(n=len(x),modes=integral(level,x,w),
                          times=[finite(level,x,w,p,T) for p in (0.,.8) for T in (16,32,64)]))
    return dict(jets=[jet(A,e) for A in (.6,.8) for e in (.02,.01,.005)],grids=grids)


def need(x,key):
    if not x:
        raise ValueError(key)


def change(x,y,keys):
    return max(abs(r[k]-s[k]) for r,s in zip(x,y) for k in keys.split())


def audit(d):
    jets,grids=d['jets'],d['grids']
    need(len(jets)==6 and len(grids)==3,'coverage')
    for J in jets:
        need(J['D']>0 and J['error']<1e-12,'metric')
    for i in (2,5):
        need(jets[i]['law']<min(.001,.5*jets[i-1]['law']),'coefficients')
    rows=[]
    for n,g in enumerate(grids):
        M,L=g['modes'],g['times']
        need(len(M)==12 and len(L)==6,'cases')
        err=max(max(abs(r['Iv']+4*b*r['E']),abs(r['I']-r['target'])) for r in M)
        balance=max(abs(r['half']-r['v']) for r in L if r['T']==16)
        for i,r in enumerate(M):
            need(r['P']>0 and r['E']>0 and (i%3==0 or M[i-1]['E']>r['E']),'positive')
            need((r['target']<0 if r['p'] else r['target']==0),'sign')
            need(abs(r['I']-r['Iv']-r['Iu'])<1e-13,'sum')
        dm=change(M,grids[n-1]['modes'],'Iv Iu I E P target') if n else 0
        dt=change(L,grids[n-1]['times'],'v u total') if n else 0
        rows.append(dict(n=g['n'],err=err,dm=dm,dt=dt,balance=balance))
    need(max(err,dm)<2e-8,'spectral')
    need(max(dt,balance)<2e-5,'time')
    times=[]
    for r in L:
        goal=next(q['target'] for q in M if q['p']==r['p'] and q['j']==0 and q['R']==2)
        times.append(dict(**r,goal=goal,diff=r['total']-goal))
    return dict(rows=rows,times=times)


def mutations(d):
    for i in range(4):
        bad=deepcopy(d)
        g=bad['grids'][-1]
        if i==0:
            bad['jets'][0]['M']+=1
            bad['jets'][0]['error']+=1
        if i==1:
            g['modes'][1]['E']*=-1
        if i==2:
            q=g['modes'][0]
            q['Iu']=0.
            q['I']=q['Iv']
        if i==3:
            g['times'][0]['half']+=1
        yield bad
