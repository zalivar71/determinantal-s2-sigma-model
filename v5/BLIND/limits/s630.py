from copy import deepcopy
import numpy as np

pi=np.pi
norm=np.linalg.norm
steps=(.02,.01,.005,.0025)
cases=((8.,2,1),(8.,-2,1),(8.,2,-1),(8.,4,2),(16.,2,1),(24*np.sqrt(63.)/25,24,4))
angles=(pi/3,pi/2,2*pi/3)


def orbit(v,count):
    V=np.array([v,0.])
    B=np.array([0.,.3])
    Y=np.array([0.,.5])
    Z=np.array([5.,.41])
    L=np.eye(2)+np.outer(B,B)+np.outer(Y,Y)-np.outer(V,V)
    d=np.linalg.det(L)
    adj=np.trace(L)*np.eye(2)-L
    R,r=8.,3.
    seed=np.sin(1.7*np.arange(32)).reshape(4,4,2)
    jet=(seed+seed.transpose(1,0,2))*.5
    jet[1,2]-=Y/r
    jet[2,1]=jet[1,2]
    jet[2,2]+=B/r

    def contract(h,c,s):
        deriv=np.array([V,B,Y,Z/h])
        g=np.diag([-1.,1.,1.,1.])+deriv @ deriv.T
        D=-np.linalg.det(g)
        H=jet.copy()
        H[3]/=h
        H[:,3]/=h
        H[3,3]+=(c*B-s*Y)/h
        H[1,3]-=c*Z/h**2
        H[2,3]+=s*Z/h**2
        H[3,:3]=H[:3,3]
        val=D*h**3*np.einsum('ij,ijk->k',np.linalg.inv(g),H)
        return val,D

    lo,hi=R-r,R+r
    K,M=np.linalg.solve([[lo**3,lo],[hi**3,hi]],
                        [contract(lo,0.,0.)[0],contract(hi,0.,0.)[0]])
    err=loss=0.
    lowest=np.inf
    mean=np.zeros(2)
    for angle in .213+2*pi*np.arange(count)/count:
        c,s=np.cos(angle),np.sin(angle)
        h=R+r*c
        val,D=contract(h,c,s)
        flat=K*h**3+M*h
        U=c*B-s*Y
        pred=flat+d*h*h*U+2*(U @ adj @ Z)*Z
        err=max(err,norm(val-pred)/(1+norm(val)))
        loss=max(loss,norm(val-flat)/(1+norm(val)))
        lowest=min(lowest,D)
        mean+=val*(2*s/count)
    ref=-(R*R+r*r/4)*d*Y-2*(Y @ adj @ Z)*Z
    return dict(v=v,d=d,count=count,D=lowest,poly=err,loss=loss,
                sine=norm(mean-ref)/(1+norm(ref)))


nodes=np.arange(-2,3)
first=np.array([1.,-8.,0.,8.,-1.])/12
second=np.array([-1.,16.,-30.,16.,-1.])/12


def read(R,m,n,theta,step):
    r,b=3.,-2.
    phi=.17
# Each difference is evaluated in a frame at the centre of its stencil.
    ph=np.r_[phi+step*nodes,np.full(5,phi)]
    th=np.r_[np.full(5,theta),theta+step*nodes]
    phase=m*ph+n*th
    N=np.stack((np.cos(phase),np.sin(phase),np.zeros_like(phase)),axis=-1)

    def field(offset):
        ox,oy,oz=np.moveaxis(offset,-1,0)
        shape=(len(ph),)+(1,)*ox.ndim
        p,t,u=[w.reshape(shape) for w in (ph,th,phase)]
        h=R+r*np.cos(t)
        along=np.cos(p)*ox+np.sin(p)*oy
        side=-np.sin(p)*ox+np.cos(p)*oy
        dh=(2*h*along+along**2+side**2)/(np.hypot(h+along,side)+h)
        dp=np.arctan2(side,h+along)
        out=np.cos(t)*dh+np.sin(t)*oz
        up=-np.sin(t)*dh+np.cos(t)*oz
        dr=(2*r*out+out**2+up**2)/(np.hypot(r+out,up)+r)
        dt=np.arctan2(up,r+out)
        df=b*dr
        du=m*dp+n*dt
        radial=-2*(np.sin(.5*df)**2+np.cos(df)*np.sin(.5*du)**2)
        az=np.cos(df)*np.sin(du)
        return np.stack((radial*np.cos(u)-az*np.sin(u),
                         radial*np.sin(u)+az*np.cos(u),-np.sin(df)),axis=-1)
    dx=np.eye(3)[:,None,:]*nodes[None,:,None]*step
    G=np.empty((10,3,3))
    H=np.empty((10,3,3,3))
    for i in range(3):
        F=field(dx[i])
        G[:,i]=np.einsum('k,akd->ad',first,F)/step
        H[:,i,i]=np.einsum('k,akd->ad',second,F)/step**2
        for j in range(i):
            F=field(dx[i,:,None,:]+dx[j,None,:,:])
            H[:,i,j]=H[:,j,i]=np.einsum('k,l,akld->ad',first,first,F)/step**2
    inv=np.linalg.inv(np.eye(3)+G @ G.swapaxes(1,2))
    A=np.einsum('aij,aijd->ad',inv,H)
    A-=N*np.sum(A*N,axis=1)[:,None]
    Np,Nt=first @ N[:5]/step,first @ N[5:]/step
    Ap,At=first @ A[:5]/step,first @ A[5:]/step
    area=.5*N[2]@(np.cross(Ap,Nt)+np.cross(Np,At))
    psi=m*phi+n*theta
    af=-A[2,2]
    ap=A[2]@np.array([-np.sin(psi),np.cos(psi),0.])
    h=R+r*np.cos(theta)
    y=n/r
    z=m/h
    l=1+y*y+z*z
    k=1+y*y
    num=(1+k)*h*h-k*R*h+m*m
    den=k*h*h+m*m
    ref_area=.5*m*b*np.sin(theta)*(((2*(1+k)*h-k*R)*den-2*k*h*num)/den**2)
    ref_f=b*num/(r*den)
    ref_p=-y*np.sin(theta)/h*(1+z*z/l)
    top=m*b/(2*R)*(k*k+(1-y*y)*(m/R)**2)/(k+(m/R)**2)**2
    err=max(abs(a-t)/(1+abs(t)) for a,t in
            ((af,ref_f),(ap,ref_p),(area,ref_area)))
    return dict(R=R,m=m,n=n,theta=theta,step=step,area=area,ref=ref_area,
                top=top,af=af,ap=ap,ref_f=ref_f,ref_p=ref_p,err=err)


def price(delta):
    R,r,b,m,n=8.,3.,-2.,2.,1.
    B=np.array([b,0.])
    Z=np.array([0.,m])
    T=np.array([-delta,n])
    X=np.stack([B,T/r,Z/R])
    M=np.eye(2)+X.T @ X
    inv=np.linalg.inv(M)
    det=np.linalg.det(M)
    c=-(Z @ inv @ T)/(T @ inv @ T)
    q=(Z+c*T)@inv@(Z+c*T)
    area=np.linalg.det(np.stack([Z,T]))
    pred=area**2/(det*(T @ inv @ T))
    V=-.1*Z
    D=np.linalg.det(M-np.outer(V,V))
    P=np.sqrt(D)*np.linalg.solve(M-np.outer(V,V),V)
    energy=np.sqrt(det+P @ M @ P)
    return dict(delta=delta,q=q,pred=pred,c=c,area=area,price=energy-np.sqrt(det),
                J=-P @ Z,match=norm(V+.1*(m/n)*T),legendre=norm(V-M @ P/energy))


def compute():
    return dict(orbits=[orbit(v,n) for v in (.6,1.,1.03) for n in (4,5,6,9)],
                probes=[read(*case,t,s) for s in steps for case in cases for t in angles],
                costs=[price(d) for d in (0.,.04,.02,.01,-.04,-.02,-.01)])


def need(x,key):
    if not x:
        raise ValueError(key)


def audit(d):
    orbits,probes,costs=(d[k] for k in ('orbits','probes','costs'))
    need((len(orbits),len(probes),len(costs))==(12,72,7),'inventory')
    for o in orbits:
        need(o['D']>0 and o['poly']<2e-10,'metric')
        if o['count']>=5:
            need(o['sine']<2e-10,'sine')
    need(max(o['sine'] for o in orbits if o['count']==4)>1e-5,'alias')
    need(max(o['loss'] for o in orbits)>1e-4,'curvature')
    errors=[]
    for s in steps:
        group=[q for q in probes if q['step']==s]
        error=max(abs(q[a]-q[b])/(1+abs(q[b])) for q in group
                  for a,b in (('area','ref'),('af','ref_f'),('ap','ref_p')))
        errors.append(dict(step=s,error=error))
    a,b=errors[-1]['error'],errors[-2]['error']
    need(a<3e-6 and (a<3e-7 or 3*a<b),'stencil')
    top=[q for q in probes if q['step']==steps[-1] and q['theta']==pi/2]
    need(all(abs(q['top']-q['ref'])<2e-11 for q in top),'top')
    need(abs(top[-1]['ref'])<2e-11 and max(abs(q['ref']) for q in probes
                if q['m']==24)>1e-4,'blind')
    need(top[0]['area']*top[1]['area']<0 and top[0]['area']*top[2]['area']>0
         and top[0]['ap']*top[2]['ap']<0,'sign')
    for q in costs:
        need(abs(q['q']-q['pred'])<2e-11 and q['legendre']<2e-11
             and q['J']>0 and q['price']>0,'minimum')
    need(abs(costs[0]['q'])<2e-11 and costs[0]['match']<2e-11,'hidden')
    for i in (1,2,4,5):
        need(3.9<costs[i]['q']/costs[i+1]['q']<4.1,'scaling')
    return dict(errors=errors)


def mutations(d):
    x=deepcopy(d)
    x['orbits'][1]['poly']=x['orbits'][1]['loss']
    yield x
    x=deepcopy(d)
    x['probes'][-17]['area']*=-1
    yield x
    x=deepcopy(d)
    x['probes'][-2]['top']=1.
    yield x
    x=deepcopy(d)
    x['costs'][0]['q']=x['costs'][0]['price']
    yield x
