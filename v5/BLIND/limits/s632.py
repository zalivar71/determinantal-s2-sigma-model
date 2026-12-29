from copy import deepcopy
import numpy as np

pi=np.pi
norm=np.linalg.norm
eta=np.diag([-1.,1.,1.,1.])
n,e,d=np.eye(3)


def series(order):
    # k^2 u_k = (cos u)_{k-1}; differentiate exp(iu) as a formal series.
    u=np.zeros(order+1)
    w=np.zeros(order+1,dtype=complex)
    w[0]=1.
    for k in range(1,order+1):
        u[k]=w[k-1].real/k**2
        w[k]=1j*sum(j*u[j]*w[k-j] for j in range(1,k+1))/k
    return w.imag


def metric(f,g,C):
    f,g,C=np.broadcast_arrays(f,g,C)
    p,q=f*f,g*g
    a=np.stack([f,np.zeros_like(f)],axis=-1)
    b=np.stack([C*g,np.sqrt(1-C*C)*g],axis=-1)
    der=np.zeros(f.shape+(4,2))
    der[...,0,:]=((1-q)[...,None]*a+(1-p)[...,None]*b)/(1-p*q)[...,None]
    der[...,3,:]=(-(1+q)[...,None]*a+(1+p)[...,None]*b)/(1-p*q)[...,None]
    geom=eta+der @ der.swapaxes(-1,-2)
    D=-np.linalg.det(geom)
    if np.min(D)<=0:
        raise ValueError('determinant')
    return eta-np.sqrt(D)[...,None,None]*np.linalg.inv(geom),D


def read(m,h,short,long):
    X,Y=2*pi*m+.7,.045
    f,g=.31,.38
    k=h/40
    grid=np.arange(-2,3)
    s=(X+h*grid[:,None])*(Y+k*grid[None,:])
    S=np.polynomial.polynomial.polyval(s,long)
    diff=np.max(abs(S-np.polynomial.polynomial.polyval(s,short)))
    T,D=metric(f,g,S)
    cp=(T[...,0,3]+1)/(T[...,0,0]+1)
    cm=(T[...,0,3]-1)/(T[...,0,0]+1)
    p=(1+cm)/(1-cm)
    q=(1-cp)/(1+cp)
    C=(1+p*q-(1-p*q)*(1-T[...,1,1]))/(2*np.sqrt(p*q))
    # Constant speeds in the stencil. The physical displacements equal
    # (dt,dz)=(1+p,SIGN*(1-p)) dx/(2 sqrt(p)) along the two directions.
    der=np.array([1.,-8.,0.,8.,-1.])/12
    sec=np.array([-1.,16.,-30.,16.,-1.])/12
    cx=der @ C[:,2]/h
    cy=C[2]@der/k
    cxx=sec @ C[:,2]/h**2
    cxy=der @ C @ der/(h*k)
    B=cx*cxy-cy*cxx
    R=cx*cy/B
    y=cx*cx/B
    return dict(m=m,h=h,C=C[2,2],pressure=T[2,2,1,1],series=diff,
                gram=max(np.max(abs(p-f*f)),np.max(abs(q-g*g)),np.max(abs(C-S))),
                D=np.min(D),B=B,R=R,Y=y,count=int(np.floor(R/(2*pi))),
                err=abs(R-X),erry=abs(y-Y))


def sphere(m,size,S):
    a=2*pi*m+.7
    b=.045
    step=np.arange(size+2)/size
    A=a*step
    B=b*step
    N=np.zeros((size+2,size+2,3))
    N[:,0]=np.cos(A)[:,None]*n+np.sin(A)[:,None]*e
    N[0,:]=np.cos(B)[:,None]*n+np.sin(B)[:,None]*d
    for level in range(2,2*size+3):
        i=np.arange(max(1,level-size-1),min(size+1,level-1)+1)
        j=level-i
        back=N[i-1,j-1]
        axis=N[i-1,j]+N[i,j-1]
        factor=2*np.sum(axis*back,axis=1)/np.sum(axis**2,axis=1)
        N[i,j]=factor[:,None]*axis-back
    u=(N[-1,-2]-N[-3,-2])/a
    v=(N[-2,-1]-N[-2,-3])/b
    C=u @ v/(norm(u)*norm(v))
    ref=np.polynomial.polynomial.polyval(a*b,S)
    return dict(m=m,n=size,C=C,ref=ref,err=abs(C-ref),
                unit=np.max(abs(norm(N,axis=2)-1)))


def turn(axis,angle):
    x,y,z=axis
    J=np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
    return np.eye(3)+np.sin(angle)*J+(1-np.cos(angle))*(J @ J)


def ripple(j,size):
    rho=np.arccos(1-.5/j)
    center=n*np.cos(rho)+e*np.sin(rho)
    P=np.array([turn(center,t)@n for t in 2*pi*np.arange(size+1)/size])
    P[-1]=n
    rotation=np.eye(3)
    row=np.zeros(3)
    length=0.
    # A homogeneous 4 by 4 transform transports D and accumulates kappa.
    for x,y in zip(P[:-1],P[1:]):
        z=np.cross(x,y)
        arc=np.arctan2(norm(z),x @ y)
        axis=z/norm(z)
        row-=arc*(axis @ rotation)
        rotation=turn(axis,arc)@rotation
        length+=arc
    one=np.eye(4)
    one[:3,:3]=rotation
    one[3,:3]=row
    many=np.linalg.matrix_power(one,j)
    path=np.eye(4)
    path[3,:3]=-2*pi*d
    start=np.r_[d,0.]
    middle=many @ start
    end=np.linalg.solve(many,path @ middle)
    return dict(j=j,n=size,radius=2*rho,length=length*j,
                after=norm(middle[:3]+d),end=norm(end[:3]-d),
                slope=-end[3],pure=-(path @ start)[3],err=abs(end[3]-2*pi))


def pressure(m,j,size):
    t=2*pi*np.arange(size)/size
    f=m*(1-np.cos(t[:,None]))/4
    g=(j*(1-np.cos(t[None,:])) if j else np.sin(t[None,:]))/5
    T,D=metric(f,g,1.)
    jac=.5*(1-f*f*g*g)*20*(2*pi)**2
    longitudinal=.5*(T[...,0,0]-T[...,3,3])
    return dict(m=m,j=j,n=size,full=np.mean(jac*(T[...,1,1]+longitudinal)),
                omitted=np.mean(jac*longitudinal),ref=(2*pi)**2*m*j)


def compute():
    a,b=series(24),series(40)
    return dict(read=[read(m,h,a,b) for h in (.04,.02,.01) for m in (-2,-1,0,1,2)],
                grid=[sphere(m,s,b) for s in (64,128,256) for m in (-1,0,1)],
                ripple=[ripple(j,s) for s in (64,128,256) for j in (16,64,256)],
                contact=[pressure(m,j,s) for s in (32,64,128) for m in (-1,1) for j in (0,1)])


def need(x,key):
    if not x:
        raise ValueError(key)


def audit(dct):
    r,g,p,t=(dct[k] for k in ('read','grid','ripple','contact'))
    need([len(r),len(g),len(p),len(t)]==[15,9,9,12],'inventory')
    for row in r:
        need(row['series']<1e-12 and row['gram']<2e-12 and row['D']>0
             and row['B']>0 and row['count']==row['m'],'read')
    errors=[]
    for group,size,limit,floor in ((r,5,2e-5,1e-6),(g,3,2e-4,1e-8)):
        fine=max(x['err'] for x in group[-size:])
        coarse=max(x['err'] for x in group[-2*size:-size])
        need(fine<limit and (fine<floor or fine*3<coarse),'resolution')
        errors.append(fine)
    need(max(x['erry'] for x in r[-5:])<2e-6 and r[-1]['pressure']>r[-5]['pressure'],'signed')
    need(max(x['unit'] for x in g)<2e-11,'sphere')
    for x,y in zip(p[-3:],p[-6:-3]):
        need(x['end']<2e-9 and x['after']<5e-4 and x['err']<2e-6
             and x['pure']>0>x['slope'] and
             (x['after']<1e-8 or 3*x['after']<y['after']),'ripple')
    for x,y in zip(t[-4:],t[-8:-4]):
        need(max(abs(x['full']-y['full']),abs(x['full']-x['ref']))<2e-10,'integral')
    return dict(angle=errors[0],grid=errors[1],unit=max(x['unit'] for x in g),
                gram=max(x['gram'] for x in r),series=max(x['series'] for x in r))


def mutations(data):
    for group,key,val in (('read','count',0),('contact','full',data['contact'][-1]['omitted']),
                          ('ripple','after',2.),('grid','err',.5)):
        x=deepcopy(data)
        x[group][-1][key]=val
        yield x
