from pathlib import Path
from copy import deepcopy
from math import factorial
import json
import numpy as np
from scipy.integrate import cumulative_trapezoid, cumulative_simpson, simpson

pi=np.pi
mesh=(128,256,512)
grids=(32,64,128)
signs=(1,-1)
orders=6
degree=26
width=.001
radius=.5
slope=1.
azimuths=16


def require(ok,key):
    if not ok:
        raise ValueError(key)


def err(x):
    return float(np.max(np.abs(x)))


def probe(n,sigma,flip):
    phi=pi/2+width*np.arange(-1,2)
    chi=slope*radius*np.cos(phi)
    state=np.zeros((3,n+1+9))
    state[:,:n+1]=(sigma*phi+pi*flip-chi)[:,None]
    state[:,n+1]=1.
    state[:,n+5]=state[:,n+9]=np.cos(chi)
    state[:,n+6]=np.sin(chi)
    state[:,n+8]=-np.sin(chi)
    def rhs(X):
        d=np.empty_like(X)
        d[:,:n+1]=-cumulative_trapezoid(np.sin(X[:,:n+1]),dx=2*pi/n,initial=0.)
        curvature=-d[:,n:n+1]
        P,E,H=X[:,n+1:].reshape(3,3,3).transpose(1,0,2)
        d[:,n+1:]=np.concatenate((E,-P+curvature*H,-curvature*E),axis=1)
        return d
    out=[]
    count=n//8
    dt=.01/count
    k=-rhs(state)[1,n]
    for i in range(1,count+1):
        a=rhs(state)
        b=rhs(state+dt*a/2)
        c=rhs(state+dt*b/2)
        f=rhs(state+dt*c)
        state+=dt*(a+2*b+2*c+f)/6
        if i in (count//4,count//2,count):
            P,E,H=state[:,n+1:].reshape(3,3,3).transpose(1,0,2)
            F=i*dt
            pphi=(P[2]-P[0])/(2*width)
            aval=E[1]@pphi
            value=aval/(slope*radius*F*F)
            pred=-pi*sigma*(-1)**flip
            out.append(dict(n=n,s=sigma,flip=flip,F=F,k=k,a=aval,value=value,pred=pred,
                            error=abs(value-pred),axis=H[1]@pphi))
    return out


def jet(sigma):
    n=orders
    x=np.zeros(n+1)
    sn=np.zeros_like(x)
    cs=np.zeros_like(x)
    x[0]=sigma*pi/2
    sn[0]=sigma
    for j in range(1,n+1):
        x[j]=-sn[j-1]/j**2
        for h in range(1,j+1):
            sn[j]+=h*x[h]*cs[j-h]/j
            cs[j]-=h*x[h]*sn[j-h]/j
    kap=np.array([-j*x[j]*(2*pi)**j for j in range(1,n+1)])
    vectors=[np.zeros((n+1,3))]
    vectors[0][0,2]=1.
    for j in range(n):
        U=vectors[j]
        V=np.zeros_like(U)
        for k in range(n-j):
            d=(k+1)*U[k+1]
            d+=np.cross([0.,0.,1.],U[k])
            d+=np.cross([1.,0.,0.],sum(kap[h]*U[k-h] for h in range(k+1)))
            V[k,:2]=U[k,:2]+np.array([-d[1],d[0]])
            V[k,2]=-.5*sum(vectors[h][p]@vectors[j+1-h][k-p]
                             for h in range(1,j+1) for p in range(k+1))
        vectors.append(V)
    got=np.stack([z[0] for z in vectors])
    want=np.array([[((1j*2*pi*sigma)**j).imag,0.,((1j*2*pi*sigma)**j).real]
                   for j in range(n+1)])/np.array([factorial(j) for j in range(n+1)])[:,None]
    tail=(2*pi)**(degree+1)/factorial(degree+1)/(1-2*pi/(degree+2))
    return dict(s=sigma,k=kap.tolist(),got=got.tolist(),expected=want.tolist(),
                error=err(got-want),tail=tail)


def read(n,sigma):
    v=np.arange(-2,n+3)/n
    lam=v[:,None,None]
    beta=pi*(1-v[None,:,None]) if sigma else np.zeros((1,n+5,1))
    phi=sigma*2*pi*np.arange(azimuths)[None,None,:]/azimuths
    c=np.cos(beta)
    x,y,z=np.broadcast_arrays(c,-lam*np.sin(beta)*np.sin(phi),lam*np.sin(beta)*np.cos(phi))
    r=np.sqrt(x*x+y*y+z*z)
    # Rodrigues with regular values at zero.
    si=-2*pi*np.sinc(2*r)
    co=2*pi*pi*np.sinc(r)**2
    u=si*y+co*z*x
    v=-si*x+co*z*y
    w=1-co*(x*x+y*y)
    a=np.cos(2*pi*c)
    b=np.sin(2*pi*c)
    field=np.stack([u,a*v-b*w,b*v+a*w],axis=-1)
    def dr(x):
        return n/12*(8*(x[3:-1]-x[1:-3])-(x[4:]-x[:-4]))
    dl=dr(field)[:,2:-2]
    du=dr(field.swapaxes(0,1)).swapaxes(0,1)[2:-2]
    field=field[2:-2,2:-2]
    k=np.fft.fftfreq(azimuths,1/azimuths)
    k[azimuths//2]=0.
    dp=np.fft.ifft(np.fft.fft(field,axis=2)*(1j*k[:,None]),axis=2).real
    E=np.cross(field,dl)
    a=np.sum(E*du,axis=-1)
    b=np.sum(E*dp,axis=-1)
    def primitive(x):
        return cumulative_simpson(x,dx=1/n,axis=0,initial=0)
    area=np.mean(primitive(a)*b-primitive(b)*a,axis=-1)
    H=-simpson(simpson(area,dx=1/n),dx=1/n)/(8*pi)
    return dict(n=n,s=sigma,H=H,expected=-sigma,error=abs(H+sigma),
                unit=err(np.sum(field**2,axis=-1)-1),end=err(field[-1,...,0]))


def compute():
    return dict(local=[x for n in mesh for s in signs for flip in (0,1) for x in probe(n,s,flip)],
                jets=[jet(s) for s in signs],
                sweep=[read(n,s) for n in grids for s in (*signs,0)])


def audit(d):
    ratios=[]
    shift=0.
    for s in signs:
        for flip in (0,1):
            rows=[x for x in d['local'] if x['s']==s and x['flip']==flip]
            rows.sort(key=lambda x:(x['n'],-x['F']))
            y=rows[-1]
            label='hidden' if flip else 'mixed'
            require(abs(y['value']+pi*s*(-1)**flip)<.003 and abs(y['k']-2*pi*s*(-1)**flip)<1e-10,label)
            ratio=y['error']/max(1e-10,rows[-2]['error'])
            shift=max(shift,*(abs(x['value']-z['value']) for x,z in zip(rows[-3:],rows[-6:-3])))
            require(ratio<.6 and shift<1e-5,'local')
            ratios.append(ratio)
    require(max(max(x['error'],err(np.array(x['got'])-np.array(x['expected']))) for x in d['jets'])<1e-7
            and max(x['tail'] for x in d['jets'])<.01,'jet')
    change=0.
    for s in (*signs,0):
        rows=[x for x in d['sweep'] if x['s']==s]
        x=rows[-1]
        change=max(change,abs(x['H']-rows[-2]['H']))
        require(abs(x['H']+s)<.002 and change<.002,'degree')
        require(max(x['unit'],x['end'])<1e-10,'cap')
    return dict(ratios=ratios,shift=shift,change=change)


def mutations(data):
    for group,i,key,value in [('local',-6,'value',0.),('local',-3,'value',pi),
                              ('jets',0,'got',[[0.,0.,0.]]*7),('sweep',-3,'H',1.),
                              ('sweep',-3,'end',1.)]:
        b=deepcopy(data)
        b[group][i][key]=value
        yield b
