from pathlib import Path
from copy import deepcopy
import json
import numpy as np
from scipy.special import roots_legendre

pi=np.pi
grids=(12,18,24)
quad=(48,96,192)
kappas=(.16,.08,.04,.02)


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def rms(X):
    return float(np.sqrt(np.mean(np.abs(X)**2)))


def peak(X):
    return float(np.max(np.abs(X)))


def dot(a,b):
    return np.sum(a*b,axis=-1)


def rot(i,t):
    a,b=(i+1)%3,(i+2)%3
    M=np.zeros(t.shape+(3,3))
    M[...,i,i]=1
    M[...,a,a]=M[...,b,b]=np.cos(t)
    M[...,b,a]=np.sin(t)
    M[...,a,b]=-np.sin(t)
    return M


def field(n):
    x,y,z=np.meshgrid(*([2*pi*np.arange(n)/n]*3),indexing='ij')
    a=.6
    b=np.sqrt(1-a*a)
    l=a/b
    F=rot(2,.4*np.sin(x+y))@rot(1,.5*np.cos(y+z))@rot(0,.3*np.sin(z+x))@rot(2,.2*np.cos(x))
    N,U,m=[F[...,i] for i in range(3)]
    def der(f,i):
        k=np.fft.fftfreq(n,1/n)
        k[n//2]=0
        shape=[1]*f.ndim
        shape[i]=n
        return np.fft.ifft(np.fft.fft(f,axis=i)*(1j*k.reshape(shape)),axis=i).real
    def grad(f):
        return np.stack([der(f,i) for i in range(3)])
    def div(H):
        return sum(der(H[i],i) for i in range(3))
    def sq(G):
        return np.sum(G*G,axis=0)
    A=dot(U,grad(N))
    dm=grad(m)
    D=div(A)/b
    V=(np.sum(A[...,None]*dm,axis=0)/b+b/2*np.cross(m,div(dm)))/l
    C=a/2*sq(A)-b*b/(4*a)*np.sum(dot(dm,dm),axis=0)+b**4/(2*a)*sq(dot(N,dm))
    samples=[]
    for phase in 2*pi*np.arange(8)/8:
        n0=N*np.cos(phase)+U*np.sin(phase)
        u0=-N*np.sin(phase)+U*np.cos(phase)
        dn=grad(n0)
        Hg=np.cross(n0,b*dn+(a*a/b)*dot(dn,u0)[...,None]*u0)
        samples.append(div(Hg))
    H=np.array(samples)
    mean=H.mean(axis=0)
    length=dot(H,m)
    length_bar=length.mean(axis=0)
    ang=(mean-length_bar[...,None]*m)/l
    co=(length[0]-length[2])/2
    si=(length[1]-length[3])/2
    error=0.
    clock=0.
    for phase in 2*pi*np.arange(1,9)/8:
        n0=N*np.cos(phase)+U*np.sin(phase)
        oscill=(co*np.sin(2*phase)+si*(1-np.cos(2*phase)))/(2*a)
        p2=sq(dot(n0,dm))
        error=max(error,peak((length_bar-D)*phase/a+oscill+b/(2*a)*(p2-sq(dot(N,dm)))))
        clock=clock+(b**3*oscill+a/2*(sq(A)-b*b*p2))/8
    xi=np.stack((np.sin(z+x),np.cos(y+z),np.cos(x)),axis=-1)
    def energy(t):
        R=rot(0,t*xi[...,0])@rot(1,t*xi[...,1])@rot(2,t*xi[...,2])
        r=R @ F
        return np.mean(sq(dot(grad(r[...,0]),r[...,1]))/(2*b)+b/4*np.sum(dot(grad(r[...,2]),grad(r[...,2])),axis=0))
    num=(energy(1e-5)-energy(-1e-5))/2e-5
    exact=-np.mean(dot(mean,xi))
    row=dict(n=n,D=rms(D),V=rms(V),C=rms(C),variation=num,flux=exact,
             dD=peak(D-length_bar),dV=peak(V-ang),dL=error,dC=peak(C-clock),dH=abs(num-exact))
    return row,D


def eigens():
    y,w=roots_legendre(32)
    rows=[]
    for frac in (.2,.5,1.):
        x=2*pi*frac
        u=np.array([np.cos(x*(1+y)/2),np.sin(x*(1+y)/2)])
        vals=np.linalg.eigvalsh((u*w)@u.T/2)
        ref=(1+np.array([-1,1])*abs(np.sin(x))/x)/2
        rows.append(dict(frac=frac,lo=vals[0],hi=vals[1],err=peak(vals-ref)))
    return rows


def rk4(fun,x,dt):
    k1=fun(x)
    k2=fun(x+.5*dt*k1)
    k3=fun(x+.5*dt*k2)
    k4=fun(x+dt*k3)
    return x+dt/6*(k1+2*k2+2*k3+k4)


def slow(D):
    b=.8
    tau=.8
    n=len(D)
    k=np.fft.fftfreq(n,1/n)
    om=b*np.sqrt(sum(v*v for v in np.meshgrid(k,k,k,indexing='ij')))
    src=b**3*np.fft.fftn(D)
    goal=src*tau*np.sinc(om*tau/pi)
    def fun(z):
        return np.stack((z[1],src-om**2*z[0]))
    rows=[]
    for steps in (8,16,32,64):
        z=np.zeros((2,)+D.shape,dtype=complex)
        for _ in range(steps):
            z=rk4(fun,z,tau/steps)
        rows.append(dict(steps=steps,rate=rms(np.fft.ifftn(goal)),error=rms(np.fft.ifftn(z[1]-goal))))
    return rows


def period(n):
    y,w=roots_legendre(n)
    c=np.cos(pi*(1+y))**2
    k=.16
    def cycle(a,r,k=k):
        h=np.sqrt(1/(1-a*a)+k*k*r)
        inv=h/np.sqrt(h*h-1-k*k*c)
        return pi*np.sum(w*inv),-k/h*np.sum(w*inv*c)/np.sum(w*inv)
    def lag(a,r):
        return cycle(a,r)[0]-2*pi/a
    lo,hi=0.,1.
    for _ in range(55):
        mid=(lo+hi)/2
        if lag(.6,mid)>0:
            lo=mid
        else:
            hi=mid
    r=(lo+hi)/2
    T,J=cycle(.6,r)
    row=dict(n=n,a6zero=lag(.6,0),a6one=lag(.6,1),a8zero=lag(.8,0),a8one=lag(.8,1),
             root=r,T=T,J=J,err=abs(lag(.6,r)))
    rows=[]
    for s in kappas:
        T,_=cycle(.6,1,s)
        coef=(2*pi/T-.6)/s**2
        pred=.8**2/(2*.6)*(.8**2-.5)
        rows.append(dict(k=s,coef=coef,pred=pred,err=abs(coef-pred)))
    return row,rows


def exact(row):
    k=.16
    a=.6
    T=2*pi/a
    l0=a/np.sqrt(1-a*a)
    theta=np.arccos(np.sqrt(row['root']))
    def h(z):
        return np.sqrt(1+z[1]**2+(k*np.cos(z[0]))**2)
    def fun(z):
        c,s=np.cos(z[0]),np.sin(z[0])
        return np.array([z[1],k*k*s*c,-k*c*c])/h(z)
    def pair(z):
        c,s=np.cos(z[0]),np.sin(z[0])
        return np.array([c,s,-s*z[1],c*z[1]])
    rows=[]
    for n in (32,64,128,256):
        z=np.array([theta,l0,0.])
        h0=h(z)
        F=pair(z)
        eh=0.
        half=[]
        full=[]
        for i in range(1,2*n+1):
            z=rk4(fun,z,T/n)
            eh=max(eh,abs(h(z)-h0))
            if i%(n//2)==0:
                if i%n:
                    half.append(peak(pair(z)+F))
                else:
                    full.append(peak(pair(z)-F))
        J=z[2]/(2*T)
        rows.append(dict(n=n,h=eh,half=half,full=full,J=J,
                         error=max(eh,max(half),max(full),abs(J-row['J']))))
    return rows


def compute():
    jets=[]
    for n in grids:
        row,D=field(n)
        jets.append(row)
    q=[]
    for n in quad:
        row,f=period(n)
        q.append(row)
    return dict(jets=jets,eigen=eigens(),wave=slow(D),quad=q,clock=f,cycle=exact(q[-1]))


def audit(d):
    def delta(rows,keys):
        return max(abs(rows[-1][k]-rows[-2][k]) for k in keys)
    def ratio(rows,key='error'):
        return rows[-1][key]/max(rows[-2][key],1e-12)
    require([len(d[k]) for k in ('jets','eigen','wave','quad','clock','cycle')]==[3,3,4,3,4,4],'count')
    j=d['jets'][-1]
    require(j['dV']<2e-6 and j['V']>1e-4,'plane')
    require(j['dC']<2e-6 and j['C']>1e-4,'clock')
    dj=delta(d['jets'],('D','V','C','variation'))
    require(j['D']>1e-4 and max(dj,j['dD'],j['dL'],j['dH'])<2e-6,'jet')
    require(all(x['err']<1e-11 and x['lo']>0 for x in d['eigen']),'eigen')
    w=d['wave']
    require(w[-1]['rate']>1e-4 and w[-1]['error']<2e-6 and ratio(w)<.15,'wave')
    q=d['quad'][-1]
    require(q['a6zero']>0>q['a6one'] and min(q['a8zero'],q['a8one'])>0,'edge')
    dq=delta(d['quad'],('root','T','a6zero','a6one','a8zero','a8one'))
    require(max(dq,q['err'])<1e-10 and 0<q['root']<1,'root')
    z=d['cycle']
    require(max(z[-1]['full']+z[-1]['half']+[z[-1]['h'],z[-1]['error'],abs(z[-1]['J']-q['J'])])<2e-7
            and ratio(z)<.15 and abs(z[-1]['J'])>1e-3,'pair')
    f=d['clock']
    require(f[-1]['err']<1e-3 and ratio(f,'err')<.35,'frequency')
    return dict(dj=dj,dq=dq,wave_ratio=ratio(w),cycle_ratio=ratio(z),freq_ratio=ratio(f,'err'))


def mutations(d):
    for k in ('plane','clock','wave','edge','pair'):
        x=deepcopy(d)
        j=x['jets'][-1]
        if k=='plane':
            j['dV']=j['V']
        if k=='clock':
            j['dC']=j['C']
        if k=='wave':
            x['wave'][-1]['rate']=0.
        if k=='edge':
            x['quad'][-1]['a8one']=0.
        if k=='pair':
            x['cycle'][-1]['full'][-1]=1.
        yield x
