import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss

P=Path(__file__).resolve().parents[1]
pi=np.pi
n=6
A=4*pi*n
Cn=4*pi*pi/(n*n*np.sin(pi/n))
d=A/(n*n*Cn)
vn=(1/np.sinc(2/n)-1/np.sinc(1/n)**2)/(4*n*n)


def encode(x):
    return json.dumps(x,default=float,sort_keys=True,allow_nan=False,indent=2)+'\n'


def special(N):
    # Radial period quadrature of 678, using the polar angle as independent variable.
    angle=2*pi*4/n
    nodes,weights=leggauss(48)
    phi,weights=pi*(nodes+1)/2,weights*pi/2

    def period(e):
        root=lambda z: z*z/2-np.log(z)-e
        lo=brentq(root,np.exp(-e-1),1.,xtol=5e-15)
        hi=brentq(root,1.,2+2*np.sqrt(e),xtol=5e-15)
        z=lo+(hi-lo)*(1-np.cos(phi))/2
        return (hi-lo)*np.dot(weights,np.sin(phi)/np.sqrt(-2*root(z))),hi
    e=brentq(lambda en:period(en)[0]-angle,.55,2.,xtol=2e-12)
    hi=period(e)[1]
    sol=solve_ivp(lambda t,y:[y[1],1/y[0]-y[0]],[0,angle],[hi,0.],
                  method='DOP853',rtol=1e-12,atol=1e-14,t_eval=np.linspace(0,angle,N+1))
    if not sol.success:
        raise ValueError('trajectory')
    z,q=sol.y
    closure=max(abs(z[-1]-hi),abs(q[-1]),abs(np.exp(1j*n*angle)-1))
    z,q=z[:-1],q[:-1]
    ell=np.sqrt(d)/z
    m=n*z*(-q+1j*z)
    mp=-n*d/ell**2-m*m/n
    x=-q/(2*z)
    return angle,z*z,ell,m,mp,x,closure


def direct(N,kind,extent=2):
    if kind=='special':
        period,rate,ell,m,mp,x,closure=special(N)
    else:
        period=2*pi
        t=np.arange(N)*period/N
        ell=1+.2*np.cos(t)
        a=-n*.2*np.sin(t)/ell
        sign=1 if kind=='general' else -1
        m=a+1j*sign*(1+.5*np.sin(2*t))
        mp=-n*.2*np.cos(t)/ell-a*a/n+1j*sign*np.cos(2*t)
        ed=Cn*ell**2*abs(m)**2/(2*A)
        xf=np.fft.fft(ed)
        xf[0]=0
        xf[1:]/=1j*np.fft.fftfreq(N,1/N)[1:]
        x=np.fft.ifft(xf).real
        rate=np.ones(N)
        closure=0.

    def avg(y):
        return np.sum(y/rate)/np.sum(1/rate)

    E=A+Cn*ell**2*abs(m)**2
    C=2*A/avg(E)
    lam=C**3*vn*avg(ell**4*((m.conj()*mp).imag+2*m.imag*abs(m)**2/n))
    omit=C**3*vn*avg(ell**4*(2*m.imag*abs(m)**2/n))
    J=ell**2*m.imag/n
    if kind=='special':
        alt=2*vn*n*n*d*avg(J)
    else:
        alt=None

    def diff(f,axis,step):
        return (np.roll(f,2,axis)-8*np.roll(f,1,axis)+8*np.roll(f,-1,axis)
                -np.roll(f,-2,axis))/(12*step)

    dr=4/(2*N)
    r=np.exp(-extent+(np.arange(extent*N)+.5)*dr)[None,:]
    S=1/np.cosh(n*np.log(r/ell[:,None]))
    h=n*S/r
    c=np.tanh(n*np.log(r/ell[:,None]))
    q=1/(1+h*h)
    W=1+q*abs(m[:,None])**2*S**2
    mu1=n*Cn*ell**2/(2*A)
    V=1j*h*(m[:,None]*(r*r/(2*n)-mu1[:,None])+x[:,None])
    v_s=rate[:,None]*diff(V,0,period/N)
    dv=(diff(V,1,dr)+(n*c+1)*V)/r
    # Avoid wrapping the radial derivative at either end.
    dv[:,[0,1,-2,-1]]=m[:,None]*(1j*h*r/n)[:,[0,1,-2,-1]]
    b=-np.conj(m[:,None])*q*n*S*S/r
    BV=-v_s-1j*m.imag[:,None]*c*V+b*dv
    # <V,i(B* - B)V> = 2 Im <V,BV>.
    integrand=(V.conj()*BV).imag+((V.conj()*h).real)*(W-2/C)
    full=-C**3/A*avg(np.sum(2*pi*r*r*dr*integrand,axis=1))
    return dict(N=N,kind=kind,C=C,lam=lam,form=full,omit=omit,special=alt,closure=closure,
                q3=-n*Cn*avg(J),rmin=ell.min(),rmax=ell.max())


def bump(t,center,width):
    x=(t-center)/width
    val=np.zeros_like(t)
    sel=np.abs(x)<1.
    val[sel]=np.exp(1-1/(1-x[sel]**2))
    return val


def pair(N):
    t=(np.arange(N)+.5)*2*pi/N
    ell=1+.16*bump(t,5.,.65)
    a=n*np.fft.ifft(1j*np.fft.fftfreq(N,1/N)*np.fft.fft(np.log(ell))).real
    kc=bump(t,3.55,.45)
    kc/=kc.mean()
    f=2*bump(t,.65,.25)-bump(t,1.9,.5)
    twin=bump(t,.65,.25)-bump(t,1.9,.25)
    def read(k):
        m=a+1j*k
        mp=np.fft.ifft(1j*np.fft.fftfreq(N,1/N)*np.fft.fft(m))
        C=2*A/(A+Cn*np.mean(ell**2*abs(m)**2))
        lam=C**3*vn*np.mean(ell**4*((m.conj()*mp).imag+2*k*abs(m)**2/n))
        return dict(C=C,turns=k.mean(),q3=-Cn*np.mean(k*ell**2),lam=lam)
    plus,minus,zero=map(read,[kc+f,kc-f,twin])
    gap=plus['lam']-minus['lam']
    pred=4*plus['C']**3*vn/n*np.mean(f**3)
    return dict(N=N,plus=plus,minus=minus,zero=zero,gap=gap,pred=pred,
                work=np.max(Cn*ell**2*abs((kc+f)**2-(kc-f)**2)))


def profile(gap,bound):
    # Plancherel, direct unscaled integration and positive omitted tail.
    N=65536
    xi=(np.arange(N)+.5)*bound/N
    val=np.mean(abs(np.expm1(1j*gap*xi**2)/xi)**2)*bound/pi
    return dict(gap=gap,bound=bound,val=val,pred=np.sqrt(2*abs(gap)/pi),tail=4/(pi*bound))


def compute():
    pairs=[pair(N) for N in [1024,2048]]
    gap=pairs[-1]['gap']
    return dict(n=n,d=d,vn=vn,paths=[direct(N,k) for k in ('general','reverse','special')
                                     for N in [128,256]],pairs=pairs,
                profiles=[profile(gap*k,b) for k in [1,4] for b in [100,200]])
