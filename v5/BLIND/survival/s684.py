from pathlib import Path
import json
import numpy as np
from numpy import pi, exp, sqrt, cos, sin
from scipy.optimize import root
from scipy.special import roots_legendre

P=Path(__file__).resolve().parents[1]


def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'


def grid(n):
    return 2*pi*np.arange(n)/n


def plane(n):
    y,w=roots_legendre(n)
    t=(1+y)/(1-y)
    return t,2*pi*w/(1-y)**2


def wind(z):
    return float(np.angle(np.roll(z,-1)/z).sum()/(2*pi))


def diff(x):
    return np.fft.ifft(np.fft.fft(x,axis=0)*(1j*np.fft.fftfreq(len(x),1/len(x))).reshape(
        (len(x),)+(1,)*(x.ndim-1)),axis=0)


def two(n,eps):
    A=8*pi
    t,wt=plane(2*n+8)
    def path(u):
        a=exp(1j*u)
        return eps*(a+.3*a*a),1j*eps*(a+.6*a*a)

    def decode(q):
        y,phi=q.reshape(2,-1)
        return sqrt(A)/pi*exp(y),phi,2*diff(y).real+1j*(1+diff(phi).real)

    def eq(q):
        ell,phi,m=decode(q)
        b,bp=path(grid(n))
        b,bp,m,h=[v[:,None] for v in (b,bp,m,ell**4)]
        c=t*t+abs(b)**2+h
        v=2*t*t*b/c
        weight=wt*16*h*c/(c*c-4*t*t*abs(b)**2)**1.5
        a=bp-m*b
        p=(weight*(abs(a)**2+t*t*abs(m)**2+2*(a.conj()*m*v).real)).sum(1)/4
        M=(weight*(a*(t+v.conj())+m*(t*v+t*t))).sum(1)/4
        C=1-p/A+2*diff(M)/A
        return np.r_[C.real,C.imag+phi.mean()]

    sol=root(eq,np.zeros(2*n),tol=1e-11)
    if not np.max(abs(eq(sol.x)))<1e-10:raise ValueError("residual")
    k=2*n+1
    u=grid(k)
    e=exp(1j*np.outer(u,np.fft.fftfreq(n,1/n)))
    q=(e@(np.fft.fft(sol.x.reshape(2,n),axis=1).T/n)).real.T
    ell,phi,m=decode(q)
    B=ell**2*exp(1j*(u+phi))
    t,wt=plane(3*n)
    z=sqrt(t[:,None])*exp(1j*grid(4*n))
    b,bp=path(u)
    def direct(bv,dv,Bv,mv):
        den=z*z-bv
        w=Bv/den
        wz=-2*z*w/den
        wu=w*(mv+dv/den)
        wt2=4*wt[:,None]/((1+abs(w)**2)**2*z.shape[1])
        return np.sum(wt2*abs(wu)**2),-np.sum(wt2*z.real*wu*wz.conj())

    p,M=np.array([direct(*v) for v in zip(b,bp,B,m)]).T
    C=1-p/A+2*diff(M)/A
    # Hold B fixed and change the speed of passage through the pole path.
    control=None
    if eps:
        r,s=np.array([direct(bi,di,A/pi**2,0.) for bi,di in zip(b,bp)]).T
        fac=A/r.real.mean()
        control=float(np.max(abs(1+fac*(2*diff(s)-r)/A)))
    # Solve y_tt + j^2 y = 2 j^2 exp(-ijt) B_j with zero data.
    modes=np.fft.fftfreq(k,1/k)
    T=2*pi
    time=T*grid(4*k)/(2*pi)
    j=modes[:,None]
    integ=(2*j*sin(j*(T-time))*exp(-1j*j*time)).mean(1)
    outer=np.fft.ifft(np.fft.fft(B)*integ)
    alpha=grid(32)
    signal=outer[:,None]*2*cos(alpha)*exp(-2j*alpha)
    coef=np.fft.fft(signal,axis=1)/32
    return dict(n=n,eps=eps,err=float(max(abs(C))),mean=float(p.real.mean()/A),
                width=float(np.ptp(ell)),phase=float(np.ptp(phi)),
                fixed=control,tail=float(2*pi*np.mean(abs(signal)**2)),
                harmonic=float(np.max(abs(coef[:,[-1,-3]]-(B*m)[:,None]))),
                predicted=float(4*pi*np.mean(abs(B*m)**2)),turn=wind(B**2))


def many(n):
    d=3
    A=8*pi*d
    t,wt=plane(2*n)
    z=sqrt(t[:,None])*exp(1j*grid(3*n))
    weights=wt[:,None]/z.shape[1]
    lam=grid(n)
    a=.36+.12*exp(1j*lam)
    b=.46*exp(1j*lam)

    def jet(x,i):
        v=x**d
        den=v*v-b[i]
        w=(v-a[i])/den
        wl=1j*((.36-a[i])+w*b[i])/den
        wz=d*x**(d-1)*(1-2*v*w)/den
        return wz,wl,4*weights/(1+abs(w)**2)**2

    def scale(i):
        wz,wl,W=jet(z,i)
        I=np.sum(W*abs(z*wz)**2)
        logder=np.sum(W*(wl*(z*wz).conj()).real)/I
        l=sqrt(A/I)
        rot=1j*z*wz
        u=wl-logder*z*wz
        h=np.sum(W*(u*rot.conj()).real)/I
        K=l*l*np.sum(W*abs(u-h*rot)**2)
        return l,logder,h,sqrt(K)

    l,r,h,f=np.array([scale(i) for i in range(n)]).T
    S=2*pi*f.mean()
    hol=2*pi*h.mean()
    out=[]
    for lift in [0,1]:
        gap=2*pi*lift/d-hol
        D=sqrt(S*S+A*gap*gap)/sqrt(A)
        speed=S/(D*f)
        omega=h*speed+gap/D
        psi=np.r_[0,np.cumsum((omega/speed)[:-1])]*2*pi/n
        U=l**d*exp(1j*d*psi)
        poles=exp((np.log(.46)+1j*lam[:,None]+2j*pi*np.arange(2*d))/(2*d))
        poles*=l[:,None]*exp(1j*psi[:,None])
        res=np.prod(U[:,None]*(poles**d-U[:,None]*a[:,None]),axis=1)

        # Resolve the turns between knots independently of the disk quadrature.
        def refined(sub):
            x=grid(n*sub)
            knots=np.linspace(0,2*pi,n+1)
            psi1=np.interp(x,knots,np.r_[psi,2*pi*lift/d])
            l1=np.interp(x,knots,np.r_[l,l[0]])
            u1=l1**d*exp(1j*d*psi1)
            q=exp((np.log(.46)+1j*x[:,None]+2j*pi*np.arange(2*d))/(2*d))
            q*=l1[:,None]*exp(1j*psi1[:,None])
            val=np.prod(u1[:,None]*(q**d-u1[:,None]*(.36+.12*exp(1j*x[:,None]))),axis=1)
            return -wind(val),-wind(val[::-1]),float(max(abs(np.angle(np.roll(val,-1)/val))))
        top,rev,step=refined(16)

        def one(i):
            def fields(X):
                c=exp(-1j*psi[i])/l[i]
                wz,wl,W=jet(c*X,i)
                wz*=c
                wu=speed[i]*wl-(speed[i]*r[i]+1j*omega[i])*X*wz
                return W*abs(wz)**2,W*abs(wu)**2,-W*wu*wz.conj()
            g,p,V=fields(z)
            def varied(e):
                G,B,_=fields(z+e*z*z)
                return np.sum(z.real*(G*abs(1+2*e*z)**2-B))
            e=1e-5
            v=(varied(e)-varied(-e))/(2*e)
            M=(V*z.real).sum()
            return g.sum()/A,p.sum()/A,M.real/A,M.imag/A,v/A,2*np.sum(p*abs(z)**2)/A
        g,p,x,y,v,bound=np.array([one(i) for i in range(n)]).T
        avg=lambda q: float(np.mean(q/speed)*2*pi/D)
        out.append(dict(n=n,lift=lift,D=float(D),hol=float(hol),minspeed=float(min(f)),
                        closure=float(np.mean(omega/speed)*d),sampled=-wind(res),top=top,reverse=rev,step=step,twice=refined(32)[0],
                        h0=float(np.ptp(h*speed)/2),gerr=float(max(abs(g-1))),
                        perr=float(max(abs(p-1))),merr=float(max(abs(x+1j*(y-gap/(2*D))))),
                        force=avg(v),predict=avg(bound),err=float(max(abs(v-bound)))))
    return out


def compute():
    return dict(two=[two(n,e) for n in (17,33) for e in (0.,.15)],
                many=many(32)+many(64)+many(96))
