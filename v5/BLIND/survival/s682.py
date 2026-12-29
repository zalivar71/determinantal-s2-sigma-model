import json
from pathlib import Path
import numpy as np

P=Path(__file__).resolve().parents[1]
pi=np.pi
ell=np.sqrt(8/pi)


def encode(x):
    return json.dumps(x,default=float,sort_keys=True,allow_nan=False,indent=2)+'\n'


def bump(x):
    y=np.zeros_like(x)
    mask=abs(x)<1.
    y[mask]=np.exp(1-1/(1-x[mask]**2))
    return y


def radial(dr,outer):
    count=round(2*pi/(.2*dr))
    dt=2*pi/count
    r=(np.arange(round(outer/dr))+.5)*dr
    def coeff(r):
        t=(r/ell)**2
        S=2*t/(1+t*t)
        c=(t*t-1)/(1+t*t)
        q=1/(1+(2*S/r)**2)
        return S,c,q
    S,c,q=coeff(r)
    W=1+q*S*S
    h=r*S
    C=q*q*c+(1-q)*(2-q)/2
    F=q*S**3
    source=c*h+F*(2*(1-q)*(1+2*c)-6*c-2*c+2)/r
    gap=np.max(abs(source-C*h))
    faces=r[:-1]+dr/2
    edge=faces*coeff(faces)[2]*h[:-1]*h[1:]/dr**2
    # Evolve u/h. Using differences of u/h keeps Hh identically zero.
    mass=r*h*h
    velocity=.5j*np.array([0,1,-1])[:,None]*bump(r/(3*ell))
    force=source/h
    now=np.zeros_like(velocity)
    old=-dt*velocity+.5*dt**2*(force+2j*C*velocity)/W
    right=2*W
    back=W+1j*C*dt
    inv=1/(W-1j*C*dt)
    weights=mass*bump(4*(r/ell-1))
    weights/=weights.sum()
    trace=[]
    for i in range(1,8*count+1):
        a0=np.zeros_like(now)
        jump=(now[:,1:]-now[:,:-1])*edge
        a0[:,1:]+=jump
        a0[:,:-1]-=jump
        new=(right*now-back*old+dt**2*(force-a0/mass))*inv
        old,now=now,new
        if i in (count,2*count,4*count,8*count):
            val=(now @ weights)/(dt*i)
            trace.append(dict(turn=i//count,slopes=[[z.real,z.imag] for z in val]))
    return dict(dr=dr,outer=outer,dt=dt,gap=gap,trace=trace)


def path(N):
    s=2*pi*np.arange(N)/N
    scale=1+.12*np.cos(s)
    k=1+.4*np.sin(2*s)
    m=-.24*np.sin(s)/scale+1j*k
    ell_s=scale*np.sqrt((8/pi)/np.mean(abs(m*scale)**2))
    dt=2*pi/N
    dx=1/N
    r=np.exp((np.arange(-5*N,5*N)+.5)*dx)[None,:]
    rr=r/ell_s[:,None]
    S=2*rr**2/(1+rr**4)
    c=(rr**4-1)/(rr**4+1)
    h=r*S
    q=1/(1+(2*S/r)**2)
    power=2*pi*dx*np.sum(r*r*(S*abs(m[:,None]))**2,axis=1)
    measure=np.mean(abs(ell_s*m/2)**2)
    def ds(x):
        return (np.roll(x,-1,axis=0)-np.roll(x,1,axis=0))/(2*dt)
    def dr(x):
        return (np.roll(x,-1,axis=1)-np.roll(x,1,axis=1))/(2*dx*r)
    def adj(x):
        return -dr(x)+(2*c-2)*x/r
    z=(1+.3*np.cos(s)+.2j*np.sin(2*s))[:,None]
    m=m[:,None]
    k=k[:,None]
    b=-m.conj()*q*2*S*S/r
    def op(v):
        return 2*ds(v)+2j*k*c*v+adj(b.conj()*v)-b*(dr(v)+(2*c-1)*v/r)
    F=-h*(ds(m)+c*m*m)+adj(m*m*q*S**3)
    residual=F+op(h*m/2)
    identity=op(h*z)-adj(q*m*r*h*z/2)-2*h*(ds(z)+m*z)
    core=(rr>.75)&(rr<1.25)
    def rms(x):
        return np.sqrt(np.mean(abs(x[core])**2))
    curves=[]
    for a in [1.,2.]:
        speed=np.sqrt((a*np.sin(s))**2+np.cos(s)**2)
        ds0=speed/speed.mean()
        K=a*speed.mean()/speed**3
        normal=(np.cos(s)+1j*a*np.sin(s))/speed
        curves.append(dict(axis=a,k2=np.mean(K*K*ds0),mean=abs(np.mean(normal*K*ds0)),
                           change=measure*np.mean(K*K*ds0)))
    return dict(N=N,balance=power.mean()/(8*pi),change=measure,
                from_work=power.mean()/(4*pi**2),force=rms(residual)/rms(F),
                identity=rms(identity)/rms(op(h*z)),curves=curves)


def compute():
    return dict(radial=[radial(.1,72),radial(.05,72),radial(.1,84)],
                path=[path(64),path(128)])
