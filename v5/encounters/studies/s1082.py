from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def integrate(f,l,u,n=256):
    if l>=u:
        return 0.
    h=(u-l)/n
    return h*(f(l)+f(u)+m.fsum((4 if i%2 else 2)*f(l+h*i)
                                for i in range(1,n)))/3

a=.53
b=m.sqrt(1-a*a)
mu=a/b
pi=m.pi
def bump(t):
    return m.exp(1-1/(1-t)) if t<1 else 0.

# p(y)=y_3 bump(|y|^2); first reduce the azimuth on the incident sphere.
def observed(R,s):
    top=(1-R*R-s*s)/(2*R*s)
    return (mu*R*R*b*b*s*2*pi/3)*integrate(
        lambda v:(R+s*v)*bump(R*R+s*s+2*R*s*v),-1.,top,512)

def g(r):
    return 4*pi*r*bump(r*r)/3

def cap():
    L,D,rho=1.6,15.,1.
    z=.94**(1/3)
    t=(L-z)/b
    R=L+D
    def outer(r):
        return bump(((r**3-.94)/.05)**2)
    I=J=0.
    n=256
    dr=(rho-z)/n
    for j in range(n):
        r=L+(j+.5)*dr
        c=(R*R-D*D-r*r)/(2*D*r)
        w=r-b*t
        U=b*b/(2*r)*integrate(lambda y:y*outer(y),w,rho,64)
        Ut=b**3*w*outer(w)/(2*r)
        Ur=-U/r-Ut/b
        I-=dr*pi*r*r*(1-c*c)*Ur
        J-=dr*pi*r*r*(1-c*c)*Ur*Ut
    return I,J

def compute_data():
    delays=[]
    for R in (1.7,3.8):
        for z in (.12,.44,.73):
            early,late=[observed(R,R+i*z) for i in (-1,1)]
            gap=(early-late)/(mu*b*b*R*z)
            sym=(early+late)/2
            delays.append(abs(gap-integrate(g,z,1.)))
            delays.append(abs(sym-mu*b*b/4*integrate(lambda r:(r*r-z*z)*g(r),z,1.)))
    area=integrate(lambda s:observed(2.,s),1.,3.,256)/b
    pred=a*integrate(lambda r:r**3*g(r),0.,1.)/3
    I,J=cap()
    pairs=[(-1,-1),(-1,1),(1,-1),(1,1)]
    delta=.03
    eps=.013
    energies=[]
    for d in (-delta,delta):
        for e in (-eps,eps):
            q=[mu+i*d+j*e for i,j in pairs]
            energies.append(m.fsum(m.sqrt(1+y*y)-a*y-b for y in q))
    zero=m.fsum(j for i,j in pairs)
    dipole=m.fsum(D*j for D in (15.,-15.) for i,j in pairs)
    # Check local derivatives on the two opposite caps, independently of PDE integration.
    def flux(u):
        dt,dx=.27*u,-.51*u
        d=m.sqrt(1+dx*dx-(a+dt)**2)
        q=(a+dt)/d
        return [-q*dx,-(q-mu)*dx,-dt*dx/d]
    v=1.e-4
    def response(delta):
        return [x-y for x,y in zip(flux(delta+v),flux(delta-v))]
    pos,neg=response(v),response(-v)
    avg=(pos[0]+neg[0])/(4*v)
    res=[(x-y)/(8*v*v) for x,y in zip(pos,neg)]
    return dict(trace=[max(delays),abs(area-pred),area],
                caps=[I,J,abs(zero)+abs(dipole),max(energies)-min(energies)],
                slopes=[abs(avg-.51*mu),abs(res[1]-.27*.51/b**3),
                        abs(res[2]-.27*.51/b),pos[2]/neg[2],pos[0]/neg[0]])

replay_data = compute_data
