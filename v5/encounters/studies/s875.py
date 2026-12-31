from pathlib import Path
from math import hypot,cos,sin,pi,fsum
from cmath import exp
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def compute_data():
    m=.75
    k=1.2
    M=hypot(k,m)
    xi=.5
    w=hypot(xi,M)
    z=.7-.2j
    t=-.1-.9j
    grad=.3+.1j
    def read(phi):
        u=exp(1j*phi)
        val,vel,space,dy=[(u*j).real for j in (z,t,grad,1j*k*z)]
        return [.5*(vel**2+space**2+dy**2+m**2*val**2),-vel*dy,
                .5*(vel**2+space**2+M**2*val**2)]
    obs=[fsum(read(2*pi*i/8)[j] for i in range(8))/8 for j in range(3)]
    def parts(z,t):
        j=-(z.conjugate()*t).imag
        return [.5*(abs(t)**2+w*w*abs(z)**2),j,
                .5*(abs(t+1j*M*z)**2+xi**2*abs(z)**2),
                abs((z+t/(1j*w))/2)**2]
    am,ap=.7+.3j,.15-.1j
    minus=am*exp(-1j*w*.33)
    plus=ap*exp(1j*w*.33)
    def osc(tau):
        # Coefficient in d |Z|^2 at order tau^{-2}, excluding the common scale.
        q=exp(1j*(M*tau+pi/4))
        v0=q.conjugate()
        v1=.21j*v0+1j*q/(4*M)
        t0=-1j*M*v0
        t1=-v0/2-1j*M*.21j*v0-q/4
        return 2*(v0.conjugate()*t1+v1.conjugate()*t0).real
    nodes=((-0.41,-.5),(0.,1.),(.41,-.5))
    def delay(D):
        return -.25*fsum(P*Q*osc(D+(u+v)/2) for u,P in nodes for v,Q in nodes)
    def band(M,x,r,sign):
        w=hypot(M,x)
        I=sum((P*Q if r==2 else P*Q**2+sign*P**2*Q)*
              exp(-.5j*((w+M)*(u+v)+x*(v-u))) for u,P in nodes for v,Q in nodes)/2
        return [I.real,I.imag]
    def average(i,j):
        return sum(x**i*y**j for x in (-1,1) for y in (-1,1))/4
    return dict(observed=obs,split=parts(minus+plus,1j*w*(plus-minus)),
                approach=[delay(pi/(4*M)),delay(3*pi/(4*M))],
                second=band(M,xi,2,1),even=band(hypot(1,1)/.8,xi,3,1),
                odd=band(hypot(1,1)/.8,xi,3,-1),zero=band(hypot(1,1)/.8,0,3,-1),
                signs=[average(i,j) for i in range(1,5) for j in range(1,6-i)])

replay_data = compute_data
