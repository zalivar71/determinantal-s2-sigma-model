from pathlib import Path
from math import sqrt,fsum
from fractions import Fraction as Q
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return -x[0]*y[0]+sum(a*b for a,b in zip(x[1:],y[1:]))


def compute_data():
    a=.6
    v=.17
    b=sqrt(1-a*a)
    t=(a+v)/(1+a*v)
    den=sqrt(1-t*t)
    start=[(t-a)/(1-a*t),t/den,1/den-a*t/den-b,0*t/den]
    # Leading coefficient of S - a j for theta_x=b*h_x, theta_t=a+b^2*k
    start.append(-(1-a*a)*b/sqrt(1-a*a))
    E=(.14,.08,-.06,.03)
    O=(-.21,.04,.05,-.02)
    def shift(s):
        return tuple(x+s*y for x,y in zip(E,O))
    def D(z):
        return tuple(x*(1/sqrt(1+dot(z,z))-1) for x in z)
    plus,minus=shift(1),shift(-1)
    X,Y,Z=dot(E,E),dot(O,O),dot(E,O)
    mix=[(dot(w,w)**2-X*X-Y*Y)/8 for w in (plus,minus)]
    mix.extend([X,Y,Z])
    cross=[(x-y)/2-z for x,y,z in zip(D(plus),D(minus),D(O))]
    L,x,z=7.,3.,1.
    r,d=sqrt(x*x+z*z),sqrt(x*x+(z-L)**2)
    geom=[r,d,1-(x*x+z*(z-L))/(r*d),(x/d)**2,
          x/abs((x/r)*((z-L)/d)-(x/d)*(z/r))]
    i4=Q(2**5,5)
    i6=Q(2**7,7)
    coeff=[i4/4,(i4-i6/4)/8]
    rate=[2*coeff[0]/16,6*coeff[1]/16]
    powers=[v for q in coeff+rate for v in (q.numerator,q.denominator)]
    # Eight-point quadrature on a single polynomial piece.
    def quad(fn,lo,hi):
        half=(hi-lo)/2
        mid=(hi+lo)/2
        return half*fsum(w*(fn(mid-half*t)+fn(mid+half*t)) for t,w in (
            (.1834346424956498,.3626837833783620),(.5255324099163290,.3137066458778873),
            (.7966664774136267,.2223810344533745),(.9602898564975363,.1012285362903763)))
    def f(u):
        return max(0,1-u*u)**3
    def df(u):
        return -6*u*max(0,1-u*u)**2
    def cut(ell):
        def conv(a,b,s):
            return quad(lambda u:a(u)*b(u+s),-1,1-s)
        raw=quad(lambda s:s*conv(df,df,s),ell,2) if ell<2 else 0
        return [raw,ell*conv(f,df,ell)-conv(f,f,ell)]
    def edge(e,c):
        triples=((0,1.1*e,e**3),(c,.4*e**3,.3*e**3),(1,-.8*e,.7*e**3))
        return -sum(w*k*g for w,k,g in triples)
    rim=[edge(e,c) for e in (.2,.1) for c in (0,1)]
    return dict(start=start,mix=mix,cross=cross,geom=geom,powers=powers,
                centre=cut(0),part=cut(.65),outside=cut(2.1),rim=rim)

replay_data = compute_data
