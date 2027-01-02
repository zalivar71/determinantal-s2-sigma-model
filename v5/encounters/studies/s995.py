from pathlib import Path
import math as m
from fractions import Fraction as Q
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))
def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))
def mul(c,x):
    return tuple(c*a for a in x)
def norm(x):
    return dot(x,x)
def jet(g,h,v):
    a=1+norm(g)-v[0]**2
    b=dot(g,h)-v[0]*v[1]
    c=1+norm(h)-v[1]**2
    det=Q(a*c-b*b)
    d=Q(m.isqrt(det.numerator),m.isqrt(det.denominator))
    if a<=0 or d<=0 or d*d!=det:
        raise ValueError('root')
    pi=((c*v[0]-b*v[1])/d,(a*v[1]-b*v[0])/d)
    e=d+dot(v,pi)-1
    B=cross(g,h)
    S=tuple(-pi[0]*u-pi[1]*w for u,w in zip(g,h))
    E=sub(mul(v[0],h),mul(v[1],g))
    D=e*e-norm(S)-norm(B)
    q=sub(pi,v)
    tests=[(1+e)**2==1+norm(g)+norm(h)+norm(B)+norm(pi)+norm(S),
           (1+e)*d==1+norm(g)+norm(h)+norm(B),
           norm(q)*(1+e)==D*dot(pi,v),
           sub(mul(e,E),cross(S,B))==sub(mul(q[0],h),mul(q[1],g)),
           dot(E,B)==dot(S,B)==0]
    if not all(tests):
        raise ValueError('jet')
    return (e,)+S+B+E
def avg(j,k,t):
    return tuple(t*a+(1-t)*b for a,b in zip(j,k))
def check(Y):
    e=Y[0]
    S,B,E=Y[1:4],Y[4:7],Y[7:]
    D=e**2-norm(S)-norm(B)
    w=dot(E,B)
    if D<0 or norm(sub(mul(e,E),cross(S,B)))>e*e*D or abs(w)>D:
        raise ValueError('mean')
    return D,w
def travel(x,y):
    j=jet((1,0,-x),(0,1,-y),(x,y))
    c=x*x+y*y
    if j!=(1+c,-x,-y,c,x,y,1,-y,x,0):
        raise ValueError('travel')
    return j
def examples():
    E=jet((Q(3,4),0,0),(0,0,0),(0,Q(3,5)))
    B=jet((0,Q(3,4),0),(0,0,Q(3,4)),(0,0))
    M=jet((1,0,0),(0,Q(4,5),0),(Q(3,5),0))
    N=jet((0,0,1),(1,0,0),(0,0))
    j=[E,B,M,N,travel(1,2),travel(Q(-2,3),Q(1,2)),travel(-1,0),
       jet((1,2,2),(2,1,-2),(0,0))]
    count=0
    for a in j:
        for b in j:
            for t in (Q(0),Q(1,5),Q(1,2),Q(3,4)):
                check(avg(a,b,t))
                count+=1
    v=avg(travel(1,2),travel(3,2),Q(1,2))
    return {'jets':[len(j),count],
            'means':[float(x) for pair in ((E,B),(M,N)) for x in check(avg(*pair,Q(1,2)))],
            'travel':[float(x) for x in check(v)]+[float(v[0]),float(v[3])]}
def profiles(n,atom):
    mass=0.
    energy=0.
    moment=0.
    speed=0.
    position=0.
    maxpos=0.
    for i in range(n):
        m0=float(i==0) if atom else 1/n
        for sign in (-1,1):
            v=sign*m.sqrt(n*m0)
            dt=.5/n
            mass+=dt
            speed+=v*dt
            energy+=v*v*dt
            moment+=v*v*dt*(i+.5)/n
            position+=v*dt
            maxpos=max(maxpos,abs(position))
    return [mass,speed,energy,moment,maxpos]
def compute_data():
    d=examples()
    d['sharp']=[1/m.hypot(1,2.**-k) for k in (0,4,8)]
    for n in (16,64):
        for atom in (True,False):
            d[('atom' if atom else 'flat')+str(n)]=profiles(n,atom)
    # w=eps/z^2, integrate j=16 eps^2 r^2/(r^4+eps^2)^2 on r<1
    def disc(eps):
        n=512
        f=lambda r:4*eps**2*r**3/(r**4+eps**2)**2
        return (f(0)+f(1)+m.fsum((2+2*(i%2))*f(i/n) for i in range(1,n)))/(3*n)
    d['disc']=[disc(2.**-k) for k in (0,2,4)]
    return d

replay_data = compute_data
