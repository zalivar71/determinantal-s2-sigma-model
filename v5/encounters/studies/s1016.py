import json
import math as m
from pathlib import Path
from random import Random

p = Path(__file__).resolve().parents[1]
pi = m.pi


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n'


def dot(x, y):
    return (x.conjugate()*y).real


def wedge(x, y):
    return (x.conjugate()*y).imag


def norm2(a):
    return sum(t*t for t in a)


def scalar(a, b):
    return sum(x*y for x, y in zip(a, b))


def jet(G, mom):
    h = m.sqrt(1+sum(abs(x)**2 for x in G)+abs(mom)**2 +
               sum(dot(mom, x)**2+wedge(G[i-2], G[i-1])**2 for i,x in enumerate(G)))
    v = (mom+sum(x*dot(mom, x) for x in G))/h
    S = [-dot(mom, x) for x in G]
    B = [wedge(G[i-2], G[i-1]) for i in range(3)]
    E = [wedge(v, x) for x in G]
    e = h-1
    # Diagonalise A by the phase of the complex quadratic moment.
    cols = [1j*mom]+G
    t = sum(x*x for x in cols)
    rot = m.atan2(t.imag, t.real)/2
    unit = complex(m.cos(rot), -m.sin(rot))
    c = [unit*x for x in cols]
    a = m.sqrt(1+sum(x.real**2 for x in c))
    b = m.sqrt(1+sum(x.imag**2 for x in c))
    w = complex(c[0].real/a, -c[0].imag/b)
    rhs = (a-b-dot(c[0], w))**2+e**2*abs(w)**2
    lhs = e**2-norm2(B)-sum(dot(x,w)**2 for x in c[1:])
    R = [e*E[i]-S[i-2]*B[i-1]+S[i-1]*B[i-2] for i in range(3)]
    err = max(abs(lhs-rhs), abs(e*e-norm2(S)-norm2(B)-(a-b)**2),
              max(abs(x-(a-b)*dot(y,w)) for x,y in zip(R,c[1:])))/h**2
    return [e]+S+B+E, err


def defects(v):
    e, S, B, E = v[0], v[1:4], v[4:7], v[7:]
    lhs = m.hypot(scalar(S,B), scalar(E,B))
    rhs = e*e-norm2(S)-norm2(B)
    return lhs, rhs


def checks():
    rng = Random(1016)
    err = ratio = test = 0.
    for j in range(240):
        def z():
            return 10**rng.uniform(-1.5, 1.5)*complex(rng.uniform(-1,1),rng.uniform(-1,1))
        values = []
        for _ in range(3):
            v, r = jet([z(),z(),z()],z())
            err = max(err, r)
            values.append(v)
        v = list(map(sum,zip(*values)))
        l,d = defects(v)
        ratio = max(ratio,2*l/d)
        for n in (v[4:7], v[1:4], v[7:], [1.,0.,0.]):
            test = max(test,(abs(scalar(v[4:7],n)) + m.hypot(scalar(v[1:4],n),
                       scalar(v[7:],n)))/(v[0]*m.sqrt(norm2(n))))
    return [err,ratio,test]


def two(t,f,phase):
    x = jet([t,1j*t,0],0)[0]
    y = jet([0,0,t],-t*complex(m.cos(phase),m.sin(phase)))[0]
    avg = [(1-f)*a/x[0]+f*b/y[0] for a,b in zip(x,y)]
    l,d = defects(avg)
    return l/d


def quad(fun, a, b, n=256):
    return sum((1 if j in (0,n) else 4 if j%2 else 2)*fun(a+(b-a)*j/n)
               for j in range(n+1))*(b-a)/(3*n)


def ring(lam):
    # k=2, radii 1 and 2, one quarter of a history plus three quarters quiet.
    k = 2
    def angle(r):
        return 2*m.atan((r/lam)**k)
    def base(r):
        return k*m.sin(angle(r))/r if r else 0.
    def substitute(r):
        a = angle(r)
        u = 2*m.asin(.5*m.sin(a/2))
        du = .5*base(r)*m.cos(a/2)/m.cos(u/2)
        return du, k*m.sin(u)/r if r else 0.
    def charge(r):
        x,y = substitute(r)
        return 2*pi*r*x*y
    def energy(r):
        x,y = substitute(r)
        return 2*pi*r*(m.sqrt((1+x*x)*(1+y*y))-1)
    A = 4*pi*k/(1+lam**(2*k))
    cost = quad(lambda r: 2*pi*r*base(r)**2, 1., 2.)
    alt = quad(energy,1.,2.)
    err = max(abs(quad(charge,0.,1.,1024)-A/4),
              abs(quad(charge,1.,2.)-cost/4),
              abs(cost-(4*pi*k/(1+(lam/2)**(2*k))-A)))
    def margin(a,U):
        # T=Z=1, W=U
        C = max(2*pi,2*(1+8*pi)/pi)
        return abs(m.remainder(a,4*pi))-(1+C+2+m.sqrt(2))*U
    return [err,cost,alt,margin(A,cost),margin(A/4,cost/4),margin(A/4,alt)]


def compute_data():
    return dict(jet=checks(),
                two=[[two(.002,f,x) for f in (.25,.05,.01,.002)]
                     for x in (0.,.9,pi/2)],
                ring=[ring(lam) for lam in (.25,.125,.0625)])

replay_data = compute_data
