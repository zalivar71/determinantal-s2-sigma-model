from pathlib import Path
import math
import cmath
import json

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'


def cover(ivals, W=10):
    cuts = sorted({0, 6} | {x for a,b,_ in ivals for x in (a,b)})
    cells = sorted(cuts+[(u+v)/2 for u,v in zip(cuts,cuts[1:])])
    n = len(cells)
    edges = [(i,i-1,0) for i in range(1,n+1)]
    for a,b,w in ivals:
        edges.append((cells.index(a),cells.index(b)+1,w))
    d = [0]+[W]*n
    for _ in range(n):
        for i,j,w in edges:
            d[j] = min(d[j],d[i]+w)
    weights = [v-u for u,v in zip(d,d[1:])]
    return [W-d[-1]]+weights


def compute_data():
    ivals = [(0,2,2),(2,4,3),(4,6,2),(0,3,4),(3,6,4)]
    d = dict(cover=cover(ivals), hole=cover([ivals[0],ivals[2]]))
    R,r = 5,2
    d['gap'] = [2*(R**2-r**2)/(r+math.sqrt(r*r+(1-v*v)*(R*R-r*r)))
                for v in (0,.6,1)]
    b=.8
    d['edge'] = [3+b*4/2,3+4/2]
    d['returned'] = [max(0,98+85-62-100-sum(errors))
                     for errors in ([2,3,2],[8,8,8])]
    m,t = .75,2
    C = cmath.sqrt(m/(2j*math.pi*t))
    d['recovery'] = []
    for lam in (0,1/3,.5):
        g,gx = 0j,0j
        for x,w in ((-1,1),(-3,-lam)):
            g += C*w
            gx += -1j*(m/t)*C*x*w
        d['recovery'].append(-(g.conjugate()*gx).imag/m)
    a=.6

    def H(p0,A,pi,f,B):
        q = m+p0/b
        c = math.cos(f)
        h = math.sqrt(1+pi**2+(q/c)**2+B**2+(b*c*A)**2+(pi*B+b*q*A)**2)
        return (h-a*q-b)/b

    step = 1e-3
    d['curvature'] = []
    for i in range(5):
        def second(s):
            def value(t):
                x = [0.]*5
                x[i] = t
                return H(*x)
            return (value(s)+value(-s)-2*value(0))/(s*s)
        d['curvature'].append((4*second(step/2)-second(step))/3)
    eps,k,T = .125,4.,1.5
    d['oscillation'] = []
    for j in (0,-2,2):
        omega = k/eps+j*m/eps**2
        d['oscillation'].append(abs(k*(cmath.exp(1j*omega*T)-1)/(1j*omega)))
    return d

replay_data = compute_data
