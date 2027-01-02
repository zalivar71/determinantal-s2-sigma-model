import cmath
import math
import json
from pathlib import Path

p = Path(__file__).resolve().parents[1]
pi = math.pi


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n'


def dot(a, b):
    return (a.conjugate()*b).real


def field(a, b, same, R, z):
    l = math.log(R)/3
    c = (a+b)/(l*R)
    t = z-R
    v = t if same else t.conjugate()
    x = 2*a/z+2*b/v+(b-a)/R+c*math.log(abs(t/z))
    dx = -2*a/z**2-2*b/v**2+c*(1/t-1/z).real
    dy = -2j*a/z**2-(2j if same else -2j)*b/v**2-c*(1/t-1/z).imag
    return x, dx, dy


def boundary(a, b, same, R):
    rho, n = R**(2/3), 256
    result = []
    for center, amp in [(0, a), (R, b)]:
        def term(j):
            u = cmath.exp(2j*pi*(j+.5)/n)
            x, dx, dy = field(a, b, same, R, center+rho*u)
            arg = u if same or center == 0 else u.conjugate()
            trace = 2*amp/(arg*rho)/(1+abs(amp/rho)**2)
            return dot(trace-x/2, -dx*u.real-dy*u.imag)
        result.append(2*pi*rho*math.fsum(term(j) for j in range(n))/n
                      -4*pi*abs(amp)**2/(rho*rho+abs(amp)**2))
    return R**2*sum(result)/pi


def pressure(x, dx, dy):
    scale = 1/(1+abs(x/2)**2)
    a, b = scale*dx, scale*dy
    c = (a.conjugate()*b).imag**2
    u, v = abs(a)**2, abs(b)**2
    h = math.sqrt(1+u+v+c)
    return (u-v+c-v*v)/(h*(h+1+v))


def flux(a, b, same, R, center):
    n = 512
    def term(j):
        y = math.tan(pi*((j+.5)/n-.5))
        return (1+y*y)*pressure(*field(a, b, same, R, R*(center+1j*y)))
    return math.fsum(term(j) for j in range(n))*R**4/n


def contrast(R):
    # Fixed x=R/2. Odd and even smooth perturbations, compact in y.
    n = 256
    def term(j):
        s = 2*(j+.5)/n-1
        g = math.exp(1-1/(1-s*s))
        dg = -2*s*g/(1-s*s)**2
        x, dx, dy = field(1, -1, False, R, R*(.5+1j)+1j*s)
        h = 32*R**(-1.5)
        return (pressure(x, dx+h*g, dy)-pressure(x, dx, dy),
                pressure(x+h*g, dx, dy+h*dg)-pressure(x, dx, dy))
    return [flux(1, -1, False, R, .5)+2*R**3*math.fsum(seq)/(n*pi)
            for seq in zip(*(term(j) for j in range(n)))]


def compute_data():
    cases = [(1+.5j, .7-.2j, False), (1, -1, False), (1, 1j, False),
             (1, 1j, True), (1, -1, True)]
    sizes = [2**k for k in (12, 15, 18)]
    bd, cut = [], []
    for a, b, same in cases:
        bd.append([boundary(a, b, same, R) for R in sizes])
        cut.append([flux(a, b, same, sizes[0], x) for x in (.25, .5, .69)])
    trace = []
    for u, v in [(1j, 1), (.3, 5j), (1+2j, .6j), (3, 3)]:
        trace.append(pressure(0, u, v)+pressure(0, v, u))
    return dict(boundary=bd, cut=cut, trace=trace, contrast=contrast(sizes[0]))

replay_data = compute_data
