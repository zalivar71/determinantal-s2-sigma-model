from pathlib import Path
import json
from mpmath import mp as m

p = Path(__file__).resolve().parents[1]
I = (1,0,0,0)

def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'

def mul(a,b):
    s,x,y,z = a
    t,u,v,w = b
    return (s*t-x*u-y*v-z*w,s*u+t*x+y*w-z*v,s*v+t*y+z*u-x*w,s*w+t*z+x*v-y*u)

def inv(q):
    return (q[0],-q[1],-q[2],-q[3])

def comm(a,b):
    return mul(mul(a,b),mul(inv(a),inv(b)))

def dist(q,r=I):
    return max(abs(u-v) for u,v in zip(q,r))

def turn(angle,axis):
    s = m.sin(angle/2)
    return (m.cos(angle/2),0,s*m.cos(axis),s*m.sin(axis))

def word(t,arcs):
    q = I
    for angle,axis in arcs:
        q = mul(q,turn(t*angle,axis))
    return q

def block(t,angle,axis):
    offset = m.acos(-angle/(4*m.pi))
    return word(t,[(2*m.pi,axis+offset),(2*m.pi,axis-offset),(angle,axis)])

def family(t):
    pi = m.pi
    a = block(t,pi,0)
    b = block(t,-pi/2,pi/2)
    d = block(t,pi,pi/2)
    s = (m.sqrt(.5),-m.sqrt(.5),0,0)
    result = [a,b,d]
    for j in range(5):
        result.append(comm(a,d))
        a = mul(mul(s,comm(a,b)),inv(s))
    return result

def entry(q):
    a,x,y,z = q
    return 2*(y*z+a*x)

def compute_data():
    with m.workdps(65):
        pi = m.pi
        r = m.mpf('.7')
        # Circle around the third axis, first tangent along the meridian.
        def point(u):
            return m.matrix([m.sin(r)*m.cos(u),m.sin(r)*m.sin(u),m.cos(r)])
        def frame(u):
            return m.matrix([m.cos(r)*m.cos(u),m.cos(r)*m.sin(u),-m.sin(r)])
        def tangent(u):
            return m.matrix([-m.sin(u),m.cos(u),0])
        def diff(f,u):
            return m.matrix([m.diff(lambda x:f(x)[j],u) for j in range(3)])
        angle = 2*pi-m.quad(lambda u:m.fdot(diff(frame,u),tangent(u)),[0,2*pi])
        charge = m.quad(lambda u:point(u)[0]*diff(point,u)[1]-point(u)[1]*diff(point,u)[0],[0,2*pi])
        out = dict(cap=[float(angle),float(charge)])
        speed = lambda u: 1+m.cos(2*pi*u)/2
        V = m.mpf('.7')
        W = m.mpf('.4')
        delta = m.findroot(lambda d:m.quad(lambda u:speed(u)**2/m.sqrt(speed(u)**2+d*d),
                                           [0,1])-W/V,(1,2),tol=m.mpf('1e-42'))
        da = lambda u:m.sqrt(speed(u)**2+delta**2)/V
        work = m.quad(lambda u:(speed(u)/da(u))**2*da(u),[0,1])
        out['clock'] = [float(work),float(speed(0)/da(0)),float(m.quad(da,[0,1]))]
        h = m.mpf('1e-14')
        odd = [(2*pi,j*2*pi/3) for j in range(3)]+[(pi,0),(-pi,0)]
        for label,theta in [('odd',None),('even',m.asin(m.sqrt(3)/4)),('minus',-pi/2),('plus',pi/2)]:
            arcs = odd if theta is None else [(2*pi,a) for a in (0,theta,pi,pi+theta)]
            q = word(1,arcs)
            charge = dist(word(1+h,arcs),word(1-h,arcs))/h
            reading = (entry(word(h,arcs))+entry(word(-h,arcs)))/(2*pi*h)**2
            out[label] = list(map(float,(sum(abs(x[0]) for x in arcs),q[0],charge,reading)))
        u = family(1)
        up,um = family(1+h),family(1-h)
        expected = [(0,0,1,0),turn(-pi/2,pi/2),(0,0,0,1)]+[(-1,0,0,0)]*5
        out['blocks'] = [float(max(dist(q,b) for q,b in zip(u,expected))),
                         float(max(dist(q,b) for q,b in zip(up,um))/h)]
        z = m.mpc('.001','.002')
        out['reverse'] = float(dist(mul(word(z,odd),word(z,[(-a,b) for a,b in reversed(odd)]))))
        out['shrinking'] = [float(dist(q)) for q in family(z)[3:]]
        count = 24
        radius = m.mpf('.002')
        samples = []
        for j in range(count):
            w = m.expj(2*pi*j/count)
            samples.append((w,family(radius*w)[3:]))
        def term(n,k):
            return max(abs(m.fsum((qs[n][i]-I[i])*w**(-k) for w,qs in samples)/count/radius**k)
                       for i in range(4))
        out['low'] = [float(max(term(n,k) for k in range(n+2))) for n in range(5)]
        length = 5*pi
        out['lengths'] = []
        for n in range(5):
            out['lengths'].append(float((2*length+10*pi)/pi))
            length = 2*length+9*pi
        return out

replay_data = compute_data
