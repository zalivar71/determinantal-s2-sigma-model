from pathlib import Path
import math as m
import json

p = Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'

def integrate(f, a, b, count=1024):
    h = (b-a)/count
    return h/3*m.fsum((1 if j in (0,count) else 2 if j%2==0 else 4) *
                      f(a+j*h) for j in range(count+1))

def plane(t,x):
    c = m.cos(t)
    y = m.sqrt(c*c-x*x)
    u,v = c*m.sin(t)/y, x/y
    d = m.sqrt(1+v*v-u*u)
    return -y,u,v,(1+v*v)/d,-u*v/d

def bump(x):
    return m.exp(1-1/(1-x*x)) if abs(x)<1 else 0.

def field(x,y,z,k):
    r = m.sqrt(x*x+y*y+z*z)
    return (r-1)**2*bump((r-1)/.4)*bump(z/r/.8)*m.sin(k*m.atan2(y,x))

def shifted(k,h):
    def samples():
        for i in range(192):
            z = (i+.5)/96-1
            r = m.sqrt(1-z*z)
            for j in range(48):
                a = m.tau*(j+.13)/48
                x,y = r*m.cos(a),r*m.sin(a)
                yield (field(x+h,y+h,z,k)-field(x-h,y+h,z,k)
                       -field(x+h,y-h,z,k)+field(x-h,y-h,z,k))
    return m.fsum(samples())/(4*h*h*192*48)

def compute_data():
    t,u = .31,.37
    x = m.cos(t)*m.sin(u)
    d = .0002
    data = dict(plane=list(plane(t,x)),
                center=[2*(plane(t,d)[0]-plane(t,0)[0])/d**2,plane(t,d)[4]/d],
                work=integrate(lambda y: plane(t,y)[3]-1,-x,x),
                coverage=integrate(lambda y: plane(0,y)[3],0,.5))
    A,b = .6,.8
    s,w,ds,dw = .71,-.19,.25,-.11
    t,phi = (s+A*w)/b,(A*s+w)/b
    data['inverse'] = [(t-A*phi)/b,(phi-A*t)/b,((A*ds+dw)/b)**2-((ds+A*dw)/b)**2]
    for k in (2,3):
        mass,charge = [],[]
        for j in range(61):
            v = .25*m.sin(k*m.tau*j/61)
            a = (A+v)/(1+A*v)
            mass.append(1/m.sqrt(1-a*a))
            charge.append(a*mass[-1])
        data['means'+str(k)] = [m.fsum(mass)/61,m.fsum(charge)/61]
        big,small = shifted(k,.002),shifted(k,.001)
        data['mixed'+str(k)] = [big,small,(4*small-big)/3]
    for k in range(2,6):
        data['harmonic'+str(k)] = [integrate(
            lambda a: m.cos(a)**(k-1)*m.sin(a)*m.sin(j*a),0,m.tau,128)
            for j in (k,k+1)]
    return data

replay_data = compute_data
