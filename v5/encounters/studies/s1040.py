from pathlib import Path
import math
import json
from scipy.integrate import quad
import numpy as np

p=Path(__file__).resolve().parents[1]
D=2.
scale=24.

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(t):
    if abs(t)>=1:
        return 0.,0.
    h=1/(1-t*t)
    b=math.exp(1-h)
    return b,-2*t*h*h*b

def F(y):
    d=min((1.,5.,9.),key=lambda c:abs(y-c))
    a,b=bump(y-d)
    return D*a,D*b

def pair(s):
    t=(s/D-.5)/.43
    z=t*bump(t)[0]
    return z*t*t,z

def B(q):
    z=1.
    for i in range(24,0,-1):
        z=1+q*z/(i*i)
    return z

def integ(f):
    return quad(f,0,D,epsabs=1e-13,epsrel=1e-13,points=[.07*D,.93*D])[0]

def response(x,h):
    return 2*integ(lambda s:B(s*(s-x))*h(s))

def march(n,h,kind):
    # a increases, b decreases from the starting diagonal. Only two rows.
    prev=[0.]
    values=[0.]
    dF=[0.]+[F(i/n)[0]-F((i-1)/n)[0] for i in range(1,10*n+1)]
    for i in range(1,10*n+1):
        j0=min(i-1,2*n)
        row=[0.]*(j0+2)
        if i<=2*n:
            s,v=F((i-.5)/n)
            row[i-1]=(abs(v) if kind==2 else v)*h(s)/n
        else:
            prev=prev[:2*n+1]
        for j in range(j0-1,-1,-1):
            t=.25*dF[i]*dF[j+1]
            row[j]=(1-t)/(1+t)*(prev[j]+row[j+1])-prev[j+1]
        prev=row
        values.append(row[0])
    return values

def grid(n,h):
    y=march(n,h,2)
    zero=march(n,h,1)
    xs=[4+k/24 for k in range(49)]
    idx=[round(x*n) for x in xs]
    tab=[response(F(x)[0],h) for x in xs]
    errors=[max(abs(y[j+off]-s) for j,s in zip(idx,tab)) for off in [0,4*n]]
    return [n,abs(y[3*n]),*errors,max(abs(zero[i]) for i in idx)]

def budget(h):
    E=.73
    vals=[]
    for sign in [1,-1]:
        C=2*integ(lambda x:math.cos(E*h(x))-math.cos(sign*E*h(x)))
        S=2*integ(lambda x:math.sin(E*h(x))-math.sin(sign*E*h(x)))
        vals.extend([abs(C),abs(S)])
    def speed(y):
        return math.sqrt(1-4*(F(y)[1]/scale)**2)
    def unit(y):
        return (1-speed(y))*scale/2
    cost=quad(unit,0,2,epsabs=1e-13)[0]
    def flux(y,direction,wall):
        U=speed(y)
        w=2/(1+U)-1
        return (direction-wall)*w*scale*(1+U)/(2*(1-direction*wall))
    out=quad(lambda y:flux(y,1,.21),0,2,epsabs=1e-13)[0]
    inc=quad(lambda y:flux(y,-1,.21),0,2,epsabs=1e-13)[0]
    return [max(vals),cost,out,inc,max(abs(cost-out),abs(cost+inc))]

def compute_data():
    r=-response(0.,lambda s:pair(s)[0])/response(0.,lambda s:pair(s)[1])
    def h(s):
        x,y=pair(s)
        return x+r*y
    tri=np.array([[math.cos(x),math.sin(x),response(x,h)] for x in (.12,.93,1.81)])
    return dict(kernel=[r,response(0.,h),float(np.linalg.det(tri))],
                grids=[grid(n,h) for n in (96,192)],exchange=budget(h))

replay_data = compute_data
