from pathlib import Path
from fractions import Fraction as Q
import math as m
import cmath
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def lap(poly):
    ans={}
    for powers,c in poly.items():
        for i,k in enumerate(powers):
            if k>1:
                deg=list(powers)
                deg[i]-=2
                t=tuple(deg)
                ans[t]=ans.get(t,Q(0))+c*k*(k-1)
    return {t:c for t,c in ans.items() if c}

def harmonics():
    bad=count=0
    for a in range(5):
        for b in range(5-a):
            count+=1
            g={(a,b):Q(1)}
            poly={}
            for j in range(3):
                for t,c in g.items():
                    poly[t+(2*j,)]=Q((-1)**j,m.factorial(2*j))*c
                g=lap(g)
            bad+=int(bool(lap(poly)))
    def moment(l,j):
        return sum(Q((-1)**i*m.comb(l,i),2*i+j+1) for i in range(l+1)) if j%2==0 else Q(0)
    n=miss=0
    for l in range(5):
        for j in range(2,13):
            n+=1
            miss+=int((j+2*l+1)*moment(l,j)!=(j-1)*moment(l,j-2))
    return [count,bad,n,miss]

def event(t):
    # Near the event the temporal slope of h is one in absolute value.
    def f(x,y,s):
        return ((x+3)**2+y*y-1)*((x-3)**2+y*y-(1 if abs(t)==2 else -1)*(abs(s)-abs(t)))
    d=Q(1,16)
    def second(i,j,h):
        return (f(3+i*h,j*h,t)+f(3-i*h,-j*h,t)-2*f(3,0,t))/h**2
    def hess(i,j):
        return (4*second(i,j,d)-second(i,j,2*d))/3
    a,b=hess(1,0),hess(0,1)
    c=(hess(1,1)-a-b)/2
    v=(f(3,0,t+d)-f(3,0,t-d))/(2*d)
    return [float(u) for u in (f(3,0,t),a,b,c,v)]

def sheets(swap):
    # End names I,O. Caps U,V, each with Euler characteristic 1.
    edges=[('I','L'),('U','R'),('L','r' if swap else 'l'),
           ('R','l' if swap else 'r'),('l','O'),('r','V')]
    pool=set('IOUVLlRr')
    result=[]
    while pool:
        cc={pool.pop()}
        while True:
            new=cc|{p for a,b in edges if a in cc or b in cc for p in (a,b)}
            if new==cc:
                break
            cc=new
        pool-=cc
        result.append((int('I' in cc),int('O' in cc),len(cc&set('UV'))))
    return [x for row in sorted(result,reverse=True) for x in row]

def counts(swap):
    result=[]
    for t in (0,2,4,5,6,8,10):
        h=-1 if t in (0,10) else (0 if t in (2,8) else 1)
        radii=[1,h]
        if swap and t>=6:
            radii.reverse()
        result.extend((sum(x>0 for x in radii),radii.count(0)))
    return result

def contour(e,swap):
    # Rotation near time five is pi/2 + pi*(t-5). Integrate its l=2 part.
    vals=[]
    noisy=[]
    err=0
    for j in range(128):
        phi=2*m.pi*j/128
        y=4+m.cos(phi)/4
        z=e**3*m.sin(phi)
        R=e*m.hypot(y,z)
        total=den=0
        for i in range(65):
            v=i/32-1
            weight=(1-v*v)**2*(4 if i%2 else 2)
            angle=m.pi/2+m.pi*R*v if swap else 0
            total+=weight*(16*y*y-36*(y*m.sin(angle))**2+4*z*z)
            den+=weight
        val=complex(y**4-8*y*y*z*z+8*z**4/3+total/den+64,m.sin(phi))
        vals.append(val)
        noisy.append(val+0.45*cmath.exp(7j*phi))
        ref=(y*y-4)*(y*y-16) if swap else (y*y+8)**2
        err=max(err,abs(val.real-ref))
    def winding(v):
        return m.fsum(cmath.phase(a/v[i-1]) for i,a in enumerate(v))/(2*m.pi)
    return [winding(vals),winding(noisy),min(map(abs,vals)),min(map(abs,noisy)),err]

def compute_data():
    times=list(range(-10,11,2))
    r=1/16
    return dict(harmonics=harmonics(),birth=event(2)+event(-2),
                death=event(8)+event(-8),stay=sheets(False),exchange=sheets(True),
                counts=counts(False)+counts(True),
                frames=[len(times),min(b-a for a,b in zip(times,times[1:]))-4*r,
                        max(3+j+1-(j+6) for j in range(12))],
                fixed=contour(1/512,False),turn=contour(1/512,True),
                smaller=contour(1/1024,True))

replay_data = compute_data
