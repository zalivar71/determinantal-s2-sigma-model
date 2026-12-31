from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def sample(x,y,s):
    a,b=math.cos(s),math.sin(s)
    f=x*a+y*b
    ft=-x*b+y*a
    w=(ft*ft+a*a+b*b+f*f)/2
    j,k=-ft*a,-ft*b
    vx,vy=j/w,k/w
    Bx=2*f*a+(x*x+y*y-1)*x
    By=2*f*b+(x*x+y*y-1)*y
    return [w,2*f*ft+Bx*vx+By*vy,(x*vy-y*vx)/(x*x+y*y),w+a*j+b*k]


def tube():
    h=1/1024
    c=1+h**4/2
    r=h*h
    volume=4*math.pi*r**3/3
    large=4*math.pi*(5*r)**3/3
    D=16*h**4
    left=(.5-64*D/(c*h*h))*volume
    end=16*D/(c*h*h)*large
    cost=(2/r)*h*D*large
    bound=(5*r)**2/2+(c-1)*2+(c+1)*h**4
    return [left/volume,end/volume,cost/volume,bound/h**4,2*math.sin(h/2)/h]


def subdivision():
    c,d,l=1.25,.25,.125
    w=.5
    u,v=(-w,d/2),(-w,-d/2)
    return [u[0]+v[0],u[1]+v[1],math.hypot(*u)/w,2*l*w/u[1],math.pi/c]


def tail(s):
    r=math.sqrt(s)
    return [r/s**2,1/(s*r)]


def compute_data():
    return dict(angle=sample(.125,1,.1)+sample(-.125,-1,.1)+sample(2,1,.5),
                test=tube(),split=subdivision(),tail=tail(9)+tail(16))

replay_data = compute_data
