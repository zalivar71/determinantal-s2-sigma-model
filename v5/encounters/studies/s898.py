from pathlib import Path
import math
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def cross(x,y):
    return x[0]*y[1]-x[1]*y[0]

def jet(k,n):
    X=[(1,2),(-2,1),(1,1)]
    a,b=.6,.8
    pi=(2,-1)
    s=[-dot(x,pi) for x in X]
    area=[cross(X[i],X[j]) for i in range(3) for j in range(i+1,3)]
    H=math.sqrt(1+sum(dot(x,x) for x in X)+dot(area,area)+dot(pi,pi)+dot(s,s))
    y=(a*k+b,b)
    def det(xs):
        c=1+sum(x[0]**2 for x in xs)-y[0]**2
        e=1+sum(x[1]**2 for x in xs)-y[1]**2
        f=sum(x[0]*x[1] for x in xs)-y[0]*y[1]
        return c*e-f*f
    v=[1-s[2],pi[0]-1,pi[1]-1,*X[0],*X[1],*area,*s[:2]]
    ref=[b,a*k]+[0]*(len(v)-2)
    r=sum((x-H*z)**2 for x,z in zip(v,ref))/(2*H)+a*a*n*n*H/2
    return [H,det(X[-1:]),det(X),r,H+b*s[2]-a*k*pi[0]]

def compute_data():
    a,b,g=.6,.8,-.5
    w=a+b*g
    d=math.sqrt(1+g*g-w*w)
    q=w/d
    H=d+q*w
    base=[d,(b*w-g)/d,H-b*g*q-a*q,H/(1+g*q)]
    arc=lambda t: 2*math.sin(t/2) if t<=math.pi else 2
    t=math.pi/3
    h=.5
    u=b*h/a+2*math.pi
    paths=[arc(t),arc(t+2*math.pi),2*abs(math.sin((t+2*math.pi)/2)),
           min(h,a*arc(u)),min(h,2*a*abs(math.sin(u/2)))]
    cols=[[1,-z/2,z*(a+b*z/2)] for z in (-1,0,1)]
    det=0
    for i in range(3):
        det+=cols[0][i]*cross([c[(i+1)%3] for c in cols[1:]],[c[(i+2)%3] for c in cols[1:]])
    costs=[]
    for area in (1,4,16):
        costs.append(area*(math.sqrt((1+g*g)*(1+(q+1/area)**2))-H-w/area))
    R,D,minus=3,-1,2
    m=math.pi*(1+(abs(D)+a*minus)/R)**2
    return dict(base=base,jet=jet(.8,.6),pole=jet(0,1),paths=paths,
                annulus=[det,*costs],area=[m,(R-D)/a+minus])

replay_data = compute_data
