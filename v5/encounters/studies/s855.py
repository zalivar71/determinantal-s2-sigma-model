from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]
a,b=.6,.8


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def jet(v,g):
    r=dot(g,g)
    d=math.sqrt(1+r-v*v)
    h,q=(1+r)/d,v/d
    w=h-b-a*q
    S=[-q*t for t in g]
    j=[-t/d for t in g]
    n=[(b*t+a*x)/w for x,t in zip(g,S)]
    V=[(t-a*y)/w for t,y in zip(S,j)]
    C=(q-a*h)/b
    B=[(t-a*x)/b for t,x in zip(j,S)]
    D=r/d+3*((1-a*v)/b-d)-(v-a)*C/b-dot(g,B)/b
    return [w,h,r,D/w,*n,*V]


def diff(x,y):
    return sum((i-j)**2 for i,j in zip(x,y))


def compute_data():
    jets=[jet(.5,[.25,0]),jet(.625,[0,-.125]),jet(-.9,[0,0]),
          jet(a-b*b*.5,[b*.5,0])]
    cuts=[]
    for w in (b/2,b,2*b):
        h=w+b
        for sign in (-1,1):
            q=(a*h+sign*math.sqrt(h*h-b*b))/(b*b)
            cuts.append(jet(q/math.hypot(1,q),[0,0]))
    items=[(m,x[4:6],x[6:]) for m,x in zip((1,2,3),[jets[0],jets[1],jets[3]])]
    pairs=sum(m*l*(1-dot(n,r)+diff(v,u)) for m,n,v in items for l,r,u in items)
    return dict(jets=sum(jets,[]),cuts=sum(cuts,[]),pair=pairs,
                hardy=[(2+math.sqrt(4+32))/2,math.log(6)/2,math.log(6)/math.log(2)])

replay_data = compute_data
