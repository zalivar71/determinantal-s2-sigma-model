from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def stripe():
    a,b=.6,.8
    R=4*m.pi/a
    c=m.asin(a)
    w=m.acos(.6)
    # Constant collars combined, four unit length ramps, three dwells.
    ramp=[(c,-w),(-w,0.),(0.,w),(w,c)]
    def path(n):
        yield c,1.
        for start,end in ramp:
            for j in range(n):
                u=(j+.5)/n
                t=1/(1+m.exp(min(600,1/u-1/(1-u))))
                yield start+t*(end-start),1/n
    X=m.fsum(m.cos(q)*dr for q,dr in path(128))
    Y=m.fsum(m.sin(q)*dr for q,dr in path(128))
    T=R-5
    D=(T-b*R+X)/(1-m.cos(w))
    dwell=[(-w,(D+Y/m.sin(w))/2),(0.,T-D),(w,(D-Y/m.sin(w))/2)]
    def lab(q,dr):
        u,v=m.cos(q),m.sin(q)
        J=(u+b)/2
        pi,g=(v+a)/(2*J),(v-a)/(2*J)
        mom=-pi*g
        h=m.sqrt(1+pi*pi+g*g+mom*mom)
        return [dr*f for f in (1,J,v/2,h*J-1/b*J,mom*J,
                                (pi-a/b)*J,(h-b-a*pi)*J)]
    return [m.fsum(row) for row in zip(*(lab(q,dr) for q,dr in [*path(256),*dwell]))]+[min(t for _,t in dwell)]

def mult(A,B):
    return [[m.fsum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def rot(t,axis=2):
    a,b=(axis+1)%3,(axis+2)%3
    r=[[float(i==j) for j in range(3)] for i in range(3)]
    r[a][a]=r[b][b]=m.cos(t)
    r[a][b]=-m.sin(t)
    r[b][a]=m.sin(t)
    return r
def dist(A,B):
    return m.sqrt(sum((x-y)**2 for row,col in zip(A,B) for x,y in zip(row,col)))
def transfer():
    out=[]
    for lam in (.25,1.5,-1.):
        w=1-lam
        X=rot(.7*w)
        C=rot((1-1/lam)*.4)
        B=mult(rot(.3*w),mult(rot(-w,1),mult(rot(w,1),X)))
        out.extend([dist(B,rot(w)),dist(mult(C,B),mult(B,C))])
    K=[[0,-1,0],[1,0,0],[0,0,0]]
    bad=rot(m.pi/2,1)
    return out+[dist(mult(bad,K),mult(K,bad))]

def observe(x,y):
    # Theta_xy=-sin(theta) averaged at cell centres. Two short rows.
    n=64
    step=x*y/(n*n)
    old=[m.pi/2]*(n+1)
    for i in range(n):
        new=[m.pi/2]
        for j in range(n):
            l,b,d=new[-1],old[j+1],old[j]
            f=l+b-d
            for _ in range(4):
                f=l+b-d-step*m.sin((l+b+d+f)/4)
            new.append(f)
        old=new
    return m.cos(old[-1])

def compute_data():
    a,b=.6,.8
    R=4*m.pi/a
    y=.002
    x=3*m.pi
    duo=[observe(u,y) for u in (x,x-2*m.pi)]
    L=.43
    s,t,ls=1.4,38.,.16
    tau=-2*m.pi/a
    z=b*(t-s)+(L-ls)/2
    zsolo=b*(t+tau-s)-ls/2
    # r over [2t-s1,2t-s0], U=b+d*sin r
    def passage(t):
        return .1*(m.cos(2*t-1)-m.cos(2*t))
    def window(t):
        n=128
        def term(j):
            u=b+.1*m.sin(2*t-(j+.5)/n)
            h=2/(u+b)
            return (1-1/(b*h),(u-b)/2)
        return [m.fsum(v)/n for v in zip(*(term(j) for j in range(n)))]
    time=.63
    dt=.00001
    rate=[(f-g)/(2*dt) for f,g in zip(window(time+dt),window(time-dt))]
    return dict(lab=stripe(),bounds=[4*u*2*m.pi*a-(4*m.pi)**2 for u in (R,R/2)],
                operator=transfer(),reading=duo,margin=[duo[0]-duo[1]-.75*(x*x+m.pi**2)*y*y],
                clock=[zsolo-z, (x+tau*a)+2*tau*a-(x+2*tau*a+tau*a)],
                moving=window(time)+rate+[passage(time)])

replay_data = compute_data
