from pathlib import Path
import math as m
import json
from mpmath import mp

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def cross(x,y):
    a,b,c=x
    u,v,w=y
    return [b*w-c*v,c*u-a*w,a*v-b*u]
def add(x,y,t):
    return [a+t*b for a,b in zip(x,y)]
def mul(x,t):
    return [a*t for a in x]
def step(f,s,y,h):
    a=f(s,y)
    b=f(s+h/2,add(y,a,h/2))
    c=f(s+h/2,add(y,b,h/2))
    d=f(s+h,add(y,c,h))
    return [v+h*(i+2*j+2*k+l)/6 for v,i,j,k,l in zip(y,a,b,c,d)]
def integrate(f,s,y,H,n):
    h=H/n
    for i in range(n):
        y=step(f,s+i*h,y,h)
    return y

def compute_data():
    mp.dps=35
    root=mp.findroot(lambda x:x*mp.ellipk(x*x)-mp.pi,(mp.mpf('.98'),mp.mpf('.99')),solver='bisect',verify=False)
    if abs(root*mp.ellipk(root*root)-mp.pi)>1e-20:
        raise ArithmeticError('root bracket')
    w=float(root)
    T=4*m.pi/w
    a=T/8
    data={'omega':w,'T':T}
    def rhs(s,y):
        t,v=y[:2]
        return [v,-w*w*m.sin(t)*m.cos(t),2*v*v-1]
    def angle(s):
        return integrate(rhs,0,[0.,1.,0.],s,1+int(abs(s)*600))
    def frame(t,v,phi):
        b,c=m.sin(t),m.cos(t)
        x,y=m.cos(phi),m.sin(phi)
        n=[b*x,b*y,c]
        e=[c*x,c*y,-b]
        h=[-y,x,0]
        return n,add(mul(e,v),h,w*b),add(mul(e,v),h,-w*b)
    def at(x,y):
        t,v,_=angle(x+y)
        return frame(t,v,w*(x-y))
    ta,va,ga=angle(a)
    data['angle_a']=ta
    data['angle_2a']=angle(2*a)[0]
    t,v,J=angle(T)
    data['J']=J
    data['period']=[t-2*m.pi,v-1]
    data['corners']=[m.dist(at(-a,0)[0],at(x,y)[0]) for x,y in ((a,0),(-a,T),(a,T))]
    data['carrier_return']=[max(m.dist(u,v) for x in (-a,-a/3,0,a/2,a)
                            for u,v in zip(at(x,0)[:2],at(x,j*T)[:2])) for j in (1,2)]
    data['start_tangents']=at(-a,0)[2]+at(a,0)[2]
    data['cycle']=max(m.dist(at(a,y)[0],at(-a,y+2*a)[0]) for y in (0,a,3*a,T-a,T))
    h=.002
    def curvature(x,y):
        n,u,v=at(x,y)
        d=mul(add(at(x,y+h)[2],at(x,y-h)[2],-1),.5/h)
        half=mul(add(at(x,y+h/2)[2],at(x,y-h/2)[2],-1),1/h)
        return dot(mul(add(mul(half,4),d,-1),1/3),cross(n,v))
    data['curvatures']=[curvature(x,y) for y in (0,a) for x in (-a,a)]
    def slope(x,d):
        return (curvature(x,d)-curvature(x,-d))/(2*d)
    data['slopes']=[(4*slope(x,h/2)-slope(x,h))/3 for x in (-a,a)]
    errors=[]
    for x,y in [(0,0),(-a,a),(a/3,T/2-a/3),(a/2,2*a)]:
        n,u,v=at(x,y)
        d=mul(add(at(x,y+h)[1],at(x,y-h)[1],-1),.5/h)
        half=mul(add(at(x,y+h/2)[1],at(x,y-h/2)[1],-1),1/h)
        d=mul(add(mul(half,4),d,-1),1/3)
        errors.append(max(abs(dot(u,u)-1),abs(dot(v,v)-1),m.dist(d,mul(n,-dot(u,v)))))
    data['equation']=errors
    def probe(x):
        def f(y,state):
            t,v=state[:2]
            n,_,d=frame(t,v,w*(x-y))
            return rhs(0,state)[:2]+cross(n,d)
        return integrate(f,0,angle(x)[:2]+[0.]*3,T,5600)[2:]
    q1,q2=probe(-a),probe(a)
    data['probe_Q']=q1
    data['probe_Q_gap']=m.dist(q1,q2)
    # Integrate the ambient parallel frame on the varied carrier. Last 25 entries = Gram.
    def carrier(eps):
        def f(x,state):
            t,v,g=state[:3]
            n,d,_=frame(t,v,w*x)
            k=2*w*m.cos(t)
            z=x/a
            rho=m.exp(-1/(1-z*z)) if abs(z)<.999 else 0.
            dr=-2*z*rho/(a*(1-z*z)**2) if rho else 0.
            hn=cross(n,d)
            s,c=m.sin(eps*rho),m.cos(eps*rho)
            p=add(mul(n,c),hn,s)
            dp=add(mul(d,c-k*s),add(mul(n,-s),hn,c),eps*dr)
            E=state[3:6]
            G=ga-g
            L=[1]+n+[G]
            return (rhs(x,state)+mul(p,-dot(E,dp))+cross(p,dp)+[dot(cross(p,E),dp)]
                +mul(n,-2*rho)+[-rho,rho*G]+[rho*i*j for i in L for j in L])
        return integrate(f,-a,[-ta,va,-ga]+at(-a,0)[2]+[0.]*34,2*a,1152)
    eps=1e-5
    y=carrier(0)
    plus,minus=carrier(eps),carrier(-eps)
    data['carrier_Q']=y[6:9]
    data['carrier_r']=y[9]
    def chi(u):
        return m.atan2(dot(u[3:6],cross(at(a,0)[0],y[3:6])),dot(u[3:6],y[3:6]))
    ref=y[10:15]
    actual=mul(add(plus[6:9]+[chi(plus),plus[9]],minus[6:9]+[chi(minus),minus[9]],-1),.5/eps)
    data['variation']=actual
    data['variation_gap']=m.dist(ref,actual)
    gram=mp.matrix([y[i:i+5] for i in range(15,40,5)])
    ev=mp.eigsy(gram,eigvals_only=True)
    data['gram']=[float(u) for u in ev]
    return data

replay_data = compute_data
