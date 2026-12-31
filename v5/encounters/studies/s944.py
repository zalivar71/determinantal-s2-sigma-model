from pathlib import Path
import math as m
import mpmath as mp
import json
p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    mp.mp.dps=38
    d={}
    a,b=.6,.8
    O=(0.,0.)
    def mix(x,y,r,s):
        return tuple(r*u+s*v for u,v in zip(x,y))
    def stress(V,Z,X=O,Y=O):
        def entry(i,j):
            return int(i==j)-V[i]*V[j]+sum(t[i]*t[j] for t in (X,Y,Z))
        A,B,C=entry(0,0),entry(0,1),entry(1,1)
        w=m.sqrt(A*C-B*B)
        def pair(t,u):
            return (C*t[0]*u[0]+A*t[1]*u[1]-B*(t[0]*u[1]+t[1]*u[0]))/w
        return [w+pair(V,V),-pair(Z,V),w-pair(Z,Z),w,w-(pair(X,X)+pair(Y,Y))/2]
    for i,(V1,Z1,X,Y) in enumerate((
        ((1.,0.),(.8,0.),O,O),
        ((1.,0.),(.8,.3),(0.,.4),(0.,.5)),
        ((1.04,0.),(.8,0.),O,O),
        ((.96,0.),(.8,0.),O,O),
        ((.75,-.4),(.7,.5),(.25,-.2),(.1,.45)))):
        V=mix(V1,Z1,1/a,-b/a)
        Z=mix(Z1,V1,1/a,-b/a)
        h,S,t,w,_=stress(V,Z,X,Y)
        d[f'speed{i}']=[S-b*(h-1/b),t-b+b*S,w]
    for i,g in enumerate((-.4,.3)):
        vt=a-b*g
        w=m.sqrt(1+g*g-vt*vt)
        d[f'flat{i}']=[w,(b*vt+g)/w]
    v=.48
    gamma=1/m.sqrt(1-v*v)
    k=a*v*gamma
    for i,(n,mode) in enumerate(((.6,0),(.8,0),(.93,0),(.45,1),(.8,2),(.93,3))):
        r=m.sqrt(1-n*n)
        c=m.hypot(b,a*n)
        h=m.sqrt(1-(a*gamma*r)**2)
        f1,q=0.,0.
        X=Y=O
        if mode==1:
            f1=a*n*c/(b*h)
        else:
            q=a*n*c*c/(r*(b*h-a*n*k*r))
            if mode==2:
                q=-q
            if mode==3:
                f1=.2
                X,Y=(.4,.15),(.05,-.3)
        Z=(gamma*f1,gamma*q*r)
        V=mix((0,r),Z,a,-v)
        price=stress(V,Z,X,Y)[4]-b-k*q/b
        d[f'path{i}']=[f1,q,price,stress(V,Z)[3]-b-k*q/b]
    for i,v in enumerate((.05,.01,.002)):
        z=mp.mpf(str(v))
        aa,bb=mp.mpf('.6'),mp.mpf('.8')
        om=aa/mp.sqrt(1-z*z)
        k=z*om
        def A(t):
            return aa*mp.sin(t)*mp.sqrt(1-(om*mp.cos(t))**2)/mp.sqrt(bb**2+(aa*mp.sin(t))**2)
        f0=mp.acos(mp.mpf('.6'))
        J=mp.quad(A,[f0,mp.pi/2])
        r=z*z
        f=mp.acos(r)
        L=2*bb*mp.quad(A,[0,mp.pi/2])*(1+4*z)/k
        n=mp.sin(f)
        h=mp.sqrt(1-(om*r)**2)
        c=mp.sqrt(bb**2+(aa*n)**2)
        q=aa*n*c*c/(r*(bb*h-aa*n*k*r))
        top=(mp.sqrt(h*h+r*r*(k+q)**2)-bb)/q-k/bb
        loop=2*mp.quad(A,[0,f])+L*top
        edge=(k/bb)*(aa/J)/aa
        d[f'slow{i}']=list(map(float,[J,2*bb*z*J/k,edge,L,loop]))
    for i,rate in enumerate((.05,.025,.0125)):
        V=(0,a+rate)
        d[f'cycle{i}']=[b-stress(V,O)[4]-a*rate/b]
    return d

replay_data = compute_data
