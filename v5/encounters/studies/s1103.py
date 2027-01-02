from pathlib import Path
import math as m
import json
import random

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def b(s):
    return m.sqrt(1-s*s)

def jets():
    rng=random.Random(1103)
    err=0.
    margin=10.
    for _ in range(600):
        P,Q,x,y,z,X,Y,Z,k,s=[rng.uniform(-.95,.95) for _ in range(10)]
        A=1+x*x+y*y+z*z
        B=x*X+y*Y+z*Z
        C=1+X*X+Y*Y+Z*Z
        H=m.sqrt(A*C-B*B+A*P*P+2*B*P*Q+C*Q*Q)
        u,v=(A*P+B*Q)/H,(B*P+C*Q)/H
        D=m.sqrt((A-u*u)*(C-v*v)-(B-u*v)**2)
        l,n,r=(C-v*v)/D,(u*v-B)/D,(A-u*u)/D
        w=H-s*k*P-b(s)
        a=u-s*k
        check=l*(a*a+A-1)+2*n*(a*v+B)+r*(v*v+C-1)+l*(1-s*s*k*k)+r-2*b(s)
        mag=m.hypot(*[(P-s*k*l)*i+(Q-s*k*n)*j for i,j in zip((x,y,z),(X,Y,Z))])
        margin=min(margin,w-mag)
        err=max(err,abs(2*w-check),abs(l*u+n*v-P),abs(n*u+r*v-Q))
    s=.8
    def ratio(U,G):
        d=m.sqrt(1+(G-U)*(G+U))
        return abs(G*(U-s))/(1+G*G-s*U-b(s)*d)
    e=.0001
    return [err,margin,abs(ratio(s+b(s)*e,e)-b(s)),ratio(40.,40.)-b(s)]

def edges():
    a=.45
    h=b(a)
    V=4*m.pi/3
    W=.7
    qs=[(a*W+sg*m.sqrt(W*W+2*h*V*W))/h**2 for sg in (-1,1)]
    def f(q):
        return m.hypot(V,q+a*V/h)-V/h-a*q
    mid=sum(qs)/2
    L=qs[1]+a*V/h
    c=L/m.hypot(V,L)
    T=1.5
    gap=V*(1-h*T/(1+h))**3*(1/h-c*a/h-b(c))
    return [max(abs(f(q)-W) for q in qs),min(-qs[0],qs[1]),W-f(mid),gap]

def free():
    a=.45
    h=b(a)
    T=3.
    late=7.
    worst=0.
    cost=[]
    local=[]
    def switch(x):
        if x<=0: return 0.
        if x>=1: return 1.
        return 1/(1+m.exp(max(-500.,min(500.,1/x-1/(1-x)))))
    for c in (-.6,0.,.75):
        lo=1/h
        hi=T-1/b(c)
        if hi<=lo: raise ValueError('deadline')
        def A(s):
            r=abs(s)
            return a+(c-a)*switch((r-lo)/(hi-lo))*switch((2*T-lo-r)/(hi-lo))
        def pair(t,u):
            f,g=A(u+t),A(u-t)
            dx=(b(f)+b(g))/2
            xt=(b(f)-b(g))/2
            G=(f-g)/(2*dx)
            U=(f+g)/2-G*xt
            d=m.sqrt(1+G*G-U*U)
            q=U/d
            return dx,dx*((1+G*G)/d-a*q-h),dx*(q-a/h)
        def integrate(t,R,offset=0.):
            n=int(3200*R)
            step=2*R/n
            sums=[0.,0.,0.]
            for i in range(n):
                vals=pair(t,offset-R+step*(i+.5))
                for j,v in enumerate(vals):
                    sums[j]+=v*step
            return sums
        _,W,Q=integrate(0.,14.)
        cost.append(W)
        for t,s in ((0.,a),(T,c),(late,a)):
            _,wt,qt=integrate(t,14.)
            D,w,q=integrate(t,1/b(s))
            worst=max(worst,abs(W-wt),abs(Q-qt),abs(D-2),
                      abs(w-2*((1-a*s)/b(s)-h)),abs(q-2*(s/b(s)-a/h)))
            if t==T:
                local.append(w)
                _,z,y=integrate(t,1/h,25.)
                worst=max(worst,abs(z),abs(y))
    return [worst,min(local),min(cost),max(cost)]
def compute_data():
    return dict(jets=jets(),edges=edges(),free=free())

replay_data = compute_data
