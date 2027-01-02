from fractions import Fraction as F
import json
import math
from pathlib import Path

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def plus(*terms):
    out=[F(0)]*max(map(len,terms))
    for a in terms:
        for i,b in enumerate(a):
            out[i]+=b
    while len(out)>1 and not out[-1]:
        out.pop()
    return out

def scale(a,c):
    return [x*c for x in a]

def times(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                out[i+j]+=x*y
    return out

def conv(a,b,n):
    return plus(*(times(a[i],b[n-i]) for i in range(n+1)))

def bend(word,tau,n=10):
    # x=l*s, t=arc/l. Y=-v, Z=u. K=k/l. Y_x=K Z, Z_x=-K Y, K_t=-Y.
    k=[F(0),F(tau)]+[F(0)]*(n-1)
    for y0,z0 in word:
        y,z,kp=[[F(y0)]],[[F(z0)]],[]
        for j in range(n+1):
            kp.append([k[j]]+[-b/(i+1) for i,b in enumerate(y[j])])
            if j<n:
                y.append(scale(conv(kp,z,j),F(1,j+1)))
                z.append(scale(conv(kp,y,j),F(-1,j+1)))
        k=[sum(poly) for poly in kp]
    return k

def gram(k):
    # Polynomials in l^-2. G_x=B, B_x=-G/l^2+K H, H_x=-K B.
    g,b,h=[[F(1)]],[[F(0)]],[[F(0)]]
    q=[[a] for a in k]
    for j in range(len(k)):
        g.append(scale(b[j],F(1,j+1)))
        b.append(scale(plus([F(0)]+scale(g[j],-1),conv(q,h,j)),F(1,j+1)))
        h.append(scale(conv(q,b,j),F(-1,j+1)))
    return g

def difference(a,b):
    return [plus(x,scale(y,-1)) for x,y in zip(a,b)]

def sparse(a):
    return {str(i):{str(j):str(z) for j,z in enumerate(x) if z}
            for i,x in enumerate(a) if any(x)}

def rotate(vec,axis):
    # lambda=1/4. Quarter turn in the target frame.
    a,b,c=vec
    y,z=axis
    return (y*c-z*b,z*a+y*(y*b+z*c),-y*a+z*(y*b+z*c))

def op(word):
    cols=[]
    for col in [(1,0,0),(0,1,0),(0,0,1)]:
        for w in reversed(word):
            col=rotate(col,w)
        cols.extend(col)
    return cols

def compute_data():
    # The common exact out-and-back prefix cancels in both descriptions.
    u,v,U,V=(1,0),(0,1),(-1,0),(0,-1)
    words=[[u,v,U,V],[U,v,u,V],[u,U,v,V]]
    ops=list(map(op,words))
    ident=op([])
    checks=[sum((x-y)**2 for x,y in zip(a,b)) for a,b in
            [(ops[0],ops[1]),(ops[0],ident),(ops[1],ident),(ops[2],ident)]]
    budgets=[[len(w),sum(y for y,z in w),sum(z for y,z in w)] for w in words]
    def trial(t):
        bends=[bend(w,t) for w in words]
        g=[gram(k) for k in bends]
        return dict(slopes=[str(k[1]) for k in bends],
                    canceled=bends[2]==bend([],t),
                    pair=sparse(difference(g[0],g[1])),
                    plus_empty=sparse(difference(g[0],g[2])))
    l=2*math.pi
    L=6*l
    tau=l*l
    s=1.e-6
    K=tau*s+L
    J=tau+K*L
    B=L*(J+K*K)
    H=1/6+J*J*s*s/15
    rem=J*B*s**7/144+J**2*(H/280+1/5040)*s**8
    return dict(budgets=budgets,rotations=checks,straight=trial(0),curved=trial(1),
                reverse=trial(-1),matched=trial(F(-1,2)),
                floor=2*tau*l*l*s**6/45-2*rem)

replay_data = compute_data
