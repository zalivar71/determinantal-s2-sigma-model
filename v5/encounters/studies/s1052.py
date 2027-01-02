from pathlib import Path
from fractions import Fraction as Q
import json

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

I=[[1,0,0],[0,1,0],[0,0,1]]
O=[[0]*3 for _ in I]
X=[[0,0,0],[0,0,-1],[0,1,0]]
Y=[[0,0,1],[0,0,0],[-1,0,0]]
Z=[[0,-1,0],[1,0,0],[0,0,0]]

def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def add(a,b):
    return [[x+y for x,y in zip(u,v)] for u,v in zip(a,b)]

def scale(v,a):
    return [[v*x for x in row] for row in a]

def axis(i):
    return scale(1 if i>0 else -1,[None,Y,Z][abs(i)])

def rev(w):
    return [-i for i in w[::-1]]

def series(w,n):
    f=[I]+[O]*n
    for i in w:
        a=axis(i)
        e=[I]
        for j in range(1,n+1):
            e.append(scale(Q(1,j),mul(e[-1],a)))
        for j in range(n,0,-1):
            for l in range(1,j+1):
                f[j]=add(f[j],mul(f[j-l],e[l]))
    return f

def rotation(w,c,s):
    f=I
    for i in w:
        a=axis(i)
        f=mul(f,add(I,add(scale(s,a),scale(1-c,mul(a,a)))))
    return f

def rank(rows):
    basis={}
    for v in rows:
        v=list(map(Q,v))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in basis:
                basis[j]=[x/v[j] for x in v]
                break
            v=[x-v[j]*y for x,y in zip(v,basis[j])]
    return len(basis)

def weights(r,t):
    # Evaluate (1-t^2)^2 times the weight columns
    a=1-t*t
    cols=[]
    for j in range(3):
        k=1 if j else 2
        cols.extend([scale(t**k*a,I)[j],scale(t**k*(k*a+2*t*t),I)[j]])
    for k in range(1,r+1):
        for j in ([1,2] if k%2 else [0]):
            cols.append(scale(t**k*a*a,I)[j])
    return [list(row) for row in zip(*cols)]

def paired(r,w):
    rows=[]
    for c,s in [(1,0),(Q(3,5),Q(4,5)),(Q(5,13),Q(-12,13))]:
        f=rotation(w,c,s)
        for t in range(2,r+7):
            h=weights(r,t)
            rows.extend([u+v for u,v in zip(h,mul(f,h))])
    return rank(rows)

# Multiplication in the basis 1, sqrt(2), sqrt(3), sqrt(6)
def prod(a,b):
    c=[0]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i^j]+=x*y*[1,2,3,6][i&j]
    return c

def plus(a,b):
    return [x+y for x,y in zip(a,b)]

def neg(a):
    return [-x for x in a]

def second(seq):
    # read the (3,2) entry of 2*A2, using 2*A2_i(3,2)=y_i*z_i
    y=z=b=[0]*4
    for u,v in seq:
        b=plus(b,prod(plus(plus(y,y),u),v))
        y,z=plus(y,u),plus(z,v)
    return y+z+b

def compute_data():
    d={}
    w=[1,2,-1,-2]
    lead=X
    for r in [2,3,4]:
        idle=[1,-1]+w+rev(w)
        w=[1]+w+[-1]+rev(w)
        f=series(w,r+2)
        g=series(idle,r+2)
        lead=add(mul(Y,lead),scale(-1,mul(lead,Y)))
        nxt=scale(Q(r,2),add(mul(Y,lead),scale(-1,mul(lead,Y))))
        yes=[sorted(w)==sorted(idle),all(w.count(j)==w.count(-j) for j in [1,2]),
             f[1:r+1]==[O]*r,f[r+1]==lead,f[r+2]==nxt,g[1:]==[O]*(r+2)]
        d['arcs'+str(r)]=[len(w)]+list(map(int,yes))
        d['rank'+str(r)]=[paired(r,w),paired(r,idle)]
    u=[1,0,0,0]
    v=[0,1,0,0]
    w=[0,0,1,0]
    o=[0]*4
    seq=[(u,o),(o,u),(v,w),(neg(plus(u,v)),neg(plus(u,w)))]
    d['direct']=second(seq)
    d['reverse']=second(seq[::-1])
    d['prefix']=[rank([[int(j<=i) for j in range(n)] for i in range(n)]) for n in (1,2,4,7)]
    # g=|signal|, h=g/(32 L^3), eta=g*h*h/64
    d['error_over_gap']=[str(2*Q(1,32)+4*Q(1,64))]
    return d

replay_data = compute_data
