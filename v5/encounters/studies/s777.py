from collections import Counter
import importlib.util
import itertools
from functools import lru_cache
import json
from pathlib import Path

p=Path(__file__).resolve().parents[1]
src=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('prev776',src/'s776.py')
prev=importlib.util.module_from_spec(spec)
spec.loader.exec_module(prev)
g=prev.g
encode=prev.encode

I=(1,0,0,1)
Z=(4,0,0,4)
def mul(a,b):
    x,y,z,t=a
    u,v,w,r=b
    return ((x*u+y*w)%5,(x*v+y*r)%5,(z*u+t*w)%5,(z*v+t*r)%5)

def inv(a):
    x,y,z,t=a
    return t,-y%5,-z%5,x

def power(a,s):
    if s<0:
        return power(inv(a),-s)
    h=I
    for _ in range(s):
        h=mul(h,a)
    return h

def valid(a):
    x,y,z,t=a
    return (x+t)%5==2 and (x*t-y*z)%5==1 and a!=I

M=[a for a in itertools.product(range(5),repeat=4) if valid(a)]
updates={(a,b,s):mul(mul(power(b,-s),a),power(b,s))
         for a in M for b in M for s in (-1,1)}

def classify(A,H,w):
    J=mul(H,power(A,-w))
    if not (mul(H, A) == mul(A, H)): raise ValueError("numerical condition in study 777")
    if J==I:
        return 'constant'
    for s in (1,-1):
        if J==mul(Z,power(A,-6*s)):
            return str(s)
    raise AssertionError((A,J,w))

def braid_sign(s):
    out=Counter()
    for A,B in itertools.product(M,repeat=2):
        u,v=A,B
        h=I
        pos=0
        for _ in range(3):
            if s==1:
                if pos==1:
                    h=mul(h,u)
                u,v=updates[v,u,1],u
            else:
                if pos==0:
                    h=mul(h,inv(v))
                u,v=v,updates[u,v,-1]
            pos=1-pos
        if not (((u, v) == (A, B)) == (mul(mul(A, B), A) == mul(mul(B, A), B))): raise ValueError("numerical condition in study 777")
        if (u,v)==(A,B):
            after=u,v
            for _ in range(3):
                if s==1:
                    if pos==1:
                        h=mul(h,u)
                    u,v=updates[v,u,1],u
                else:
                    if pos==0:
                        h=mul(h,inv(v))
                    u,v=v,updates[u,v,-1]
                pos=1-pos
            if not (after == (u, v)): raise ValueError("numerical condition in study 777")
            out[classify(A,h,3*s)]+=1
    return dict(out)

def diagram(line,k):
    n=len(line)
    edges={(0,i):(v,g.sub(line[(i+1)%n],v)) for i,v in enumerate(line)}
    for (i,(a,u)),(j,(b,v)) in itertools.combinations(edges.items(),2):
        if not g.adjacent(i,j,[n]):
            if not (g.distance(g.sub(a, b), u, v) > 0): raise ValueError("numerical condition in study 777")
    data=edges,[n],None
    row=g.view(data,k)[0]
    if not (row == g.view(data, k, 1)[0]): raise ValueError("numerical condition in study 777")
    return [(pair,over,s) for _,_,_,over,s,pair in row]

def normalize(row):
    ids={}
    return tuple((ids.setdefault(pair,len(ids)),over,s) for pair,over,s in row)

@lru_cache(None)
def label(row):
    if not row:
        return {'constant':len(M)}
    upper={}
    count=len(row)//2
    arc=0
    for key,over,s in row:
        if over:
            upper[key]=arc%count
        else:
            arc+=1
    lower=[(upper[key],s) for key,over,s in row if not over]
    out=Counter()
    for a in itertools.product(M,repeat=count):
        if any(updates[a[i],a[j],s]!=a[(i+1)%count] for i,(j,s) in enumerate(lower)):
            continue
        H=I
        w=0
        for j,s in lower:
            H=mul(H,power(a[j],s))
            w+=s
        name=classify(a[0],H,w)
        if not ((name == 'constant') == (len(set(a)) == 1)): raise ValueError("numerical condition in study 777")
        # Adding a curl at the base multiplies H by A and adds one to w.
        if not (classify(a[0], mul(a[0], H), w + 1) == name and mul(a[0], H) != H): raise ValueError("numerical condition in study 777")
        out[name]+=1
    return dict(out)

def trace():
    d=json.loads((src/'s776.json').read_text())
    out=[]
    for j in d['seq']:
        state=d['states'][j]
        word=state['word']
        _,loops=prev.braid(word)
        parts=[]
        for l in loops:
            q=prev.index(l)
            seen=0
            labels=[]
            for rev in (False,True):
                line=l[::-1] if rev else l
                for k in (prev.k,(11,12,10),(1,3,101),(-1,-1,-1)):
                    r=diagram(line,k)
                    for i in range(max(1,len(r))):
                        labels.append(label(normalize(r[i:]+r[:i])))
                        seen+=1
            if not (all((val == labels[0] for val in labels))): raise ValueError("numerical condition in study 777")
            row=normalize(diagram(l,prev.k))
            mirror=[(-x,y,z) for x,y,z in l]
            opposite=label(normalize(diagram(mirror,(-1,1,1))))
            parts.append(dict(q=q,events=row,labels=labels[0],mirror=opposite,reads=seen))
        if not (sorted((x['q'] for x in parts)) == state['q']): raise ValueError("numerical condition in study 777")
        out.append(dict(word=word,parts=parts))
    return out

# Coefficients in F3 or in F3[X]/(X^4+X^3+X^2+X+1).
# The full linear system is expanded over F3.
def step(x,deg):
    if deg==1:
        return [-x[0]%3]
    return [(v-x[-1])%3 for v in [0]+x[:-1]]

def close(h,turns,deg):
    n=h*deg
    cols=[]
    for c in range(n):
        inp=[int(j==c) for j in range(n)]
        a=[inp[j:j+deg] for j in range(0,n,deg)]
        for _ in range(turns):
            for i in range(h-1):
                y,x=a[i:i+2]
                z=step([u-v for u,v in zip(x,y)],deg)
                a[i:i+2]=[[(u+v)%3 for u,v in zip(y,z)],y]
        cols.append([(x-y)%3 for x,y in zip(sum(a,[]),inp)])
    rank=0
    for j in range(n):
        pivot=next((i for i in range(rank,n) if cols[i][j]),None)
        if pivot is None:
            continue
        cols[rank],cols[pivot]=cols[pivot],cols[rank]
        x=cols[rank]
        for i in range(rank+1,n):
            v=cols[i][j]*x[j]%3
            cols[i]=[(a-v*b)%3 for a,b in zip(cols[i],x)]
        rank+=1
    if not ((n - rank) % deg == 0): raise ValueError("numerical condition in study 777")
    return (n-rank)//deg

def compute():
    tests=[]
    for h,turns in [(1,1),(2,1),(2,3),(4,1),(5,1),(7,1),(10,1)]:
        for deg in (1,4):
            q=close(h,turns,deg)
            u=close(h,3*turns,deg)
            root=h%(2 if deg==1 else 5)==0
            if not ((u > 1) == (q > 1 or root)): raise ValueError("numerical condition in study 777")
            tests.append([h,turns,deg,q,u,root])
    reflections=[]
    for n in (-3,-1,1,3,5):
        for d in (3,5,9):
            count=0
            for x,y in itertools.product(range(d),repeat=2):
                a,b=x,y
                for _ in range(3*abs(n)):
                    a,b=((2*a-b)%d,a) if n>0 else (b,(2*b-a)%d)
                count+=int((a,b)==(x,y))
            reflections.append([n,d,count])
    return dict(matrices=len(M),signed={str(s):braid_sign(s) for s in (-1,1)},
                history=trace(),tests=tests,reflections=reflections)
