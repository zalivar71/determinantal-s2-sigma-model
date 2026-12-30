import itertools
import json
import math
from pathlib import Path

def encode(d):
    return json.dumps(d,sort_keys=True,indent=2,ensure_ascii=False,allow_nan=False)+'\n'

def switch(s,mask):
    return tuple(s[i^((mask>>(i//2))&1)] for i in range(len(s)))

def tours(s):
    seen=set()
    out=[]
    for i in range(len(s)):
        if i in seen: continue
        row=[]
        while i not in seen:
            row.append(i)
            seen.add(i)
            i=s[i]
        out.append(row)
    return out

def make(words):
    s=[None]*sum(map(len,words))
    for w in words:
        for i,j in zip(w,w[1:]+w[:1]):
            s[i]=j
    if not (sorted(s) == list(range(len(s)))): raise ValueError("numerical condition in study 770")
    return tuple(s)

def word(w):
    used=set()
    path=[]
    for c in w:
        u=2*(ord(c)-65)
        path.append(u+int(u in used))
        used.add(u)
    return make([path])

def theta(m,rev):
    a=2*m-2
    sides=[[0,a,a+2],[a-1,a+1,a+3]]
    if rev: sides[1].reverse()
    return make(sides+[[2*i-1,2*i] for i in range(1,m-1)])

def labels(groups):
    return sorted(sorted(row) for row in groups)

def wiring(s,mask):
    # External edges out_i -> in_s[i]. Local connections independent.
    n=len(s)
    nb=[[] for _ in range(2*n)]
    for i in range(n):
        for j in [s[i],i^((mask>>(i//2))&1)]:
            nb[n+i].append(j)
            nb[j].append(n+i)
    used=set()
    out=[]
    for i in range(n):
        if i in used: continue
        row=[]
        todo=[i]
        while todo:
            k=todo.pop()
            if k in used: continue
            used.add(k)
            if k<n: row.append(k)
            todo.extend(nb[k])
        out.append(row)
    return labels(out)

def tree(s):
    d=0
    m=len(tours(s))
    for i in range(len(s)//2):
        test=d|(1<<i)
        if len(tours(switch(s,test)))<m:
            d=test
            m-=1
    return d

def interlace(circuits,n):
    rows=[0]*n
    for circ in circuits:
        seen={}
        for k,u in enumerate(circ):
            i=u//2
            if i in seen:
                for v in circ[seen[i]+1:k]:
                    rows[i]^=1<<(v//2)
            else:
                seen[i]=k
    return rows

def nullity(rows,J):
    piv={}
    for i,r in enumerate(rows):
        if (J>>i)&1:
            val=r&J
            while val:
                h=val.bit_length()
                if h not in piv:
                    piv[h]=val
                    break
                val^=piv[h]
    return J.bit_count()-len(piv)

def color_partition(circuits,rows,J):
    groups={}
    for i,circ in enumerate(circuits):
        bits=[i]*len(circ)
        for v in range(1,J+1):
            if v&J!=v or any((row&v).bit_count()%2 for k,row in enumerate(rows) if J>>k&1):
                continue
            c=0
            for k,letter in enumerate(circ):
                bits[k]=2*bits[k]+c
                c^=(v>>(letter//2))&1
            if not (c == 0): raise ValueError("numerical condition in study 770")
        for x,k in zip(circ,bits):
            groups.setdefault(k,[]).append(x)
    return labels(groups.values())

def certify(s):
    n=len(s)//2
    d=tree(s)
    circuits=tours(switch(s,d))
    k=len(circuits)
    B=interlace(circuits,n)
    counts=[]
    inv=tuple(s.index(i) for i in range(len(s)))
    for a in range(1<<n):
        cycles=tours(switch(s,a))
        count=len(cycles)
        if not (count == k + nullity(B, d ^ a) == len(tours(switch(inv, a)))): raise ValueError("numerical condition in study 770")
        if not (labels(cycles) == wiring(s, a) == color_partition(circuits, B, d ^ a)): raise ValueError("numerical condition in study 770")
        counts.append(count)
    # Reconstruct a second matrix from counts only.
    test=[0]*n
    for i,j in itertools.combinations(range(n),2):
        z=counts[d^(1<<i)^(1<<j)]
        if not (z in (k, k + 2)): raise ValueError("numerical condition in study 770")
        if z==k:
            test[i]|=1<<j
            test[j]|=1<<i
    if not (B == test): raise ValueError("numerical condition in study 770")
    return counts

def exhaustive(n):
    rows=0
    switches=0
    for s in itertools.permutations(range(2*n)):
        switches+=len(certify(s))
        rows+=1
    return [n,rows,switches]

def pair(m):
    s,t=(word('ABAB'),word('AABB')) if m==1 else (theta(m,False),theta(m,True))
    a,b=certify(s),certify(t)
    return dict(m=m,n=m+1,counts=[a,b],difference=sum(x!=y for x,y in zip(a[:-1],b[:-1])),
                final=[a[-1],b[-1]],cycles=[tours(switch(g,len(a)-1)) for g in (s,t)])

def path(w,order):
    s=word(w)
    mask=0
    history=[len(tours(s))]
    for j in order:
        mask|=1<<(ord(j)-65)
        history.append(len(tours(switch(s,mask))))
    return dict(word=w,order=order,history=history,final=tours(switch(s,mask)))

def twist(q):
    # Axis goes up, first strand up, second down. Sign convention given in REPRO.
    a=.217
    t=[a+2*math.pi*q*i/256 for i in range(257)]
    z=[complex(math.cos(u),math.sin(u)) for u in t]
    turn=sum(math.atan2((y/x).imag,(y/x).real) for x,y in zip(z,z[1:]))/(2*math.pi)
    signs=[]
    for x,y in zip(z,z[1:]):
        if x.real*y.real<0:
            signs.append(1 if (x.real-y.real)*(x.imag+y.imag)>0 else -1)
    return dict(q=q,angle=turn,crossings=len(signs),link=-sum(signs)/2)

def jet(lam,mu,v,eps):
    # Local leading map on regular incoming/outgoing slices and on the axis
    # F = lambda xy + eps - vt + i mu z, N_t on the zero.
    out=[]
    for t in (0.,2*eps/v):
        y=(v*t-eps)/lam
        det=(1+lam*lam*(1+y*y)-v*v)*(1+mu*mu)
        out.append([y,det])
    return dict(lam=lam,mu=mu,v=v,eps=eps,ends=out,hessian=-lam**2,
                critical=eps/v,margin=(1-v*v)*(1+mu*mu),reach=4*eps/v)

def compute():
    return dict(exhaustive=[exhaustive(n) for n in (1,2,3)],
                pairs=[pair(m) for m in range(1,8)],
                paths=[path(w,o) for w,o in [('ACABCB','ABC'),('ACCABB','ABC'),
                                           ('ABABCC','ABC'),('ABABCC','ACB')]],
                twist=[twist(q) for q in range(-4,5)],
                jet=[jet(.7,.5,v,e) for v in (.25,.5) for e in (.01,.005)])
