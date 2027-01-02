from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json

p = Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d, sort_keys=True, allow_nan=False, indent=2)+'\n'

def rank(rows):
    basis = {}
    for row in rows:
        a = list(map(Q, row))
        for i in range(len(a)):
            if not a[i]:
                continue
            if i not in basis:
                basis[i] = [x/a[i] for x in a]
                break
            a = [x-a[i]*y for x,y in zip(a,basis[i])]
    return len(basis)

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def inner(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))

def data(ell):
    D = [(0,0),(1,0),(0,1),(1,1),(3,6),(-6,3),(-3,9)]
    P = [(1+4*(x*x+y*y),4*x,4*y,1-4*(x*x+y*y)) for x,y in D]
    K = [tuple(s*x for x in v) for v in P for s in (1,-1)]
    m = range(len(K))
    w = [ell*abs(v[0]) for v in K]
    def f(h):
        S = inner(h,h)*ell**2
        return S*S/2-S
    hits = 0
    for i,j,r in product(m,repeat=3):
        h = add(K[i],K[j])
        out = add(h,K[r^1])
        if not inner(out,out) and f(h) and out not in K:
            hits += 1
    pairs = {}
    for i,j in combinations(m,2):
        pairs.setdefault(add(K[i],K[j]),[]).append((i,j))
    bad = 0
    transport = {}
    terms = []
    for h,group in pairs.items():
        C = f(h)
        if not C:
            continue
        for a,b in product(group,repeat=2):
            # Four ordered terms of 4*L4 with the original derivatives.
            direct = sum(-inner(K[i],K[j])*ell**2 for i in a for j in b)
            direct += 2*inner(K[a[0]],K[a[1]])*inner(K[b[0]],K[b[1]])*ell**4
            bad += int(direct != C)
            pos = tuple(sorted([i for i in a if not i%2]+[i for i in b if i%2]))
            neg = tuple(sorted([i for i in b if not i%2]+[i for i in a if i%2]))
            if pos < neg:
                transport[pos,neg] = transport.get((pos,neg),Q(0))+C
            for r in (0,1):
                terms.append((neg[r],pos[0],pos[1],neg[1-r],C/w[neg[r]]))
    rows = [[a.count(i)-b.count(i) for i in m] for a,b in transport]
    seed = [2,3,4,6,8,10]
    def rows_seed(indices):
        return rows+[[int(i==j) for i in m] for j in indices]
    phys = list(zip(*[P[i//2]+(2*(i%2)-1,) for i in m]))
    extra = [int(i//2 in (1,3)) for i in m]
    sign = [int(i//2 in (1,2))*(1-2*(i%2)) for i in m]
    change = [int(i in (2,7))-int(i in (3,6)) for i in m]
    def apply(b):
        return sum(x*y for x,y in zip(b,change))
    def orth(b):
        return sum(abs(sum(x*y for x,y in zip(b,r))) for r in rows)
    d = dict(counts=[len(K)**3,hits,bad,len(rows)],
             rank=[rank(rows),rank(rows_seed(seed)),rank(rows_seed(seed+[7]))],
             measures=[rank(phys),rank(phys+[extra]),rank(phys+[extra,sign]),
                       rank([[r[i] for i in seed[:5]] for r in phys])],
             null=[sum(orth(b) for b in phys+[extra]),orth(sign)],
             shift=list(map(apply,phys+[extra,sign])),
             vertices=[list(a+b)+[str(C)] for (a,b),C in sorted(transport.items())])
    support = set(seed)
    while True:
        old = len(support)
        support.update([o for o,i,j,k,c in terms if {i,j,k} <= support])
        if old==len(support):
            break
    d['support'] = sorted(support)
    def series(start):
        # z_j = sum_r a[r][j] (i*tau)^r for a real start
        a = [[Q(i in start) for i in m]]
        for r in range(6):
            v = [Q(0) for i in m]
            for o,i,j,k,c in terms:
                v[o] += c*sum(a[b][i]*a[r-b-h][j]*a[h][k]*(-1)**h
                              for h in range(r+1) for b in range(r-h+1))/(r+1)
            a.append(v)
        return [next(([r,str(a[r][i])] for r in range(7) if a[r][i]),[-1,'0']) for i in m]
    d['six'] = series(seed)
    if ell==Q(1,4):
        d['seven'] = series(seed+[7])
    return d

def compute_data():
    return {name+'_'+k:v for name,ell in [('a',Q(1,2)),('b',Q(1,4))]
            for k,v in data(ell).items()}

replay_data = compute_data
