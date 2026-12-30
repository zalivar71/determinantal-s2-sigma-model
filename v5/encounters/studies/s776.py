from pathlib import Path
import itertools
import json
import sys
from fractions import Fraction as F

p = Path(__file__).resolve().parents[1]

import geometry as g

k=(1,1,1)

def encode(x):
    return json.dumps(x,ensure_ascii=False,indent=2,sort_keys=True)+'\n'

def R(x,n=1):
    i=n%3
    return x[-i:]+x[:-i]

def index(line,origin=(0,0,0)):
    pts=[(x-z,y-z) for x,y,z in (g.sub(t,origin) for t in line)]
    for a,b in zip(pts,pts[1:]+pts[:1]):
        if not g.det2(a,b) and g.dot(a,b)<=0:
            raise ValueError('axis')
    for ray in ((1,i) for i in range(len(pts)+1)):
        h=[g.det2(ray,a) for a in pts]
        if all(h):
            return sum(int(v>0)-int(u>0)
                       for a,b,u,v in zip(pts,pts[1:]+pts[:1],h,h[1:]+h[:1])
                       if u*v<0 and (v-u)*g.det2(a,b)>0)
    raise AssertionError('ray')

def cycles(perm):
    seen=set()
    out=[]
    for i in range(len(perm)):
        row=[]
        while i not in seen:
            row.append(i)
            seen.add(i)
            i=perm[i]
        if row:
            out.append(row)
    return out

def braid(word):
    # Three tracks in a triangular annulus with a separate angular interval per place.
    end=3*len(word)+1
    arc=[]
    perm=[]
    for i in range(3):
        j=i
        pts=[]
        def vertex(t,h=0):
            r=(10+j)*(max(10000,50*end**2)+t*(end-t))
            return ((end-t)*r+h,t*r+h,h)
        pts.append(vertex(0))
        for n,ch in enumerate(word):
            if ch=='.':
                continue
            low=0 if ch.lower()=='a' else 1
            if j in (low,low+1):
                sign=(1 if j==low else -1)*(1 if ch in 'aB' else -1)
                pts.append(vertex(3*n+1,sign*700))
                j=2*low+1-j
                pts.append(vertex(3*n+2,sign*700))
        arc.append(pts)
        perm.append(j)
    nexts=[3*((s+1)%3)+perm[i] for s in range(3) for i in range(3)]
    loops=[[R(pt,n//3) for n in cycle for pt in arc[n%3]] for cycle in cycles(nexts)]
    return perm,loops

def triple(ls):
    geom=g.prepare(ls)
    e=g.view(geom,k)
    if not (e == g.view(geom, k, 1)): raise ValueError("numerical condition in study 776")
    r=g.read(e)
    x,y,t=g.sheets(e)
    if not ([x, y] == [r['pairs'][2], r['pairs'][1]]): raise ValueError("numerical condition in study 776")
    if not (t == sum(r['terms'])): raise ValueError("numerical condition in study 776")
    return e,r

def rotate_order(ls):
    def canonical(line):
        i=line.index(min(line))
        return line[i:]+line[:i]
    A=canonical(ls[0])
    out=[[R(t,n) for t in A] for n in range(3)]
    if not (sorted(map(canonical, out)) == sorted(map(canonical, ls))): raise ValueError("numerical condition in study 776")
    return out

def state(word):
    perm,ls=braid(word)
    m=sorted(map(len,cycles(perm)))
    q=sorted(index(l) for l in ls)
    lifted=sorted(v for n in m for v in ([n//3]*3 if n%3==0 else [n]))
    if not (lifted == q): raise ValueError("numerical condition in study 776")
    fixed=[any([R(x) for x in l]==l[i:]+l[:i] for i in range(len(l))) for l in ls]
    if not (all(fixed) == (m != [3])): raise ValueError("numerical condition in study 776")
    d=dict(word=word,m=m,q=q,fixed=fixed)
    if len(ls)==3:
        if m==[3]:
            ls=rotate_order(ls)
        e,r=triple(ls)
        d.update(pairs=r['pairs'],T=r['integer'],terms=r['terms'])
        if r['integer'] is not None:
            if not (r['integer'] % 3 == (2 if m == [3] else 0)): raise ValueError("numerical condition in study 776")
    return d

def sweep(label,ls):
    e,r=triple(ls)
    rows=[[(j-i,over,s) for _,_,j,over,s,key in row if i!=j]
          for i,row in enumerate(e)]
    reduced=[[(j%3,o,s) for j,o,s in row] for row in rows]
    if not (reduced[0] == reduced[1] == reduced[2]): raise ValueError("numerical condition in study 776")
    base=ls[0][0]
    K=index(ls[1],base)-index(ls[2],base)
    q=index(ls[0])
    rec=[]
    for es in e:
        if not (len(es) == len(e[0])): raise ValueError("numerical condition in study 776")
    # Each orbit has one crossing between A and B, and one between A and C.
    def orbit(key):
        return min(tuple(sorted(((i+n)%3,j) for i,j in key)) for n in range(3))
    keys=sorted({orbit(key) for _,_,j,o,s,key in e[0] if j})
    for mask in range(1<<len(keys)):
        out=[]
        for i,row in enumerate(e):
            steps=[]
            for j,t,other,o,s,key in row:
                if i==other:
                    continue
                if mask>>keys.index(orbit(key))&1:
                    o,s=not o,-s
                steps.append((j,t,other,o,s,key))
            out.append(steps)
        raw=g.read(out)
        h=raw['pairs'][0]
        if not (raw['pairs'] == [h] * 3): raise ValueError("numerical condition in study 776")
        sig=[]
        delta=K
        for n in range(max(1,len(out[0]))):
            f=[v[n:]+v[:n] for v in out]
            val=g.read(f)
            u=sum(val['terms'])
            if not (u == g.sheets(f)[-1]): raise ValueError("numerical condition in study 776")
            I=(u-h*delta-2*h*h)%3
            if not (I == -q % 3): raise ValueError("numerical condition in study 776")
            sig.append([u,delta,I])
            if out[0]:
                _,_,j,o,s,_=out[0][n]
                delta+=(1 if j==1 else -1)*(-s if o else s)
        if not (delta == K): raise ValueError("numerical condition in study 776")
        rec.append(dict(mask=mask,h=h,read=sig))
    return dict(case=label,q=q,orbits=len(keys),records=rec)

def compute():
    words=[''.join(x) for x in itertools.product('.a','.b','.a','.b')]
    states=[state(w) for w in words]
    seq=[words.index(w) for w in ('ab..','.b..','....','..a.','..ab')]
    tests=[]
    for w in ('ab..','ba..','aB..','Ab..','abAB'):
        perm,ls=braid(w)
        if len(cycles(perm))==1:
            tests.append(sweep(w,rotate_order(ls)))
    _,ls=braid('ab..')
    tests.append(sweep('reverse',[l[::-1] for l in rotate_order(ls)]))
    double=[R((a,0,0),i) for i,a in enumerate((11,23,37,43,29,17))]
    double=[g.plus(v,k,i*i+2*i) for i,v in enumerate(double)]
    tests.append(sweep('double',[[R(x,n) for x in double] for n in range(3)]))
    empty=[(5,1,0),(6,2,0),(5,2,0)]
    tests.append(sweep('empty',[[R(x,n) for x in empty] for n in range(3)]))
    rect=[(-2,-1,0),(2,-1,0),(2,1,0),(-2,1,0)]
    rects=[[R(x,n) for x in rect] for n in range(3)]
    gg=g.prepare(rects)
    old=[]
    for d in (k,(1,3,101)):
        try:
            old.append(g.read(g.view(gg,d))['integer'])
        except g.BadView as ex:
            old.append(str(ex))
    bad=[]
    for l in [[(1,0,0),(-1,0,0),(0,1,0)],[(1,1,1),(1,0,0),(0,1,0)]]:
        try:
            index(l)
        except ValueError as ex:
            bad.append(str(ex))
    return dict(states=states,seq=seq,family=[state("ab"*i) for i in range(1,5)],tests=tests,old=old,old_q=list(map(index,rects)),bad=bad)
