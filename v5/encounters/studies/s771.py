import cmath
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path

def encode(d):
    return json.dumps(d,sort_keys=True,ensure_ascii=False,allow_nan=False,indent=2)+'\n'

def inverse(w):
    return w[::-1].swapcase()

def reduce_word(w):
    r=[]
    for c in w:
        if r and r[-1]==c.swapcase():
            r.pop()
        else:
            r.append(c)
    return ''.join(r)

@lru_cache(None)
def cost(w):
    if not w:
        return 0
    return min([1+cost(w[1:])]+[cost(w[1:j])+cost(w[j+1:]) for j in range(1,len(w)) if w[0]==w[j].swapcase()])

def count(w):
    x=y=i=0
    for c in w:
        x+=(c=='A')-(c=='a')
        dy=(c=='B')-(c=='b')
        i+=x*dy
        y+=dy
    return x,y,i

def all_words():
    stats=[0,0,0,0]
    for n in range(7):
        for tup in itertools.product('AaBb',repeat=n):
            w=''.join(tup)
            x,y,i=count(w)
            stats[0]+=1
            q=min(n-len(s) for j in range(n+1) for s in itertools.combinations(w,j) if not reduce_word(s))
            if not (cost(w) == cost(reduce_word(w)) == cost(inverse(w)) == q): raise ValueError("numerical condition in study 771")
            for j in range(n+1):
                a,b,c=count(w[:j])
                u,v,h=count(w[j:])
                if not ((a + u, b + v, c + h + a * v) == (x, y, i)): raise ValueError("numerical condition in study 771")
                if not (cost(w[j:] + w[:j]) == q): raise ValueError("numerical condition in study 771")
                stats[1]+=1
            if (x,y)==(0,0):
                stats[2]+=1
                pts=[count(w[:j])[:2] for j in range(n+1)]
                if not (sum((a * d - b * c for (a, b), (c, d) in zip(pts, pts[1:]))) == 2 * i): raise ValueError("numerical condition in study 771")
                if not (count(inverse(w))[2] == -i and count(w * 3)[2] == 3 * i): raise ValueError("numerical condition in study 771")
                if not (count('Ba' + w + 'Ab') == (0, 0, i)): raise ValueError("numerical condition in study 771")
                if i==0 and reduce_word(w):
                    stats[3]+=1
    return stats

k=1/128
mu=1/8
cases=[('+-+','111'),('++-','111'),('+--','110'),('+--','101'),('+--','010'),('+--','100')]

def N(w):
    h=1+abs(w)**2
    return ((2-h)/h,-2*w.imag/h,2*w.real/h)

def proj(n):
    x,y,z=n
    return complex(z,-y)/(1+x)

def jet(w,dw):
    h=1+abs(w)**2
    l=2*(w.conjugate()*dw).real
    return (-2*l/h**2,-2*dw.imag/h+2*w.imag*l/h**2,2*dw.real/h-2*w.real*l/h**2)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def mech(w,dy,dz,dt):
    n=N(w)
    K=(-n[1],n[0],0.)
    a,b,c=[jet(w,u) for u in (dy,dz,dt)]
    g=[dot(x,y) for x in (a,b,c) for y in (a,b,c)]
    D=(1+g[0]-g[-1])*(1+g[4])
    # a and c collinear, b orthogonal
    piv=math.sqrt(D)/(1+g[0]-g[-1])
    W=math.sqrt(D)+piv*(dot(c,c)-.5*dot(c,K))-math.sqrt(.75)
    return g+[D,W]

def turn(samples):
    return math.fsum(cmath.phase(y/x) for x,y in zip(samples,samples[1:]))/math.tau

def sample(n,e,t,index):
    signs,mask=cases[index]
    letters=''
    loop=[0j]
    chords=[]
    gap=1.
    err=0.
    diff=0.
    mind=10.
    for j,direction in [(0,1),(1,-1),(0,-1),(1,1),(2,1),(2,-1)]:
        v=int(mask[j])
        y=direction*math.sqrt(e/2)
        u=1-k*(y*y+e-v*t*e)
        s=1 if signs[j]=='+' else -1
        segment=[]
        for i in range(n+1):
            z=direction*(2*i/n-1)
            w=complex(s*u,mu*z)
            xyz=N(w)
            err=max(err,abs(proj(xyz)-w),abs(dot(xyz,xyz)-1))
            for p in (1,-1):
                gap=min(gap,abs(w-p))
            if i in (0,n//2,n):
                m=[mech(complex(r*u,mu*z),-2*r*k*y,1j*mu,r*k*v) for r in (-1,1)]
                diff=max(diff,max(abs(a-b) for a,b in zip(*m)))
                mind=min(mind,m[0][-2],m[1][-2])
            segment.append(w)
        arc=[0j]+segment+[0j]
        coords=list(map(N,arc))
        chords.append([turn([w-p for w in arc]) for p in (1,-1)]+
                      [turn([complex(x,y) for x,y,z in coords])])
        loop.extend(segment+[0j])
    for a,b in zip(loop,loop[1:]):
        if (a.imag<=0<b.imag) or (b.imag<=0<a.imag):
            x=(a.real*b.imag-b.real*a.imag)/(b.imag-a.imag)
            if x>1:
                letters+='A' if a.imag<b.imag else 'a'
            if x< -1:
                letters+='B' if a.imag>b.imag else 'b'
    xyz=list(map(N,loop))
    h=turn([complex(x,y) for x,y,z in xyz])
    f,g=[turn([w-p for w in loop]) for p in (1,-1)]
    return dict(n=n,eps=e,time=t,case=index,word=letters,short=reduce_word(letters),
                totals=count(letters),price=cost(letters),chords=chords,angles=[f,g,h],gap=gap,
                norm_error=err,mechanical_error=diff,min_det=mind)

def compute():
    w='ABabA'+inverse('ABab')+'a'
    return dict(stats=all_words(),nested=[w,reduce_word(w),count(w),cost(w)],
                hessian=(12*0**2-4)*2,rows=[sample(n,e,t,i) for n in [128,512] for e in [1/16,1/32,1/64]
                                   for t in (0,1.25,2,3) for i in range(len(cases))])
