from pathlib import Path
from fractions import Fraction as F
from itertools import product, permutations
import json

p=Path(__file__).resolve().parents[1]
a=F(3,5)
b=F(4,5)


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def project():
    keep=[]
    for i in range(8):
        for j in range(8-i):
            for r in range(8-i-j):
                val=0
                for x,y,z in product((-1,0,1),repeat=3):
                    val+=(x**i*y**j*z**r)*(-2)**((x,y,z).count(0))
                if val:
                    keep.extend([100*i+10*j+r,val/8])
    return keep


def placements():
    cubic=sum(1 for _ in permutations('ABC'))
    count=both=one=two=0
    for letters in ('aBBCC','AAbCC','AABBc'):
        for seq in set(permutations(letters)):
            count+=1
            if 'B' in ''.join(seq[:3]).upper():
                both+=1
            elif 'b' in seq[3:]:
                one+=1
            else:
                two+=1
    return [cubic,count,both,one,two]


def square():
    terms=[(1,0,2),(0,1,-1),(2,0,3),(0,2,4),(1,2,-2),(2,1,1)]
    return sum(c*d for i,j,c in terms for k,l,d in terms if i+k==j+l==2)


def mult(p1,p2):
    out=[F(0)]*(len(p1)+len(p2)-1)
    for i,x in enumerate(p1):
        for j,y in enumerate(p2):
            out[i+j]+=x*y
    return out


def diff(poly):
    return [k*poly[k] for k in range(1,len(poly))]


def integral(poly,x=-1,y=1):
    return sum(F(v,k+1)*(y**(k+1)-x**(k+1)) for k,v in enumerate(poly))


def shift_moments(cut=True):
    # Test shapes supported on [-1,1], E=1. Time shift of the argument is 2/3.
    phi=[1,0,-3,0,3,0,-1]
    k=[-a*t/2 if cut else F(0) for t in mult(phi,phi)]
    J=mult(diff(phi),diff(phi))
    result=[]
    for shape,factor in [(diff(k),-a),(J,b)]:
        original=[factor*v for v in shape]
        shifted=[-4*v for v in diff(original)]
        weight=[1]
        for i in range(3):
            result.append(float(integral(mult(shifted,weight))))
            weight=mult(weight,[F(2,3),1])
        result.append(float(integral(mult(original,[F(2,3),1] if factor<0 else [1]))))
    return result


def compute_data():
    phi=[1,0,-3,0,3,0,-1]
    return dict(project=project(),groups=placements(),square=square(),
                tail=[float(integral(diff(diff(phi)),y=y)) for y in (F(1,2),1)],
                moments=shift_moments(),control=shift_moments(False))

replay_data = compute_data
