from pathlib import Path
from itertools import permutations
import cmath,json,math
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(v,w):
    return sum(a*b for a,b in zip(v,w))


def plane(sign,t):
    # n=e3, tangent derivatives X,Y and a J-eigenvector
    x=[2*t,-t]
    y=[t,2*t]
    v=[1+2j,-sign*1j*(1+2j)]
    h=[[4,-3],[-3,7]]
    z=[a+1j*sign*b for a,b in zip(x,y)]
    hess=dot([dot(row,v) for row in h],z)
    normal=-dot(v,z)
    return [hess.real,hess.imag,normal.real,normal.imag]


def projector(n,s):
    x,y,z=n
    J=((0,-z,y),(z,0,-x),(-y,x,0))
    return [[((i==j)-n[i]*n[j]-s*1j*J[i][j])/2 for j in range(3)] for i in range(3)]


def det(a):
    rows=range(len(a))
    return sum((-1)**sum(order[i]>order[j] for i in rows for j in rows if i<j)
               *math.prod(a[i][order[i]] for i in rows) for order in permutations(rows))


def test(s):
    axes=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0)]
    ps=[projector(n,s) for n in axes]
    c=[[sum(a[i][j] for a in ps)/len(ps) for j in range(3)] for i in range(3)]
    result=[det([r[:i] for r in c[:i]]).real for i in range(1,4)]+[abs(det(ps[0]))]
    for x,y in [(3,4),(-3,-4),(1.5,2),(0,0)]:
        a=[[2,0,0,0]]+[[0]+[-1j*(x+s*1j*y)*v for v in row] for row in c]
        result += [det(a).real,det(a).imag]
    return result


def weight(x,y):
    # Mean of projected n_u over the chosen axes, with phase factors
    sites=[((1,0,0),(0,1,2),1),((0,1,0),(2,0,1),1j)]
    w=[]
    for s in (1,-1):
        m=[0j]*3
        for n,v,e in sites:
            m=[a+e*dot(row,v)/2 for a,row in zip(m,projector(n,s))]
        w.append([-1j*(x+s*1j*y)*a for a in m])
    return sum(abs((a+b)/2)**2+abs((b-a)/(2j))**2 for a,b in zip(*w))


def phases(period,count):
    return abs(sum(cmath.exp(-4j*math.pi*i/period) for i in range(count))/count)


def compute_data():
    return dict(plane=plane(1,1)+plane(-1,1)+plane(1,0),
                matrices=test(1)+test(-1),price=[weight(3,4),weight(1.5,2),weight(0,0)],
                phases=[phases(5,5),phases(5,4),phases(2,2)])

replay_data = compute_data
