from pathlib import Path
import math as m
import cmath as cm
import json

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

r=range(3)
pi=m.pi
def mat(f):
    return [[f(i,j) for j in r] for i in r]
I=mat(lambda i,j:float(i==j))
O=mat(lambda i,j:0.)
def comb(terms):
    terms=list(terms)
    return mat(lambda i,j:sum(s*a[i][j] for s,a in terms))
def mul(a,b):
    return mat(lambda i,j:sum(a[i][l]*b[l][j] for l in r))
def norm(a):
    return m.sqrt(sum(abs(x)**2 for row in a for x in row))
def err(a,b):
    return norm(comb([(1,a),(-1,b)]))
def axis(t):
    return [0.,m.sin(t),m.cos(t)]
def rot(v,t):
    a,b,c=v
    j=[[0,-c,b],[c,0,-a],[-b,a,0]]
    return comb([(1,I),(m.sin(t),j),(1-m.cos(t),mul(j,j))])
def product(axes,t):
    f=I
    for v in axes:
        f=mul(f,rot(v,t))
    return f
def harmonics(axes):
    n=2*len(axes)+1
    pts=[2*pi*l/n for l in range(n)]
    values=[product(axes,t) for t in pts]
    return {k:comb((cm.exp(-1j*k*t)/n,f) for t,f in zip(pts,values))
            for k in range(-len(axes),len(axes)+1)}

def peel(f):
    axes=[]
    defects=[]
    for d in range(max(f),0,-1):
        b=max(f[d],key=lambda row:sum(abs(x)**2 for x in row))
        q=sum(abs(x)**2 for x in b)
        plus=mat(lambda i,j:b[i].conjugate()*b[j]/q)
        minus=mat(lambda i,j:plus[i][j].conjugate())
        center=comb([(1,I),(-1,plus),(-1,minus)])
        J=comb([(1j,plus),(-1j,minus)])
        axes.insert(0,[J[i][j].real for i,j in [(2,1),(0,2),(1,0)]])
        g={k:comb([(1,mul(f.get(k+1,O),plus)),(1,mul(f.get(k,O),center)),
                   (1,mul(f.get(k-1,O),minus))]) for k in range(-d-1,d+2)}
        defects.extend(norm(g[k]) for k in g if abs(k)>=d)
        f={k:g[k] for k in g if abs(k)<d}
    return axes,max(defects+[err(f[0],I)])

def derivative(f,w,lam,k):
    return comb(((1j*j*w)**k*cm.exp(1j*j*w*lam),a) for j,a in f.items())
def comp(f,w,lam):
    a=derivative(f,w,lam,1)
    return [a[i][j].real for i,j in [(2,1),(0,2),(1,0)]]
def compute_data():
    d={}
    full=[axis(t) for t in (0,pi/2,pi,3*pi/2)]
    half=[axis(t) for t in (0,pi/4,pi/2,pi/4)]
    for tag,axes,w in [('turn',full,2*pi),('half',half,pi)]:
        f=harmonics(axes)
        back,tail=peel(f)
        d[tag+'_errors']=[err(product(axes,w),I),tail,
            max(m.dist(u,v) for u,v in zip(axes,back)),
            max(err(product(axes,t),product(back,t)) for t in (.207,1.635,3.54,5.77))]
        d[tag+'_top']=norm(f[4])
        d[tag+'_charge']=comp(f,w,1.)
        d[tag+'_first_return_error']=err(product(axes[:1],w),I)
    f,g=harmonics(full),harmonics(full[1:])
    w=2*pi
    d['cut_charge']=comp(g,w,1.)
    # k(out)-k(in) at s=0 is minus row 1, column 3 in each adapted frame.
    a,b=comp(f,w,0.),comp(g,w,0.)
    d['curvature_gap']=[b[1]-a[1],a[2]-b[2]]
    def gap(k,col):
        h=comb([(1,derivative(f,1,0,k)),(-1,derivative(g,1,0,k))])
        return m.sqrt(sum(abs(x)**2 for x in h[col]))
    d['probe_e']=max(gap(k,2) for k in range(9))
    d['probe_h']=gap(1,1)
    d['lengths']=[w*max(f),w*max(g)]
    S=[[1,0,0],[0,-1,0],[0,0,-1]]
    bad=rot([1,0,0],pi/2)
    d['wrong_axis']=err(rot([1,0,0],-pi/2),mul(S,mul(bad,S)))
    L=4*w
    E,B,V=1.,4.,1.
    for j in (1,2):
        W=L/2**j
        H=max(L*L/W,W/V**2)
        d['edge_'+str(j)]=[H,(H+B+W+E)/2,W*H]
    return d

replay_data = compute_data
