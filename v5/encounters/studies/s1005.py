from pathlib import Path
import cmath
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(t):
    return 0. if abs(t)>=1 else m.exp(-t*t/(1-t*t))

def grid(n,gap):
    if gap is not None:
        for i in range(n):
            def aux(s):
                return 0.,bump(2*s-1)
            yield 1/n,aux(i/n),aux((i+.5)/n),aux((i+1)/n)
        yield gap,(0.,0.),(0.,0.),(0.,0.)
    for i in range(n):
        def core(s):
            a=bump(s-1)
            return a,(1-s)*a
        yield 1/n,core(i/n),core((i+.5)/n),core((i+1)/n)

def step(w,k,mu,a):
    return k*((mu-a[0])*(1-w*w)/2-a[1]*w)

def shot(mu,k,n,gap=None):
    w=1.
    for h,l,c,r in grid(n,gap):
        if l==c==r==(0.,0.):
            y=(1-w)/(1+w)*m.exp(-mu*k*h)
            w=(1-y)/(1+y)
            continue
        a=h*step(w,k,mu,l)
        b=h*step(w+a/2,k,mu,c)
        d=h*step(w+b/2,k,mu,c)
        e=h*step(w+d,k,mu,r)
        w+=(a+2*(b+d)+e)/6
    return w

def root(mu,n,gap=None):
    l,r=0.,1.
    while shot(mu,r,n,gap)>0:
        l,r=r,r*2
        if r>1.5*n:
            raise ValueError('grid')
    for _ in range(39):
        t=(l+r)/2
        if shot(mu,t,n,gap)>0:
            l=t
        else:
            r=t
    return (l+r)/2

def column(mu,k,n,gap=None):
    # Independent midpoint exponentials of the matrix in (3).
    u,v=1.,0.
    num=den=mass=work=0.
    for h,_,(a,b),_ in grid(n,gap):
        d=mu-a
        r=m.hypot(d,b)
        def advance(u,v,duration):
            f=-m.expm1(-k*r*duration)/2
            return (1-f)*u+f*(d*u+b*v)/r,(1-f)*v+f*(b*u-d*v)/r
        # Integrate W_mu and W_k normalized by the same growth as u^2.
        if a==b==0.:
            den=den*m.exp(-k*r*h)-h*d*u*v*m.exp(-k*r*h)
            num=(num+k*h*u*v)*m.exp(-k*r*h)
        else:
            x,y=advance(u,v,h/2)
            f=m.exp(-k*r*h/2)
            num=f*(num*f+h*k*x*y)
            den=f*(den*f+h*(b*(x*x-y*y)/2-d*x*y))
        u,v=advance(u,v,h)
        mass+=a*h
        work+=h*(m.hypot(1,r)-m.hypot(1,mu)+mu*a/m.hypot(1,mu))
    return (u-v)/(u+v),num/den,mass*2,work*2

def algebra():
    # m=e3, m_t=(3/5)e1, m_sigma=(4/5)e2.
    # Matrix entries of [m cross m_t], [m cross m_sigma], [m_t cross m_sigma].
    def pair(k,c,hand):
        a,b=.6,.8
        j=(0,-1j*a*hand,1j*a*hand,0)
        l=(0,-b,-b,0)
        u=[(k*x+1j*(c-1)*y)/2 for x,y in zip(j,l)]
        v=[(k*y+1j*(c-1)*x)/2 for x,y in zip(j,l)]
        return abs(1j*(c-1)*a*b+u[1]*v[2]-v[1]*u[2])
    return [pair(k,c,h) for h in (1,-1) for k,c in ((.8,.6),(1.25,.75j),(1.25,-.75j))]

def compute_data():
    rows=[]
    for mu in (.4,.8,.96,.99,.995):
        k=root(mu,384)
        rows.append([mu,k,(1-mu)*k,abs(k-root(mu,192))/k,abs(column(mu,k,2048)[0])])
    mu=.4
    eps=1e-4
    k=rows[0][1]
    slope=[column(mu,k,4096)[1],(root(mu+eps,384)-root(mu-eps,384))/(2*eps)]
    a,b=(root(mu,384,g) for g in (.1,2.))
    scale=(a+b)/2
    checks=[column(mu,scale,1024,g) for g in (.1,2.)]
    return dict(rows=rows,slope=slope,matched=[a/scale,b/scale],
                signs=[c[0] for c in checks],sums=[c[2:] for c in checks],
                edge=[shot(1.,i,384) for i in (1,8,64)],algebra=algebra(),
                branches=[m.log(abs(cmath.exp(-1j*(c-1))))/1.25 for c in (.75j,-.75j)])

replay_data = compute_data
