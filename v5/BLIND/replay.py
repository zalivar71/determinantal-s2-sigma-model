"""Recompute the degree-two shape and related checks without reading target files."""
from math import sqrt,sin,cos,pi,fsum,isfinite,sinh,cosh,tanh,exp,asinh,log,hypot
import json

def agm(x):
    # m=tanh(x)^2. Preserve the complementary modulus directly.
    a,b=1.,1/cosh(x)
    terms=[1.,-.5*tanh(x)**2]
    for j in range(24):
        c=(a-b)/2
        if abs(c)<2e-16*a:break
        terms.append(-2**j*c*c)
        a,b=(a+b)/2,sqrt(a*b)
    K=pi/(2*a)
    return K,K*fsum(terms)

def direct(s,n=32):
    # Independent quadrature, y=log(tan(theta)), -40<y<log(cosh(x))+40.
    c=hypot(1.,s)
    width=80+log(c)
    N=int(width*n)+1
    dy=width/N
    K=[];E=[]
    for i in range(N):
        t=exp((i+.5)*dy-40)
        r=hypot(1.,t/c)/hypot(1.,t)
        w=t/(1+t*t)
        K.append(w/r)
        E.append(w*r)
    return dy*fsum(K),dy*fsum(E)

def invert(P,Q,J):
    if not all(map(isfinite,(P,Q,J))) or min(P,Q)<=0 or not 1<J/Q<=2:
        raise ValueError('inadmissible budgets')
    ratio=J/Q
    lo,hi=0.,100.
    K,E=agm(hi)
    if ratio<2/(2-E/K):raise ValueError('outside numerical range')
    for _ in range(64):
        x=(lo+hi)/2
        K,E=agm(x)
        if 2/(2-E/K)>ratio:lo=x
        else:hi=x
    x=0. if ratio==2 else (lo+hi)/2
    K,E=agm(x)
    s=sinh(x)
    scale=Q*(Q/P)*cosh(x)/(2*pi*(2*K-E))
    b=s*scale
    if not all(map(isfinite,(scale,b))) or scale<=0 or (ratio<2 and b==0):
        raise ValueError('unrepresentable scale')
    K,E=direct(b/scale)
    back=2/(2-E/K)
    norm=2*pi*scale/hypot(1.,b/scale)*(2*K-E)
    if not (abs(back-ratio)<1e-12 and abs(norm/Q*(P/Q)-1)<1e-11):
        raise ValueError('forward residual')
    comp=1/cosh(x)**2
    return dict(m=1-comp if 1-comp<1 else None,one_minus_m=comp,scale=scale,b=b,
                separation=2*sqrt(b),forward=back)
def plane(scale,b,k,n):
    # Direct polar integration of the map densities. t=r²/(scale+r²).
    # Smooth bounded integrands at t=1, no finite-radius tail truncation.
    s=b/scale
    rings=[]
    for i in range(n):
        t=(i+.5)/n;z=1-t
        weights=[]
        for j in range(2*n):
            c=cos(2*pi*(j+.5)/(2*n))
            h=t*t-2*t*s*z*c+s*s*z*z
            q=(z*z+h)**2
            weights.append((4*h/q,8*t*(t-s*z*c)/q))
        rings.append(tuple(fsum(x)/(2*n) for x in zip(*weights)))
    I,T=(pi*scale*fsum(x)/n for x in zip(*rings))
    return (k*k*I,k*I,k*T)

def corrected(s,b,k,n):
    low=plane(s,b,k,n//2)
    high=plane(s,b,k,n)
    return tuple((4*v-u)/3 for v,u in zip(high,low))

def run():
    # Keep the axial period and the two longitudinal integrals fixed.
    P,Q=1.5,3.
    tests=[]
    for ratio in (2.,1.75,1.5):
        row=invert(P,Q,ratio*Q)
        row.update(ratio=ratio,readings=[corrected(row['scale'],row['b'],P/Q,n) for n in (64,128,256)])
        tests.append(row)
    return tests
if __name__=='__main__':print(json.dumps(run(),indent=2))
