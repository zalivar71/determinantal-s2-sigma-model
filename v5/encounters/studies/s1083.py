from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return sum(i*j for i,j in zip(x,y))

def mv(A,x):
    return [dot(row,x) for row in A]

def det(A):
    return A[0][0]*A[1][1]-A[0][1]**2

def inv(A):
    return [[A[1][1]/det(A),-A[0][1]/det(A)],[-A[1][0]/det(A),A[0][0]/det(A)]]

def rank(A,x,c):
    return [[A[i][j]+c*x[i]*x[j] for j in range(2)] for i in range(2)]

def jet(a,surplus):
    C=[[1.,0.],[0.,1.]]
    for col in ([.4,1.3],[-.2,.9],[.1,-.3]):
        C=rank(C,col,1)
    K=[.78,.44]
    L=[.4,1.3]
    M=rank(C,K,-a*a)
    l=1-a*a*dot(K,mv(inv(C),K))
    D0=det(C)
    B=m.sqrt(l*(D0+surplus))
    D=B*B-a*a*surplus*l*dot(K,mv(inv(C),K))
    errs=[]
    variants=[]
    for sign in (-1,1):
        normal=[-L[1],L[0]]
        Z=[sign*z*m.sqrt(surplus/dot(normal,mv(M,normal))) for z in normal]
        u=a*l*dot(K,Z)
        P=[((u+m.sqrt(u*u+D))*z+a*D0*k)/B for z,k in zip(Z,mv(inv(C),K))]
        variants.append(P)
        h=m.sqrt(D0+dot(P,mv(C,P)))
        V=[v/h for v in mv(C,P)]
        N=rank(C,V,-1)
        d=m.sqrt(det(N))
        mom=[d*v for v in mv(inv(N),V)]
        flux=d*dot(L,mv(inv(N),[v-a*k for v,k in zip(V,K)]))
        errs.extend([abs(flux),abs(d+dot(mom,V)-a*dot(mom,K)-B),m.dist(mom,P)])
    return max(errs),m.dist(*variants)

def quad(f,l,h,n=160):
    if l>=h:
        return 0.
    step=(h-l)/n
    return step*(f(l)+f(h)+m.fsum((4 if i%2 else 2)*f(l+i*step)
                                  for i in range(1,n)))/3

def bump(t):
    return m.exp(1-1/(1-t*t)) if abs(t)<1 else 0.

z0=.55
R=1.3
a=.6
b=m.sqrt(1-a*a)
eps=.001
def bands(sign):
    return [(z0**3,.021,1.),(.75,.04,sign*72),(.06,.04,-sign*72)]

def profile(z,sign):
    return sum(c*bump((z**3-x)/w) for x,w,c in bands(sign))

def H(z,sign):
    return sum(c*quad(lambda r:r*bump((r**3-x)/w),max(z,(x-w)**(1/3)),
                      (x+w)**(1/3)) for x,w,c in bands(sign))

def score(z,sign,side=1):
    y=-z*profile(z,sign)
    return y*(y+side*H(z,sign)/R)

def direct(z,sign,side):
    def U(t,r):
        return b*H(abs(r-b*t),sign)/(2*r)
    t=(R+side*z)/b
    h=1e-6
    dt=(U(t+h,R)-U(t-h,R))/(2*h)
    dr=(U(t,R+h)-U(t,R-h))/(2*h)
    return -4*R*R*dt*dr/b**3

def sums(sign):
    def charge(v):
        return m.sinh(m.atanh(a)+eps*profile(v**(1/3),sign))-a/b
    return sum(quad(charge,x-w,x+w) for x,w,c in bands(sign))

def compute_data():
    rows=[jet(t,v) for t in (0.,.5,.95) for v in (0.,.01,2.4)]
    algebra=[max(x for x,y in rows),max(y for x,y in rows[::3]),
             min(y for x,y in rows if y>0)]
    work=max(abs(b*m.cosh(eps*profile(j/512,1))-b*m.cosh(eps*profile(j/512,-1)))
             for j in range(513))
    controls=[work,abs(sums(1)-sums(-1)),
              max(abs(score(z0,i,s)-direct(z0,i,s)) for i in (-1,1) for s in (-1,1))]
    flows=[score(z0,i) for i in (1,-1)]
    flows.extend(min(score(j/400,i) for j in range(400)) for i in (1,-1))
    return dict(algebra=algebra,controls=controls,flows=flows)

replay_data = compute_data
