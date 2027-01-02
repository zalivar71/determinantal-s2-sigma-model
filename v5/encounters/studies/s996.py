from pathlib import Path
import math as m
from fractions import Fraction as Q
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

a,b,beta,theta=Q(3,5),Q(4,5),Q(3,5),Q(2,5)
g0=-2*a*beta/(1-beta**2)
v0=a-beta*g0
target=theta*g0**2/b
cost=(1+beta**2)*target/2
def require(test):
    if not test:
        raise ValueError('identity')
def dot(u,v):
    return sum(i*j for i,j in zip(u,v))

def jet(G,V,K):
    x=1+sum(i*i for i,j in G)-V[0]**2
    y=1+sum(j*j for i,j in G)-V[1]**2
    z=sum(i*j for i,j in G)-V[0]*V[1]
    det=Q(x*y-z*z)
    d=Q(m.isqrt(det.numerator),m.isqrt(det.denominator))
    require(d*d==det and d>0 and x>0)
    def L(u):
        return ((y*u[0]-z*u[1])/d,(x*u[1]-z*u[0])/d)
    def sq(u):
        return dot(u,L(u))
    pi=L(V)
    # Derivative of -det g in the two velocity coordinates
    def det_at(u,v):
        return (x+V[0]**2-u*u)*(y+V[1]**2-v*v)-(z+V[0]*V[1]-u*v)**2
    d1=det_at(V[0]+1,V[1])-det_at(V[0]-1,V[1])
    d2=det_at(V[0],V[1]+1)-det_at(V[0],V[1]-1)
    require(pi==(-d1/(4*d),-d2/(4*d)))
    q=dot(K,pi)
    j=[-dot(i,L(K)) for i in G]
    U=list(map(sq,G))
    w=d+dot(V,pi)-a*q-b
    F=-dot(G[2],pi)-a*j[2]
    h=d+dot(V,pi)
    require(h*h==(x+V[0]**2)*(y+V[1]**2)-(z+V[0]*V[1])**2+
            dot(pi,pi)+sum(dot(i,pi)**2 for i in G))
    tr=(x+y)/d
    gap=tr-a*a*sq(K)-2*b
    perp=U[0]+U[1]
    for i in range(2):
        require(q*V[i]+sum(j[k]*G[k][i] for k in range(3))==L(K)[i]-d*K[i])
    for t in (beta,Q(-1),Q(0),Q(3,2)):
        r=[V[i]-a*K[i]+t*G[2][i] for i in range(2)]
        rem=2*w-(1-t*t)*(U[2]-perp/2)-2*t*F
        require(rem==gap+sq(r)+(3-t*t)*perp/2 and gap>=0 and rem>=0)
        if t==beta:
            D=[V[i]+t*G[2][i] for i in range(2)]
            require((1-t*t)*U[2]/2<=tr+perp+(1+2*t*t/(1-t*t))*sq(D))
            extra=rem
    return (U[2]+b-d,F,w,extra)

def exact():
    Z=(0,0)
    A=(1,0)
    jets=[jet([Z]*3,(a,0),A),jet([Z,Z,(g0,0)],(v0,0),A),
          jet([(1,2),(2,1),(2,-2)],Z,(b,0)),
          jet([(2,1),(2,2),Z],(2,1),(0,0)),
          jet([(Q(3,4),0),Z,Z],(0,a),(0,1)),
          jet([(1,0),(0,1),(-1,2)],(1,-2),(Q(3,5),Q(4,5)))]
    require(jets[0]==(0,0,0,0))
    require([theta*x for x in jets[1]]==[target,beta*target,cost,0])
    ell=theta*g0
    obstruction=(a-beta*ell)**2-ell**2-a*a
    jump=(-g0-beta*(v0-a))/b
    require(obstruction==(1-beta**2)*g0*g0*theta*(1-theta))
    return dict(jets=[len(jets),4*len(jets),sum(x[3]==0 for x in jets)],
                active=[float(x) for x in (g0,v0,target,beta*target,cost)],
                jump=[float(x) for x in (obstruction,jump,1-beta**2)])

def smooth(eps):
    af,bf,t,G,s,C=map(float,(a,b,beta,g0,target,cost))
    # midpoint values on [-1,1] of a smooth step, flat at both ends
    n=64
    step=[1/(1+m.exp(-2*x/(1-x*x))) for x in ((2*i+1)/n-1 for i in range(n))]
    def eval_g(g):
        v=m.hypot(af,g)
        return (g*g/bf,-g*(v-af)/bf,(v*v-af*v)/bf,(v-af+t*g)**2/(2*bf))
    def solve_s(g):
        J=eval_g(g)
        R=[2*eps*m.fsum(eval_g(g*h)[i] for h in step)/n for i in range(4)]
        u=(s-R[0])/J[0]
        return u+eps,[u*x+y for x,y in zip(J,R)]
    lo,hi=G*1.25,G*.75
    for _ in range(52):
        g=(lo+hi)/2
        u,w=solve_s(g)
        if w[1]>t*s:
            lo=g
        else:
            hi=g
    return [g,u,w[2]-C,w[3],abs(w[0]-s),abs(w[1]-t*s)]

def compute_data():
    d=exact()
    af,bf,G,r=map(float,(a,b,g0,theta))
    def R(g):
        return -(m.hypot(af,g)-af)/g
    step=1e-5
    der=(R(G+step)-R(G-step))/(2*step)
    v=m.hypot(af,G)
    exact_der=-af/(v*(v+af))
    # determinant of (b-D,sG^2/D,sG^2 R(G,D)/D) at D=b
    det=-((G**2/bf)*(-r*(v-af+G**2/v)/bf)-(-G*(v-af)/bf)*(2*r*G/bf))
    d['jac']=[abs(der-exact_der),det,abs(det+r*G**4/bf**2*exact_der)]
    for n in (16,32,64):
        d['smooth'+str(n)]=smooth(1/n)
    return d

replay_data = compute_data
