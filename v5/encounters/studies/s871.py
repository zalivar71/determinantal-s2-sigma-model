from pathlib import Path
from fractions import Fraction as F
from math import sin,cos,sqrt,pi,fsum
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def compute_data():
    def moment(j):
        return (F(35,2*j+5)-F(30,2*j+3)+F(3,2*j+1))/4
    powers=[]
    for j in range(6):
        x=moment(j)
        powers.extend([x.numerator,x.denominator])
    def P(s):
        return (35*s**4-30*s*s+3)/8
    n=16
    def avg(fun):
        return fsum(fun(2*pi*i/n) for i in range(n))/n
    s=.41
    # nu=(.6,0,.8), transverse directions (.8,0,-.6), (0,1,0)
    circ=avg(lambda u: ((s*.6+sqrt(1-s*s)*(.8*cos(u)+1j*sin(u)))**4).real)
    def y2(u):
        return .64*cos(2*u)
    def y4(u):
        return .64**2*cos(4*u)
    square=avg(lambda u:y4(u)*(.3-.7*y2(u))**2)/avg(lambda u:y4(u)**2)
    radial=[-4*c*(k*(k-1)-20)/64 for k,c in [(1,3),(3,-30),(5,35)]]
    N=512
    h=2/N
    def simp(fun):
        return h/3*fsum((1 if i in (0,N) else 2 if i%2==0 else 4)*
                        fun(i*h-1) for i in range(N+1))
    direct=simp(lambda s:P(s)/(2-s*s))
    series=float(sum(moment(j)/2**(j+1) for j in range(61)))
    norm=pi*simp(lambda z:(1-z*z)**2)
    def det(angle):
        def integrand(u):
            y,z=cos(2*u+angle),sin(2*u+angle)
            return -(.6*y-.2*z)*2*(-.3*z+.9*y)
        return 2*norm*avg(integrand)
    def example(sign,beta=0):
        a,b=.6,.8
        J,C=.25,.6
        X=sign*C*avg(lambda u:cos(4*u)*cos(4*(u-beta)))*2
        M=J+X
        ratio,weight=.7,1.3
        lam=M/ratio
        c=X/(b*weight)
        fake=lam*ratio
        outside=-b*c*weight
        return [M,b*b*M,a*M,J-M,fake,outside,fake+outside,fake-M]
    return dict(powers=powers,angular=[circ,square],radial=radial,
                kernel=[direct,series],sector=[norm,det(0),det(.71)],
                plus=example(1),minus=example(-1),remove=example(0),
                aligned=example(1,pi/8))

replay_data = compute_data
