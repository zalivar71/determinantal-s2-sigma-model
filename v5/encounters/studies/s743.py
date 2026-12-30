from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre,expit
from scipy.optimize import brentq

root=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def step(u):
    v=np.clip(u,1.e-14,1-1.e-14)
    return expit(1/(1-v)-1/v)

def sample(n,nu):
    z,g=roots_legendre(n)
    def quad(fn,l,r):
        return (r-l)/2*(g @ fn((r+l)/2+(r-l)/2*z))
    def integ(fn,cuts):
        return sum(quad(fn,l,r) for l,r in zip(cuts,cuts[1:]))
    off=nu**2-quad(lambda u:2*u*step(u/nu),0,nu)
    w=math.sqrt(.5+off)/8
    u=math.sqrt(64*(1+2*off)/65)
    a0=math.sqrt(1.2+off)
    a1=math.sqrt(1.3+off)
    cuts=[0,nu,a0,a1,2,4-a1,4-a0,4-nu,4]
    def height(a):
        v=min(a,4-a)
        if v<nu: return quad(lambda x:2*x*step(x/nu),0,v)
        if v<a0: return v*v-off
        if v>a1: return 1.25
        return 1.2+quad(lambda x:1-step(10*(x-1.2)),1.2,v*v-off)
    def slope(a):
        v=np.minimum(a,4-a)
        return 2*v*step(v/nu)*(1-step(10*(v*v-off-1.2)))*np.sign(2-a)
    def profile(scale,amp,c):
        grid=[c+(v-2)/scale for v in cuts]
        M=tail=E=0.
        for l,r in zip(grid,grid[1:]):
            x=(r+l)/2+(r-l)/2*z
            y=2+scale*(x-c)
            f=amp*np.array([height(v) for v in y])
            M+=(r-l)/2*(g @ f)
            tail+=(r-l)/2*(g @ (f*(1+(w+x)/2)))/2
            E+=(r-l)/2*(g @ (amp*scale*slope(y))**2)
        return M,tail,E
    M,J,E=profile(1.,1.,2.)
    m2,J2,E2=profile(4.,.5,2.)
    def m(v): return np.exp(1-1/(1-v*v))
    h=.05
    def chi(v): return 1-step(2*np.abs(v/h)-1)
    pieces=[0,h/2,h,1]
    area=2*integ(lambda v:m(v)**2,pieces)
    def price(a,b,q):
        # Integrate the square of 1 + y part + z part with the product weight.
        def moments(fn):
            return [2*integ(lambda v:m(v)**2*fn(v)**j,pieces) for j in (1,2)]
        y,yy=moments(lambda v:-a*v*v/2*chi(v))
        zz1,zz2=moments(lambda v:(-b*v*v/2+q*v**4/h**2)*chi(v))
        return area*(2*(y+zz1)+yy+zz2)+2*y*zz1
    def budget(a,b):
        q=brentq(lambda v:price(a,b,v),0,1000)
        return [q,price(a,b,q),price(a,b,q+.5)-price(a,b,q-.5)]
    def test(d):
        # Differentiate the two components of W*k directly on a transverse grid.
        def read(a,b,q,c=2.,plus=False):
            def W(y,v):
                k=1-a*y*y*chi(y)/2+(-b*v*v/2+q*v**4/h**2)*chi(v)
                return m(y)*m(v)*k*np.array([np.cos(v),np.sin(v)])
            def lap(y,v):
                return (W(y+d,v)+W(y-d,v)+W(y,v+d)+W(y,v-d)-4*W(y,v))/d**2
            def col(y,v):
                k=W(y,v)
                return -m(y)*m(v)*np.array([np.cos(v),np.sin(v)])*(k @ k)*E*128*w
            def response(y,v):
                return col(y,v)+lap(y,v)*(J if plus else J2+(c-2)*m2/4)
            base=response(0.,0.)
            slope_x=-128*E+lap(0.,0.)[0]*(M if plus else m2)/4
            return np.array([base[0],slope_x,(response(0.,d)-response(0.,-d))[1]/(2*d),
                 (response(d,0.)+response(-d,0.)-2*base)[0]/d**2])
        ref=read(0,0,0,plus=True)
        def delta(c,total,b):
            return read(total-b,b,0,c)-ref
        def jac(total,b):
            e=.125
            x=np.array([2.,total,b])
            return np.stack([(delta(*(x+v))-delta(*(x-v)))/(2*e) for v in e*np.eye(3)],axis=1)
        two=jac(35.,35.)
        two[:,1]+=two[:,2] # a stays zero when the total varies
        three=jac(35.,14.)
        return dict(ref=ref.tolist(),simple=delta(2.,0.,0.).tolist(),
                    axis=(read(0,35,q1[0])-ref).tolist(),jet=(read(21,14,q2[0])-ref).tolist(),
                    det2=np.linalg.det(two[:2,:2]),det3=np.linalg.det(three[:3,:3]))
    q1=budget(0,35)
    q2=budget(21,14)
    return dict(n=n,nu=nu,off=off,M=M,E=E,m2=m2,E2=E2,tail=J,tail2=J2,
                price=17*E*area**2,q1=q1,q2=q2,
                first=[u,u/64],second=[6+w,w],tests=[test(d) for d in (.002,.001,.0005)])
def compute():
    return [sample(n,nu) for nu in (.001,.0005) for n in (32,64,96)]
