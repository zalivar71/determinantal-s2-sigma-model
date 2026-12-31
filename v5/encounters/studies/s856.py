from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def cross(sign,extra):
    r=5
    a=sign*(1+2j)
    d=2-1j
    c=-3j*a+extra
    out=[]
    for g,h,f in [(a,c,d),(a.conjugate(),c.conjugate(),d.conjugate())]:
        v=r*g+1j*h
        z=1j*f
        out.append((abs(v+z)**2-abs(v)**2-abs(z)**2)/2)
    return out+[abs(c)**2+25*abs(a)**2,-2*(c.conjugate()*3j*a).real]


def slow(w):
    v=[0,.6,-.8]
    e=sum(w)
    p=sum(x*y for x,y in zip(w,v))
    i=sum(x*(1-y*y) for x,y in zip(w,v))
    s=sum(x*z*(y-t)**2 for x,y in zip(w,v) for z,t in zip(w,v))/(2*e**2)
    return [e,p,i,s]


def kernel(x,y):
    # Taylor polynomial of 1/length at offset x,y
    q=x*x+y*y
    def coeff(i,j):
        u={(1,0):2*x/q,(0,1):2*y/q,(2,0):1/q,(0,2):1/q}
        def power(n,i,j):
            if n==0:
                return float(i==0 and j==0)
            return sum(v*power(n-1,i-a,j-b) for (a,b),v in u.items()
                       if a<=i and b<=j)
        return sum(f*power(n,i,j) for n,f in enumerate((1,-.5,.375,-.3125)))/math.sqrt(q)
    return 6*coeff(3,0)+2*coeff(1,2)


def compute_data():
    return dict(front=cross(1,0)+cross(-1,0)+cross(1,1),
                slow=slow([1,4,3])+slow([1,5,3])+slow([1,3,4]),
                axial=[kernel(-2,1),kernel(2,1)])

replay_data = compute_data
