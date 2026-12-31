import math,json
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    rows=((1.,.5,.3),(.75,-.4,.8))
    u,psi=.08,.34
    A=sum(4*f*f*g*g for f,g,h in rows)
    B=sum(4*f*f*h*h for f,g,h in rows)
    C=sum(4*f*f*g*h for f,g,h in rows)
    base=sum(2*(f*f+.5*u*u*(g*g+h*h))**2 for f,g,h in rows)
    def pair(s,t):
        c=A+s*t*B
        d=(t-s)*C
        e=sum((g*g-h*h)**2/4+s*t*g*g*h*h for f,g,h in rows)
        k=sum((t-s)*(g*g-h*h)*g*h/2 for f,g,h in rows)
        z=complex(c,-d)*u**2*complex(math.cos(2*psi),math.sin(2*psi))
        z4=complex(e,-k)*u**4*complex(math.cos(4*psi),math.sin(4*psi))
        return [base+z.real+z4.real,z.imag+2*z4.imag,abs(z)]
    s,t=1,-1
    gain=sum((g*h)**2 for f,g,h in rows)
    mixed=[B*u*u*math.cos(2*psi)+gain*u**4*math.cos(4*psi),
           B*u*u*math.sin(2*psi)+2*gain*u**4*math.sin(4*psi)]
    # radius moments of two unit test intervals
    def coeff(i):
        return [-((i+1)**4-i**4)/32,((i+1)**6-i**6)/576]
    b,ell,z,time,e,m=.8,.07,2.,-.8,1.3,.24
    return dict(first=coeff(1),second=coeff(3),boost=-.25,
                centre=ell*(z+time*m/e),intercept=ell**4*e*z,
                same=pair(s,s),other=pair(s,t),mixed=mixed,
                gap=u*u*(A+B-math.hypot(A-B,2*C)),
                spacing=A*B-C*C)

replay_data = compute_data
