from pathlib import Path
import json
import mpmath as mp
p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def h(x):
    return 630*x**4*(1-x)**4

def dh(x):
    return 2520*x**3*(1-x)**3*(1-2*x)

def ddh(x):
    return 2520*x**2*(1-x)**2*(3*(1-2*x)**2-2*x*(1-x))

def moment(x,n,d):
    # Direct polynomial expansion of the kernel integral, cut off at x.
    t=min(x,1)
    return 630*sum((-1)**(i+j)*mp.binomial(4,i)*mp.binomial(n,j)*
                   mp.fac(4+i)/mp.fac(4+i-d)*x**(n-j)*t**(5+i-d+j)/(5+i-d+j)
                   for i in range(5) for j in range(n+1))

def inside(u,v,m):
    left=right=mp.mpf('0')
    for n in range(22):
        a,b=moment(u,n,1),moment(u,n,2)
        c,d=moment(v,n,1),moment(v,n,2)
        w=(-m)**n/(4*mp.fac(n)**2)
        left+=w*(a*c+b*d/m)
        right+=w*(b*c-a*d/m)
    return [left,right]

def contour(u,v,m):
    def coeff(x,y):
        return mp.re(sum(mp.exp(s*x-m*y/s)
                         for s in (mp.exp(2j*mp.pi*k/48) for k in range(48)))/48)
    h=mp.mpf('1e-8')
    mixed=(coeff(u+h,v+h)-coeff(u+h,v-h)-coeff(u-h,v+h)+coeff(u-h,v-h))/(4*h*h)
    return [coeff(u,v),mixed]

def levels(s):
    rows=[]
    for m in (mp.mpf('.5'),mp.mpf('1.5')):
        r=-m/s
        x=mp.quad(lambda t:mp.exp(-r*t)*ddh(t),[0,1])/r**2
        y=mp.quad(lambda t:mp.exp(-r*t)*(2*dh(t)+t*ddh(t)),[0,1])/r**2
        rows.extend([x,y])
    return rows+[mp.det(mp.matrix([[rows[0],-rows[1]],rows[2:][::-1]]))]

def compute_data():
    with mp.workdps(40):
        m=mp.mpf('.5')
        result={'directions':[],'kernel':[],'window':[],'levels':[],'tail':[]}
        for a,b in [((2,-1),(3,4)),((0,1),(0,1)),((1,1j),(1,-1j))]:
            x,y=a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
            result['directions'].extend([abs(x),abs(y),abs(x)**2+abs(y)**2])
        for u,v in [('.3','.6'),('1.3','1.6')]:
            u,v=mp.mpf(u),mp.mpf(v)
            result['kernel'].extend(contour(u,v,m))
            result['window'].extend(inside(u,v,m))
        for s in (5,50):
            result['levels'].extend(levels(s))
        for mu in map(mp.mpf,('.7','3')):
            result['tail'].append(2*mp.quad(lambda x:min(1,mu/(4*x))**2,
                                             [0,mu/4,mp.inf]))
        return {key:[float(t) for t in items] for key,items in result.items()}

replay_data = compute_data
