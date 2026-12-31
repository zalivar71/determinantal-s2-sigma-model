from pathlib import Path
import json
import mpmath as mp
p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(j,g):
    f=mp.mpf('.7')
    def residual(t):
        dx=mp.matrix([t*(f+g),1,0,t*(g-f)])
        dy=mp.matrix([0,0,1,0])
        metric=mp.diag([-1,1,1,1])+j*(dx*dx.T+dy*dy.T)
        return (dx.T*metric**-1*dx-dy.T*metric**-1*dy)[0]
    # Tangent vectors as complex numbers at the point.
    x=mp.sqrt(j)
    h=mp.mpc('.3','-.4')
    jx=2*x*h.real
    jy=-2*x*h.imag
    M=1+j
    adj=-(h/M-x*jx/M**2)+1j*(1j*h/M-x*jy/M**2)
    def read(t):
        X=x+t*mp.mpc(1,2)
        Y=1j*x+t*mp.mpc(3,4)
        return (abs(X)**2-abs(Y)**2)/(2*mp.sqrt(1+abs(X)**2+abs(Y)**2+
                                                  (mp.conj(X)*Y).imag**2))
    return [mp.diff(residual,0,2)/2,adj.real,adj.imag,mp.diff(read,0)]

def moment(m):
    # t = log r, w = z^m
    def integrand(t):
        j=m*m*mp.exp(-2*t)/mp.cosh(m*t)**2
        dl=-2-2*m*mp.tanh(m*t)
        return 2*mp.pi*j*dl*dl/(1+j)**4
    return mp.quad(integrand,[-mp.inf,-2,0,2,mp.inf])

def transform(mu,k,h):
    om=mp.sqrt(k*k+mu)
    # Spatial transform of the product at a given time, first pulse delayed by h.
    def force(t):
        u=t-h/2
        return (u*u-mp.mpf('.5')+k*k/4)*mp.exp(-u*u-k*k/4+1j*k*h/2)/(2*mp.sqrt(mp.pi))
    def comp(fn):
        return mp.quad(lambda t:fn(om*t)*force(t),[-mp.inf,h/2,mp.inf])
    return comp(mp.cos)+1j*comp(mp.sin)

def band(mu,c):
    edge=c*mp.sqrt(mu/(1-c*c)) if c<1 else mp.inf
    def integrand(k):
        a=(mp.sqrt(k*k+mu)+k)/2
        b=mu/(4*a)
        return a*a*b*b*mp.exp(-a*a-b*b)
    return mp.quad(integrand,[0,edge])/mp.pi

def integrated(mu):
    # Integrate in L after the Gaussian longitudinal frequency integral.
    def value(L):
        q=mu*L**2
        return mu*L/2*q*q*mp.exp(-q/2)/(32*mp.sqrt(mp.pi))
    return mp.quad(value,[0,1,mp.inf])

def compute_data():
    with mp.workdps(30):
        result={'jet':[],'moment':[moment(i) for i in (1,2)],
                'transform':[],'band':[],'scale':[]}
        for j in ('0','.4','3'):
            for g in ('-.6','.6'):
                result['jet'].extend(jet(mp.mpf(j),mp.mpf(g)))
        for val in ('.6','3'):
            mu=mp.mpf(val)
            for k in map(mp.mpf,('-.4','.8')):
                s=transform(mu,k,0)
                om=mp.sqrt(mu+k*k)
                shifted=transform(mu,k,4*mp.pi/(om+k))
                out=sum(-v*v*s/(4j*om) for v in (1,-2))
                result['transform'].extend([s.real,s.imag,abs(s-shifted),out.imag])
            result['band'].extend([band(mu,c) for c in (mp.mpf('.4'),1)])
            result['scale'].append(integrated(mu))
        result['transform'].append(abs(transform(mp.mpf('0'),mp.mpf('1'),0)))
        return {key:[float(t) for t in items] for key,items in result.items()}

replay_data = compute_data
