from pathlib import Path
from math import sqrt
import json

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'


def compute_data():
    a,lam,c = .2,.01,.5
    b = sqrt(1-a*a)
    D = sqrt(1+lam**2)
    d = 1-b/D
    data = {}
    for phi in (1.,.75):
        k1,k2 = (1+phi)/2, .5-phi/4
        r = []
        for x,y in ((k1,k2),(1-k1,1-k2)):
            r.extend([x+2*y,x*x+2*y*y,x*(x-1),y*(y-1)])
        data['swaps'+str(phi)] = r
    data['law'] = []
    data['division'] = []
    for k in (.4,.2,0.,.05,.15):
        V = k*sqrt(c)
        Z = -k*sqrt(c)
        M11,M22 = 1+lam**2,1+Z**2-V**2
        detroot = sqrt(M11*M22)
        L = detroot/M22
        work = detroot+L*V*(V-a*sqrt(c))-b
        flux = -Z*L*(V-a*sqrt(c))
        S = -Z*L*V
        data['law'].extend([work,flux,S])
        plus = D*c*(k-a/2)**2
        rest = D*(d-c*a*a/4)
        speed = -D*c*a*a/(4*rest)
        data['division'].extend([plus,rest,speed,-1+speed**2+c*k*k*(1-speed)**2])
    data['price'] = [(b*(2*a)**2-2*d-2*a*a)/(a*a), b*4*.5,0.]
    data['paths'] = []
    for H in ((1.,.5,.75,.75),(.75,0.,.5,1.),(1.,.75,.5,.5)):
        drop = sum(max(x-y,0.) for x,y in zip(H,H[1:]))
        rise = sum(max(y-x,0.) for x,y in zip(H,H[1:]))
        data['paths'].extend([H[0]-drop,min(H),drop+rise])
    data['chord'] = []
    for s in (-1,1):
        data['chord'].append(sum(weight*max(0,s*(.25+v))
                                 for weight,v in ((.25,-1),(.75,1))))
    return data

replay_data = compute_data
