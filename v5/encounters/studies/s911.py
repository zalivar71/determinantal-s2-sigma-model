from pathlib import Path
import json
from math import sqrt, cos, pi

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n'


def compute_data():
    a, b = .6, .8
    q = -.1
    k = a-b*q
    d = sqrt(1+q*q-k*k)
    S = -q*k/d
    w = (1+q*q)/d-a*k/d-b
    data = {'plane': [d,w,S]+[b*S-w+a*s*q for s in (0,-1,2)]}
    # Common correction sin(theta) in relative coordinates.
    data['turn'] = [sum(a*q*cos(i*step) for i in range(4))/4
                    for step in (pi/2, 0.)]
    data['period'] = [2*pi*q*10, b*S-w]
    # Curl of theta(r) e_z cross x / 2. Integrate in polar angle first.
    # theta=1-3r^2+2r^3 on unit ball, a C1 test for this identity.
    poly = [(0,1),(2,-3),(3,2)]
    direct = sum(c/(i+3) for i,c in poly)
    edge = sum(i*c/(3*(i+3)) for i,c in poly)
    data['curl'] = [direct,edge,direct+edge, sum(c for i,c in poly if i==0)]
    x, y = .4,-.6
    G = ((.25,-.5),(.7,.3),(.2,.9))
    U,V = [1+sum(g[i]**2 for g in G) for i in (0,1)]
    C = sum(i*j for i,j in G)
    h = sqrt(U*V-C**2+U*x*x+2*C*x*y+V*y*y)
    tr = sum((r*r*(V+x*x)+2*r*s*(-C+x*y)+s*s*(U+y*y))/h for r,s in G)
    K = .8
    w = h-b-a*K*x
    r = w+b*(G[2][0]*x+G[2][1]*y)-a*K*G[2][0]
    data['stress'] = [h,tr,w,r]
    # Work and canonical momentum integrated on a unit cube of constant jet.
    data['cell'] = [.25*(b*(w+b)/(1-a)+w)+b*.01+.02,
                    .25*(b*abs(G[2][0]*x+G[2][1]*y)+w)]
    dist = [2., 64., 2048.]
    scales = [32**i for i in range(4)]
    data['scales'] = [sum(R/4<=d<=6*R for R in scales) for d in dist]
    return data

replay_data = compute_data
