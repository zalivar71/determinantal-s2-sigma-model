from pathlib import Path
from math import sqrt, cos, pi
import json

p = Path(__file__).resolve().parents[1]


def encode(data):
    return json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n'


def pair(h,hx,tx,ht=.0):
    # Tangent frame (increasing latitude, increasing longitude).
    c=sqrt(1-h*h)
    v=(ht/c,.6*c)
    g=(hx/c,tx*c)
    l=1+g[0]**2-v[0]**2
    n=1+g[1]**2-v[1]**2
    off=g[0]*g[1]-v[0]*v[1]
    d=sqrt(l*n-off*off)
    return [(n*g[0]-off*g[1])/d,-h*(l*v[1]-off*v[0])/d]


def kernel(U,V,z):
    w=(U+z)*(V-z)
    term=total=1.
    for i in range(1,14):
        term*=-w/(4*i*i)
        total+=term
    return total


def det(rows):
    a,b,c=rows
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))


def compute_data():
    step=1.e-5
    U,V=.5,2.
    data=dict(nulls=[pair(.2,0.,0.,.1)[0]]+pair(0.,0.,.35),
              derivative=[(x-y)/(2*step) for x,y in
                          zip(pair(step,step,0.),pair(-step,-step,0.))])
    data['kernel']=[]
    for z in (1.8,1.9):
        data['kernel'].extend(((kernel(U+step,V,z)-kernel(U-step,V,z))/(2*step),
                               (kernel(U,V+step,z)-kernel(U,V-step,z))/(2*step)))
    readings=[]
    for j in range(3):
        row=[0.,0.,0.]
        for k,A,B in ((0,1,0),(1,0,1),(2,1,0)):
            factor=-.75*cos(k*j*pi/2)
            rho=1/(1+(k/.75)**2)
            for i,t in enumerate((A,B,rho*A-B)):
                row[i]+=factor*t
        readings.append(row)
    data['parity']=[det([[s*x,s*y,s*r*z] for x,y,z in readings])
                    for s,r in ((1,1),(-1,1),(1,-1),(-1,-1))]
    data['shift']=[det([[x,y,2*x-.5*y] for x,y,z in readings])]
    data['delay']=[sum((s*t)**2 for t in (1/8,-1/8)) for s in (1,-1)]
    noise=(.001,-.002,.003)
    changed=[[x+t for x,t in zip(row,noise)] for row in readings]
    data['noise']=[det(changed)]+[sum(a*a for a in col) for col in zip(*readings)]
    return data

replay_data = compute_data
