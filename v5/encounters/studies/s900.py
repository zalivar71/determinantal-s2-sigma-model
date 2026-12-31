from pathlib import Path
import math
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet(e):
    # N on equator, two local components of a three-dimensional jet
    a,b=.6,.8
    v,w=a+.2*e**2,.3*e
    g,l=.1*e**2,-.4*e
    G2=g*g+l*l
    V2=v*v+w*w
    dot=v*g+w*l
    d=math.sqrt((1+G2)*(1-V2)+dot*dot)
    q=((1+G2)*v-dot*g)/d
    P=((1+G2)*w-dot*l)/d
    j=-((1-V2)*g+dot*v)/d
    A=((1-V2)*l+dot*w)/d
    return [b*P/e,b*A/e,b**3*(q-a/b)/e**2,b**3*j/e**2,
            (-q*g-P*l-a*j)/e**2]

def cross(x,y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]

def compute_data():
    a,b,s=.6,.8,.36
    k=math.sqrt(a*a-s*s)/b
    u=-a*s/b**2/((2*k)**2+(2*s/b)**2)
    start=s*s/(4*b*k)
    turn=(a*a+b*b*k*k)/(4*b*k)
    flux=turn-start
    y,z,r=1.2,.7,3
    boundary=b*b*r*r*(math.exp(-z*r)/r)*(-(y+1/r)*math.exp(-y*r)/r)
    boundary+=b*b*(z+1/r)*math.exp(-(y+z)*r)
    h,m=5,4
    power=m*(m+1)/(h+1)**2
    weight=power*(-2/(h+1)+2/(h+.5))
    # Rotate by pi in the equator and reverse vertical component
    signs=cross([-.6,-.8,0],[.8,-.6,-2])
    freq=[((j*.2)**2-(a if j%2 else 0)**2)/b**2 for j in range(1,6)]
    return dict(jet=jet(.001),parity=signs,frequency=freq,
                quarter=[u,flux,flux/((start+turn)/2)],boundary=[boundary,weight])

replay_data = compute_data
