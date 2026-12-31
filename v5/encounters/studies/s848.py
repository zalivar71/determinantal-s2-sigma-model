from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]
a,b=.6,.8
r,g=1.5,.125


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def balances(V,n):
    d=math.sqrt(1+g*g-V*V)
    q=V/d
    w=(1+g*g)/d-a*q-b
    m=q-a/b
    j=-g/d
    S=-V*g/d
    F=S-a*j
    c=n*F/w
    return [w,m,c,w*j-m*F,n*j-m*c,n*(g*g/d+b-d)-c*S,
            math.sqrt(1-n*n)*(b-d)]


def local(sign):
    c=sign*b
    V=a-c*g
    d=math.sqrt(1+g*g-V*V)
    xi=-2*V*g/(1+g*g)-c
    zeta=V+xi*g
    A=2*V*g/(1+g*g)
    B=(1-V*V)/(1+g*g)
    C=2*d*d*g/(r*(1+g*g))
    gr=.3
    def trial(hprime):
        vr=b*g*hprime-c*gr
        vt=A*vr+B*gr+C
        return vt+2*c*vr+c*c*gr
    h=-sign*d/(b*r)
    # First column of (M+cI)^2 contracted with (1,c).
    jet=(A+c)**2+B+c*(A+2*c)
    k=r*g/d
    newr=r+c*.4
    newg=b*k/(newr-sign*a*k)
    newd=math.sqrt(1+newg**2-(a-c*newg)**2)
    return [xi*xi+zeta*zeta,xi-c,trial(h),trial(-h),jet,newr*newg/newd]


def angular():
    # 3-point quadrature for cos(theta) and four equally spaced azimuths.
    v=[0.,0.,0.]
    for z,weight in ((0,8/9),(math.sqrt(.6),5/9),(-math.sqrt(.6),5/9)):
        for i in range(4):
            t=math.pi*i/2
            n=(math.sqrt(1-z*z)*math.cos(t),math.sqrt(1-z*z)*math.sin(t),z)
            for j in range(3):
                v[j]+=weight*math.pi/2*n[j]*n[0]
    return v+[-r*r*g*v[0],r**3*v[0]]


def compute_data():
    return dict(outward=balances(a-b*g,1),inward=balances(a+b*g,1),
                slant=balances(a-b*g,.6),general=balances(.41,.6),
                plus=local(1),minus=local(-1),first=angular())

replay_data = compute_data
