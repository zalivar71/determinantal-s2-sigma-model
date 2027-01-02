from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def integrate(f,a,b,n=512):
    h=(b-a)/n
    return h/3*(f(a)+f(b)+m.fsum((4 if j%2 else 2)*f(a+j*h) for j in range(1,n)))

def modes(a,b):
    # k=+/-3/4, m=1
    v=0.6
    lo,hi=-1,1
    for _ in range(64):
        z=(lo+hi)/2
        if a*a/(1+v*z)**2>b*b/(1-v*z)**2:
            lo=z
        else:
            hi=z
    z=(lo+hi)/2
    K=a*a/(1+z*v)+b*b/(1-z*v)
    A=a/(1+z*v)/K
    B=b/(1-z*v)/K
    def point(t):
        x=0.8*(A+B)*m.cos(t)
        xz=-0.6*(A+B)*m.sin(t)
        y=(A-B)*m.sin(t)
        return (x*x+xz*xz+y*y,-2*y*xz,(a+b)*m.cos(t)*1.25*x+(a-b)*m.sin(t)*y)
    E,L,I=[integrate(lambda t:point(t)[i],0,2*m.pi,32)/(2*m.pi) for i in range(3)]
    return [z,E,L,I,E+abs(L),1/K]

def field(e):
    # x=cos(kz), y=sin(kz); compute Pi, N_z, S and h directly
    b=1/m.sqrt(2)
    def primary(t):
        x=m.cos(t)
        y=m.sin(t)
        xz=-0.75*y
        d=m.hypot(1,e*x)
        n1,n3=1/d,-e*x/d
        g1,g3=-e*e*x*xz/d**3,-e*xz/d**3
        v1,v2,v3=e*y*n3,n1-e*x*n3,-e*y*n1
        S=-v1*g1-v3*g3
        h=m.sqrt(1+g1*g1+g3*g3+v1*v1+v2*v2+v3*v3+S*S)
        return S,h-2*b
    def average(f):
        return integrate(f,0,2*m.pi,64)/(2*m.pi)
    P=average(lambda t:primary(t)[0])
    W=average(lambda t:primary(t)[1])
    def counter(t):
        dz=b*m.sqrt(2*P)*m.cos(t)
        q=1+dz/(b*b)
        return -q*dz,m.sqrt((1+dz*dz)*(1+q*q))-b*(q+1),q-1
    Pc,Wc,Q=[average(lambda t:counter(t)[i]) for i in range(3)]
    return [P/e**2,(P+Pc)/e**2,Q,W/e**2,Wc/P]

def angle(z,j):
    u=0.5
    k=2*z*u/(1-(z*u)**2)
    if k==0:
        return 0
    w=m.hypot(1,k)
    return k*k*m.exp(-k*k)*((1+1/w)/2)**2/(k/w-z*u)/(2*m.pi*(1+k*z/w)**j)

def compute_data():
    D=[integrate(lambda z:angle(z,j),0,1,1024) for j in range(3)]
    return dict(interior=modes(2,1),right=modes(6,1),left=modes(1,6),
                field32=field(1/32),field64=field(1/64),
                angular=D+[D[0]/D[1],1-D[2]/D[1]],
                turn=[integrate(lambda t:1-(g*m.sin(t))**2,0,2*m.pi,64)
                      for g in (0,0.25,0.5)],
                bound=[2*(2/T+m.fsum(integrate(lambda x:2/(T*x),r/T,2*r/T) for r in [2**j for j in range(1,T.bit_length()-1)]))
                       for T in (8,32,128)])

replay_data = compute_data
