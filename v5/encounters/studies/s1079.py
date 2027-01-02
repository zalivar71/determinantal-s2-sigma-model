from pathlib import Path
import math as m,json
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'
def read(a,S,B):
    C=-m.sqrt(1-S*S)
    G=a*S/m.sqrt(1-a*a)
    V=a*C
    d=m.sqrt((1+G*G)*(1-V*V))
    A=a*a*C*S/.8+B*d/(1+G*G)/(1/d)
    t=1.3+S
    return C*C*A*t*t/(V*t)**2-C*S/.8
def compute_data():
    a=.63
    s=a**-2-1
    B=.037
    x,y=.8,.3
    r,t=read(a,x,B),read(a,y,B)
    k=(r-t)/(x*x-y*y)
    f=.79
    q=read(f,x,B*(s+x*x)/(f**-2-1+x*x))
    def diff(z):
        return read(a,x*z,B*z)-read(a,y*z,B*z)
    def mix(z):
        return B*z*((a*(1+z))**-2-a**-2)
    return dict(axis=[abs(k-B),abs(r/k-x*x-s),abs(q-r),read(a,x,2*B)/r],order=[diff(.2)/diff(.1),mix(.0002)/mix(.0001)])

replay_data = compute_data
