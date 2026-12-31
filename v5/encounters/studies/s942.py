from pathlib import Path
import math as m
import json
from fractions import Fraction as R
p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    d={}
    def write(name,row):
        d[name]=[float(v) for v in row]
    for i,(a,b) in enumerate(((R(0),R(1)),(R(3,5),R(4,5)))):
        mass=a/b
        t=-R(1,5)
        other=-(a+t)/(1+a*t)
        for k2 in (1,2,3):
            M=mass**2+k2
            def phase(v):
                return mass*(1+v*v)+2*v/b
            def jac(v):
                return (mass*phase(v)+k2)/M
            def pot(v,w):
                return (phase(v)*phase(w)+k2*(1-v*w)**2)/(jac(v)*jac(w))-M
            z=R(1,4)
            r=R(-1,10)
            w=R(1,7)
            def area(x,y):
                return x*y*(y-x)/(jac(x)*jac(y))
            det=(pot(z,t)*pot(r,w)-pot(r,t)*pot(z,w))/(k2**2*area(z,r)*area(t,w))
            write(f'factor{i}{k2}',[pot(z,t),pot(z,other),det,t/jac(t),t*t/jac(t)])
            if k2==2:
                for j,word in enumerate(((t,other),(other,t))):
                    cells=[(v,1/jac(v)) for v in word]
                    length=-sum(v*dur for v,dur in cells)/z
                    cells.append((z,length))
                    write(f'block{i}{j}',[sum(dur*v**k for v,dur in cells) for k in range(3)]
                          +[sum(dur*jac(v) for v,dur in cells)]+[pot(z,v) for v,dur in cells])
    # Discrete forward and backward characteristic data.
    size=3
    I=range(size)
    for r in I:
        result=[]
        for t in I:
            F={}
            Z={}
            for i in I:
                for j in I:
                    F[i,j]=int(i==r)-sum(R(2+h+l,31)*F[h,l]
                                         for h in range(i) for l in range(j))
                    a,b=size-1-i,size-1-j
                    Z[a,b]=int(b==t)-sum(R(1+2*h+l,29)*Z[h,l]
                                         for h in range(a+1,size) for l in range(b+1,size))
            result.append(sum(F[i,j]*Z[i,j]*(R(2+i+j,31)-R(1+2*i+j,29)) for i in I for j in I))
        write('pair'+str(r),result)
    # F1=cos(3s)cos(x), F2=cos(2s)cos(x), Z2=sin(2s)cos(x).
    def omega(s):
        return ((-3*m.sin(3*s)+2*m.sin(2*s))*m.sin(2*s)
                -(m.cos(3*s)-m.cos(2*s))*2*m.cos(2*s))
    write('sign',[-2*(omega(m.pi/2)-omega(0))])
    for n in (1,3,7):
        B=top=norm=0
        sums=[]
        for sign in (-1,1):
            q0=q1=0
            for i in range(4*n):
                v=sign*(1,-1,-1,1)[i%4]*R(1,4)
                q0+=v**2/n
                q1+=v**2*(R(i)+R(1,2))/n**2
                if sign==1:
                    def pot(q):
                        return 2*R(1,4)*q+R(1,16)*q*q
                    diff=pot(v)-pot(-v)
                    B+=diff/n
                    top=max(top,abs(B))
                    norm+=diff**2/n
            sums+=[q0,q1]
        write(f'fine{n}',sums+[norm,B,top])
    for i,(x,t) in enumerate(((0,0),(1,1),(1,-1),(2,1))):
        # squared distances of two unit interval translates in L2
        write(f'shift{i}',[sum((int(0<=j<1)-int(0<=j+x+sg*t<1))**2 for j in range(-5,6))
                           for sg in (-1,1)])
    return d

replay_data = compute_data
