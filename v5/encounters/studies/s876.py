from pathlib import Path
from math import hypot,sqrt,sin,cos
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def compute_data():
    G=((2,0,1),(0,1,-1))
    u,v=.5,-.25
    a,b,c=6-u*u,-1-u*v,3-v*v
    d=sqrt(a*c-b*b)
    f,g,h=c/d,-b/d,a/d
    x,y=f*u+g*v,g*u+h*v
    e=d+x*u+y*v-1
    s2=sum((x*r+y*t)**2 for r,t in zip(*G))
    B2=sum((G[0][i]*G[1][i-2]-G[0][i-2]*G[1][i])**2 for i in range(3))
    jet=[e,s2,B2,f+h-2,f-1,g,h-1]
    # W=2x+iy at this point, followed by arbitrary second derivatives
    Z=(0,2,1j,0)
    P=(1,0,0,1)
    Q=(1,0,0,-1)
    A=((1j,2,0,1),(2,1,1j,3),(0,1j,-2,1),(1,3,1,2+1j))
    def form(x,y):
        return sum(x[i]*y[j]*A[i][j] for i in range(4) for j in range(4))
    normal=(Z,tuple(t.conjugate() for t in Z))
    C=((-3/16,5/16),(5/16,-3/16))
    pairs=((0,0),(0,1),(1,0),(1,1))
    tr=sum(C[i][j]*form(normal[i],normal[j]) for i,j in pairs)
    rem=sum(C[i][j]*C[k][l]*form(normal[i],normal[k])*form(normal[j],normal[l])
            for i,j in pairs for k,l in pairs)
    rem-=2*sum(C[i][j]*form(normal[i],P)*form(normal[j],Q) for i,j in pairs)
    wave=sum(A[i][i] for i in (1,2,3))-A[0][0]
    full=sum((-1 if (i==0)!=(j==0) else 1)*A[i][j]**2 for i in range(4) for j in range(4))
    cross=tr-wave
    prod=2*(full-rem)-cross**2
    T=.9
    r=1.5
    D=hypot(r*sin(T/r),r*(1-cos(T/r)))
    chord=[D,12*(1-(D/T)**2)/T**2,(T*T*T*T/3-T**4/4)/T**4]
    t,s=.2,.47
    # r_tt +/- 2r_ts + r_ss, dimensionless angles
    circle=[hypot(-2*cos(t)*cos(s)+j*2*sin(t)*sin(s),
                  -2*cos(t)*sin(s)-j*2*sin(t)*cos(s))/r for j in (1,-1)]
    w,z=.6,-.8
    m=1.3
    S=(-m*w,-m*z,m*(w*w+z*z))
    B=(m*w,m*z,m)
    energy=hypot(*S,*B)
    return dict(jet=jet,hessian=[cross.real,cross.imag,prod.real,prod.imag],
                chord=chord,circle=circle,period=[energy]+[(S[i]+B[i])/energy for i in range(3)])

replay_data = compute_data
