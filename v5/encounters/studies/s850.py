from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]
a,b=.6,.8
m=a/b


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def coeff(y,l):
    M2=m*m+y*y
    direct=.5*abs(l)/math.sqrt(M2+l*l)
    phase=a*(-a/4+m/(4*b*M2)-m*direct/(b*M2))
    return direct+phase


def integrals(y,l):
    n=128
    M2=m*m+y*y
    def lam2(i):
        return M2*math.sin(math.pi*(i+.5)/(2*n))**2
    v=math.fsum(lam2(i)/(l*l+lam2(i)) for i in range(n))/n
    w=math.fsum(1/(l*l+y*y+lam2(i)*m*m/M2) for i in range(n))/n
    return [1-v,w]


def compute_data():
    ep=1/256
    h=math.sqrt(1+m*m+ep*ep)
    v=m/h
    d=math.sqrt(1-v*v-(ep/h)**2)
    q=v/d
    k=(.5,.75,1)
    w=math.sqrt(sum(x*x for x in k)+m*m)
    def row(i):
        return [(float(i==j)-k[i]*k[j]/w**2)/w for j in range(3)]
    x,y,z=map(row,range(3))
    jac=x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
    t,g=7,2.5
    return dict(seed=[q,(h-a*q-b)/ep**2,(v-a)/(1-a*v)/ep**2],
                front=[1/(b*b*(m*m+y*y))-1 for y in (0,1,2)],
                side=[coeff(y,1) for y in (0,1)],
                kernel=integrals(0,1)+integrals(1,.75),
                wake=[jac,t*t*(1/(g*t)-1/t)/((g-1)*t)])

replay_data = compute_data
