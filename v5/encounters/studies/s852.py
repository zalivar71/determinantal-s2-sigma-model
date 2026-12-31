from pathlib import Path
import math,json
pdir=Path(__file__).resolve().parents[1]
p=pdir
m=.75
c=m/.8


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def sample(k,i):
    a=math.pi*i/4
    return (math.sin(a),math.hypot(m,k)*math.cos(a),-k*math.cos(a))


def density(v):
    f,t,x=v
    return ((x*x-t*t+m*m*f*f)**2/8+m*m*f**4/6-m*m*f*f*x*x/2)


def direct(k,l):
    def term(i,j):
        x=sample(k,i)
        y=sample(l,j)
        return density(tuple(a+b for a,b in zip(x,y)))-density(x)-density(y)
    return math.fsum(term(i,j) for i in range(8) for j in range(8))/64


def symbol(t,k):
    return t*t/(t*t-k*k)


def test(q):
    k=2
    w,z=math.hypot(k,m),math.hypot(q,m)
    d,total,coeff=0,0,0
    data=[]
    for i in (1,-1):
        for j in (1,-1):
            r=direct(i*k,j*q)
            h=symbol(w+z,i*k+j*q)+symbol(w-z,i*k-j*q)
            val=r-c*c*h/4
            if i==1:
                data.extend([r,h,val])
            dt=.5/abs(i*k/w-j*q/z)
            d+=dt*r
            total+=dt*val
            coeff+=dt*val*(.5/w)**2*(.5/z)**2
    return data+[d,total,coeff]


def compute_data():
    return dict(low=test(1),zero=test(1.25),high=test(1.5),
                slow=[symbol(1/L**2,1/L) for L in (16,32)])

replay_data = compute_data
