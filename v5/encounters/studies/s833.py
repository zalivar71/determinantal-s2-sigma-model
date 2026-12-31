from decimal import Decimal as D, getcontext
from pathlib import Path
import json

getcontext().prec=44
p=Path(__file__).resolve().parents[1]
a,b=D('.6'),D('.8')
q=a/b
T=D(16)
r=[0,0,1,-1,-1,1,0,0]
profiles={'apart':[0,1,0,0,0,0,-1,0],
          'gap':[0,0,0,0,0,0,1,-1],
          'on':[0,-2,1,1,1,1,-2,0]}


def encode(d):
    return json.dumps(d, ensure_ascii=False, sort_keys=True, allow_nan=False, indent=2)+'\n'


def sample(mode,i,j,rho,sign,sigma=1):
    # Right and left values of H on unit intervals of |z|
    def h(side,v):
        return (1+(q+D('.12')*sign*side*r[k])**2+
                (D('.24')*v*profiles[mode][k])**2).sqrt()
    lengths=[]
    for k in range(len(r)):
        lengths.append((h(1,i)+h(rho,j*sigma))/2)
    end=sum(lengths)
    tail=b*(T-end)
    if not (tail > 0): raise ValueError("numerical condition in study 833")
    return lengths+[T-end],tail


def evaluate(packet):
    lengths,tail=packet
    t=x=D(0)
    moments=[D(0)]*4
    for idx,dt in enumerate(lengths):
        dx=D(1) if idx<len(lengths)-1 else tail
        right=t+dt
        slope=b-dx/dt
        intercept=t*dx/dt-x
        for k in range(4):
            moments[k]+=slope*(right**(k+2)-t**(k+2))/(k+2)
            moments[k]+=intercept*(right**(k+1)-t**(k+1))/(k+1)
        x+=dx
        t=right
    return moments+[b*T-x]


def pair(mode,rho,sign,sigma=1):
    d=[D(0)]*5
    for i,j in ((0,0),(0,1),(1,0),(1,1)):
        y=evaluate(sample(mode,i,j,rho,sign,sigma))
        d=[v+(-1)**(i+j)*u for v,u in zip(d,y)]
    return d


def compute_data():
    d={}
    for mode in profiles:
        def avg(rho,sigma=1):
            return [(v+w)/2-q0 for v,w,q0 in zip(pair(mode,rho,1,sigma),
                    pair(mode,rho,-1,sigma),pair(mode,rho,0,sigma))]
        plus,minus=avg(1),avg(-1)
        d[mode]=[float(x-y) for x,y in zip(plus,minus)]
        d[mode+'_low']=[float(x) for x in plus[:2]]
        if mode=='apart':
            d['height']=[float(x-y) for x,y in zip(plus,avg(1,-1))]
            d['bare']=[float(pair(mode,1,0)[0])]
        if mode=='gap':
            t0=sample(mode,1,1,1,0)[0]
            slope=sample(mode,1,1,1,1)[0]
            delay=sum(slope[:-1])-sum(t0[:-1])
            late=pair(mode,1,1)
            early=pair(mode,1,0)
            d['delay']=[float(delay),float(late[2]-early[2]-2*delay*early[1]-delay**2*early[0])]
    u,v=D('1.4'),D('1.2')
    zs,zt=(1/u+1/v)/2,(1/u-1/v)/2
    P,H=zt/zs,1/zs
    d['cut']=[float(b+(P*P-1)/H)]
    return d

replay_data = compute_data
