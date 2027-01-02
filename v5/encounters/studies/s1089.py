from pathlib import Path
from itertools import product
import math as m
import json

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def network(rows):
    # radial edges and both limiting directions in space and time
    W=rows[0][-1]
    T=len(rows)-1
    C=rows[-1][1]
    values=sum(rows,[])
    n=len(values)
    d=[[0 if i==j else 1000 for j in range(n)] for i in range(n)]
    for i,j in product(range(n),repeat=2):
        t,r=divmod(i,5)
        s,x=divmod(j,5)
        if abs(t-s)<=1 and (abs(r-x)==1 or (r==x and r in (0,4))):
            d[i][j]=max(0,values[j]-values[i])
    for k,i,j in product(range(n),repeat=3):
        d[i][j]=min(d[i][j],d[i][k]+d[k][j])
    P,Q,Z=2,3,T*5+1
    ans=max(C-values[P]-d[Q][Z],0)
    H=[max(0,C-d[i][Z],min(C,values[P])-d[i][P]) for i in range(n)]
    if any(H[j]-H[i]>d[i][j] for i,j in product(range(n),repeat=2)):
        raise ValueError('infeasible envelope')
    # Enumerate masses in the four bins, retaining all predecessor slices
    possible={tuple(min(C,x) for x in rows[T])}
    for t in reversed(range(T)):
        row=rows[t]
        cap=[b-a for a,b in zip(row,row[1:])]
        prev=set()
        for weights in product(*(range(v+1) for v in cap)):
            if sum(weights)!=C:
                continue
            h=tuple(sum(weights[:i]) for i in range(5))
            for g in possible:
                if all(0<=g[r+1]-h[r]<=rows[t+1][r+1]-row[r] and
                       0<=h[r+1]-g[r]<=row[r+1]-rows[t+1][r] for r in range(4)):
                    prev.add(h)
                    break
        possible=prev
    return [ans,H[Q]-H[P],min(h[3]-h[2] for h in possible),d[Q][Z]]

def profile(x):
    z=x*10
    if abs(z)>=1:
        return 0.,0.,0.,0.
    h=1/(1-z*z)
    f=m.exp(1-h)
    df=-2*z*h*h*f
    ddf=(4*z*z*h**4-2*h*h-8*z*z*h**3)*f
    return f,df*10,f+z*df,(2*df+z*ddf)*10

def example(n):
    step=.2/n
    samples=[(step*(i+.5)-.1) for i in range(n)]
    def core(delta,R):
        values=[]
        for x in samples:
            r=1+x
            if r>R:
                continue
            f,df,_,_=profile(-x)
            _,_,g,dg=profile(x)
            u=-f+delta*g
            ut=-df+delta*dg
            ur=df+delta*dg
            values.append(ut*ut+(ur-u/r)**2)
        return 2*m.pi*step*m.fsum(values)
    gross=4*m.pi*step*m.fsum(profile(x)[3]**2 for x in samples)
    charge=step*m.fsum((5+x)*profile(x)[3] for x in samples)
    vel=[profile(x)[3]/(5+x) for x in (-.03,.03)]
    base=core(0.,1.)
    ratios=[]
    errors=[abs(charge)]
    for delta in (.0004,.0002,.0001):
        plus,minus=core(delta,1.),core(-delta,1.)
        ratios.append((plus-base)/(gross*delta**2))
        errors.append(abs((plus-minus)/(8*m.pi*delta)-1))
        errors.append(abs(core(delta,1.2)-core(-delta,1.2)))
    return ratios,max(errors),abs(vel[0]-vel[1])

def compute_data():
    a,b,c=[0,0,1,3,4],[0,1,3,4,4],[0,3,4,4,4]
    x,y,z=example(640)
    low=example(320)
    return dict(graph=network([a,b,c])+network([a,a,b,c])+network([a,a,b]),
                ratios=x,errors=[y,low[1],max(abs(i-j) for i,j in zip(x,low[0]))],spread=[z])

replay_data = compute_data
