from pathlib import Path
import math as m
import json
import cmath as cm
import itertools as it

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def add(x,y):
    return (x[0]+y[0],x[1]+y[1],x[2]+y[2])

def sub(x,y):
    return (x[0]-y[0],x[1]-y[1],x[2]-y[2])

def mul(a,x):
    return (a*x[0],a*x[1],a*x[2])

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

def norm(x):
    return m.sqrt(dot(x,x))

def step(t):
    if t<=0:
        return 0.,0.
    if t>=1:
        return 1.,0.
    a,b=m.exp(-1/t),m.exp(-1/(1-t))
    return a/(a+b),a*b/(a+b)**2*(1/t**2+1/(1-t)**2)

def test(n,radius,sign):
    S=8.
    h=S/n
    L=[];R=[];r=[];theta=[]
    q=m.sqrt(1-radius**2)
    for i in range(n+1):
        f,df=step(2*min(i,n-i)/n)
        t=.52*f
        theta.append(t)
        x=q*q+radius*radius*m.cos(t)
        y=radius*m.sin(t)
        z=q*radius*(1-m.cos(t))
        L.append((x,y,z))
        R.append((x,sign*y,sign*z))
        r.append(.52*radius*df*2/S)
    # Opposite vertex by reflection in the line of the sum of neighbours.
    row=L[:]
    edge=dev=err=cost=exact=0.
    for i in range(1,n+1):
        nxt=[R[i]]
        for j in range(1,n+1):
            u=add(nxt[-1],row[j])
            nxt.append(sub(mul(2*dot(u,row[j-1])/dot(u,u),u),row[j-1]))
        edge=max(edge,norm(sub(nxt[n],R[i])))
        if i>1:
            j=i-1
            U=mul(.5/h,sub(row[j+1],row[j-1]))
            V=mul(.5/h,sub(nxt[j-1],prev[j+1]))
            # V above is minus the partial t derivative along the diagonal.
            xs=add(mul(2.,U),V)
            dev=max(dev,norm(V) if sign==1 else norm(sub(row[j],L[0])))
            active=norm(xs) if sign==1 else norm(V)
            err=max(err,abs(active-2*r[j]))
            g=m.sqrt(1-4*r[j]**2)
            cost+=h*g*(m.sqrt(1+(active/g)**2)-1)
        if radius==1.:
            for j in range(n+1):
                t=theta[j]+sign*theta[i]
                exact=max(exact,norm(sub(nxt[j],(m.cos(t),m.sin(t),0.))))
        prev,row=row,nxt
    g=[m.sqrt(1-4*v*v) for v in r]
    W=h*sum(1-y for y in g)
    # Reconstruct a triangle independently from L and the type of its diagonal.
    row=L[:]
    recovery=0.
    for i in range(1,n+1):
        diagonal=L[0]
        if sign==1:
            diagonal=sub(mul(2*dot(row[0],row[1])/dot(row[1],row[1]),row[1]),row[0])
        nxt=[diagonal]
        for j in range(1,len(row)-1):
            u=add(nxt[-1],row[j+1])
            nxt.append(sub(mul(2*dot(u,row[j])/dot(u,u),u),row[j]))
        recovery=max(recovery,norm(sub(nxt[-1],R[i])))
        row=nxt
    return [edge,dev,err,abs(cost-W),exact,recovery]

def census(M):
    lists=[[(j,(j+k)%(2*M)) for j in range(2*M) for k in range(t,2*M,2)] for t in (0,1)]
    diff=max(abs(sum(row[g]==j for row in lists[0])-sum(row[g]==j for row in lists[1]))
             for g in (0,1) for j in range(2*M))
    def moment(data,l,r):
        return sum(cm.exp(1j*m.pi*(l*i+r*j)/M) for i,j in data)/len(data)
    err=max(abs(moment(lists[0],l,r)-moment(lists[1],l,r))
            for l in range(-2*M,2*M+1) for r in range(-2*M,2*M+1) if abs(l)+abs(r)<2*M)
    hits=[moment(d,-M,M).real for d in lists]
    noise=(2**(1/(2*M))-1)*.8
    Z=[noise*cm.exp(1j*m.pi*j/6) for j in range(12)]
    gap=min((((1+x).conjugate()*(1+y))**M).real for x in Z for y in Z)
    return [diff,err,*hits,gap]

def shuffle():
    k=6
    v=[sum(i<2 and j<3 for i,j in enumerate(a))/k for a in it.permutations(range(k))]
    p,q=2/k,3/k
    return [min(v),max(v),abs(sum(v)/len(v)-p*q),
            abs(sum((x-p*q)**2 for x in v)/len(v)-p*(1-p)*q*(1-q)/(k-1))]

def metric():
    n=256
    r=[.52*.8*step(j/n)[1]/4 for j in range(n+1)]
    g=[m.sqrt(1-4*x*x) for x in r]
    xi=[(1+y)/2 for y in g]
    l=[x/y for x,y in zip(r,xi)]
    W=8*sum(1-y for y in g)/n
    return [W,abs(16*sum(i*i*j for i,j in zip(l,xi))/n-W),
            max(abs((1-i*i)/(1+i*i)-j) for i,j in zip(l,g)),max(l)]

def compute_data():
    out={}
    for s,k in ((1,'shape'),(-1,'speed')):
        a,b=[test(n,.8,s) for n in (80,160)]
        out[k]=[b[0],b[1],a[2],b[2],a[3],b[3],test(72,1.,s)[4],b[5]]
    out['census']=census(4)
    out['shuffle']=shuffle()
    out['metric']=metric()
    x,y=.23,.37
    out['frames']=[m.cos(x)*m.cos(y)-m.sin(x)*m.sin(y)*m.cos(t) for t in (.4,1.3)]
    return out

replay_data = compute_data
