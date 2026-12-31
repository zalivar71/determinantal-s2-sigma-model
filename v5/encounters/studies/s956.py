from pathlib import Path
import math as m
import cmath as cm
import json

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

R=range(3)
pi=m.pi
def mat(f):
    return [[f(i,j) for j in R] for i in R]
I=mat(lambda i,j:int(i==j))
def mul(a,b):
    return mat(lambda i,j:sum(a[i][l]*b[l][j] for l in R))
def dist(a,b):
    return m.sqrt(sum(abs(a[i][j]-b[i][j])**2 for i in R for j in R))
def rot(v):
    x,y,z=v
    w=[[0,-z,y],[z,0,-x],[-y,x,0]]
    d=cm.sqrt(x*x+y*y+z*z)
    c=cm.sin(d)/d if d else 1
    e=(1-cm.cos(d))/(d*d) if d else .5
    q=mul(w,w)
    return mat(lambda i,j:I[i][j]+c*w[i][j]+e*q[i][j])

def matrix(loops,t):
    # Meridian, latitude in the rotating frame, meridian, then frame shift.
    M=I
    for s,k in loops:
        a=m.asin(s)
        z=m.cos(a)
        b=2*pi*k
        for v in [(0,0,t*a),(b*z,-b*t*s,0),(0,0,-t*a),(-b*z,0,0)]:
            M=mul(M,rot(v))
    return M

def turn(M):
    return m.atan2(M[2][1].real,M[1][1].real)

def profile(angles,loops,N):
    # Moving frame from the actual incoming path. x in [0,1/4].
    step=.25/(len(angles)-1)
    def derivative(y,d):
        g=[-d.real*m.sin(a)+d.imag*m.cos(a) for a in y]
        r=[0.]
        for i in range(1,len(g)):
            r.append(r[-1]+step*(g[i]+g[i-1])/2)
        return r
    def add(a,b,h):
        return [x+h*y for x,y in zip(a,b)]
    y=angles[:]
    phi=0.
    for s,k in loops:
        a=m.asin(s)
        z=m.cos(a)
        b=2*pi*k
        for mode in (0,1,2):
            def velocity(t):
                if mode==1:
                    return 1j*b*s*cm.exp(1j*(phi+b*z*t))
                return (a if mode==0 else -a)*cm.exp(1j*phi)
            count=N*abs(k) if mode==1 else N//4
            h=1/count
            for i in range(count):
                t=i*h
                mid=velocity(t+h/2)
                r=derivative(y,velocity(t))
                u=derivative(add(y,r,h/2),mid)
                v=derivative(add(y,u,h/2),mid)
                w=derivative(add(y,v,h),velocity(t+h))
                y=[x+h*(a1+2*b1+2*c1+d1)/6 for x,a1,b1,c1,d1 in zip(y,r,u,v,w)]
            if mode==1:
                phi+=b*z
    return [m.remainder(x-phi,2*pi) for x in y]

def clock_stats():
    # fixed smooth unit-distance speed, midpoint sums for clock only
    a=b=0.
    n=1024
    for i in range(n):
        t=(i+.5)/n
        x=m.exp(4-1/(t*(1-t)))
        a+=x
        b+=x*x
    return n/a,n*b/(a*a)
def compute_data():
    peak,K=clock_stats()
    d={'clock':[peak,K]}
    for j in (0,1,2,3):
        r=.1/2**j
        W=[(r,2),(m.sqrt(2)*r,-1)]
        Z=[(s,-k) for s,k in W]
        lengths=[abs(2*pi*k*s) for s,k in W]+[m.asin(s) for s,k in W for _ in range(2)]
        widths=[.25,.25]+[.125]*4
        cost=K*sum(x*x/f for x,f in zip(lengths,widths))
        M=matrix(W,1)
        gap=dist(M,matrix(Z,1))/m.sqrt(2)
        raw=dist(matrix([(r,1)],1),matrix([(r,-1)],1))/m.sqrt(2)
        d['scale_'+str(j)]=[gap,raw,cost,gap/cost**2]
        if j==3:
            d['short_disk_sample']=max(dist(matrix(W,cm.exp(2j*pi*i/12)),
                                       matrix(Z,cm.exp(2j*pi*i/12))) for i in range(12))
        if j: continue
        d['max_speed']=max(peak*x/(16*f) for x,f in zip(lengths,widths))
        h=1e-5
        a,b=matrix(W,1+h),matrix(W,1-h)
        d['Q_error']=dist(a,b)/(2*h)
        d['unit_disk_sample']=max(dist(matrix(W,cm.exp(2j*pi*i/12)),
                                       matrix(Z,cm.exp(2j*pi*i/12))) for i in range(12))
        d['turn']=turn(M)
        # comparison on the forward piece; reverse the actual word for preparation
        rows=[]
        for n in (16,32):
            ref=[0.]*(n+1)
            back=[(s,-k) for s,k in W[::-1]]
            other=[(s,-k) for s,k in Z[::-1]]
            u=profile(ref,back,8*n)
            v=profile(ref,other,8*n)
            end=profile(u,W,8*n)
            end2=profile(v,Z,8*n)
            rows.append([u[0]-v[0],u[-1]-v[-1],max(map(abs,end+end2))])
        d['return_coarse'],d['return_fine']=rows
        U,V,H,B=1.,cost/16,4.,16.
        left,right=6.,28.
        tf=(H+B+U+V)/2
        t=24.
        d['window']=[tf,t-tf,t-U-B-left,right-(t-V),left+t-V-H]
    return d

replay_data = compute_data
