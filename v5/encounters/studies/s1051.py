from pathlib import Path
import math
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
I=np.eye(3)
X,Y,Z=I
pi=math.pi

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def norm(t):
    return float(np.linalg.norm(t))

def hat(d):
    x,y,z=d
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])

def inv(a):
    return [-u for u in a[::-1]]

def comm(a,b):
    return a+b+inv(a)+inv(b)

def primitive(d):
    e=np.cross(d,X)
    return [pi*e,2*pi*d,-pi*e,2*pi*d]

def pair(x,d):
    s=x/(8*pi)
    w=math.sqrt(1-s*s)*np.cross(X,d)
    return primitive(w+s*d)+inv(primitive(w-s*d))

def cell(x,y):
    return pair(x,Y)+pair(y,Z)

def full(a,t):
    f=I.copy()
    df=np.zeros_like(f)
    q=np.zeros(3)
    for u in a:
        r=norm(u)
        j=hat(u/r)
        g=I+math.sin(r*t)*j+(1-math.cos(r*t))*(j @ j)
        q+=f @ u
        df=(df+f @ hat(u)) @ g
        f=f @ g
    return f,df,q

def series(a,r):
    m=np.zeros((r+1,3,3))
    m[0]=I
    for u in a:
        j=hat(u)
        g=[I]
        for k in range(1,r+1):
            g.append(g[-1] @ j/k)
        for k in range(r,0,-1):
            for l in range(1,k+1):
                m[k]+=m[k-l] @ g[l]
    return m

def direct(a):
    # theta_s and theta_ss at the start integrated over each arc
    k=b=0.
    for _,y,z in a:
        b-=z*(k-y/2)
        k-=y
    return k,b

def compute_data():
    a,b,w=cell(1,0),cell(0,1),cell(0,0)
    data={}
    e0=e1=e2=eq=el=0.
    for m in (1,3,7):
        eps=1/m**2
        u=cell(eps*math.sqrt(2),eps*math.sqrt(3))
        v=cell(eps,2*eps)
        for c in (a,b,w,u,v):
            f,df,q=full(c,1.)
            e0=max(e0,norm(f-I))
            eq=max(eq,norm(q),norm(df-hat(q)),norm(df))
            el=max(el,abs(sum(map(norm,c))-24*pi))
        e1=max(e1,norm(series(u,1)[1]-eps*hat(math.sqrt(2)*Y+math.sqrt(3)*Z)))
        vals=[]
        for c in (comm(m*a,m*u),comm(m*a,m*w),comm(m*a,m*v),m*a+inv(m*a)+m*u+inv(m*u)):
            s=series(c,2)
            k,z=direct(c)
            e2=max(e2,norm(s[1]),abs(k),norm(s[2]-z*hat(X)))
            vals.append(float(z))
        data['block'+str(m)]=vals
    data['cells']=[e0,eq,el,e1,e2,max(norm(full(w,t)[0]-I) for t in (.21,.68,1.3))]
    c=comm(a,b)
    for r in range(2,6):
        s=series(c,r)
        expected=(X,Z,-X,-Z)[r-2]
        data['depth'+str(r)]=[norm(s[1:r]),norm(s[r]-hat(expected))]
        c=comm(c,a)
    import itertools
    err=0.
    readings=set()
    for perm in itertools.permutations((a,b,inv(a),inv(b))):
        word=sum(perm,[])
        k,z=direct(word)
        err=max(err,abs(k),abs(z-round(z)))
        readings.add(round(z))
    data['old']=[err,*sorted(readings)]
    L=4*7*24*pi
    h=(2-math.sqrt(3))/(16*L**3)
    eta=h*h*(2-math.sqrt(3))/32
    data['precision']=[h,eta,math.sqrt(2)*(L**2*h/2+2*eta/h),2*L**3*h+4*eta/h**2]
    return data

replay_data = compute_data
