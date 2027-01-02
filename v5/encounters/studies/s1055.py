from pathlib import Path
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
P=1009
I=np.eye(3,dtype=np.int64)
A,B,C=I
O=0*I
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def inv(v):
    return pow(int(v),-1,P)

def rank(rows):
    basis={}
    for v in rows:
        v=v%P
        for i in range(len(v)):
            if v[i]:
                if i not in basis:
                    basis[i]=v*inv(v[i])%P
                    break
                v=(v-v[i]*basis[i])%P
        if len(basis)==len(v):
            break
    return len(basis)

def rev(w):
    return [-k for k in w[::-1]]

def word(r):
    w=[2]
    for j in range(r):
        w=[1]+w+[-1]+rev(w)
    w0=w[:]
    z=[]
    for i in w:
        if z and z[-1]==-i:
            z.pop()
        else:
            z.append(i)
    while z and z[-1]==-z[0]:
        z=z[1:-1]
    return w0,z

def axes(w,rot=False):
    y,z=B,C
    if rot:
        y,z=(3*B+4*C)*inv(5)%P,(-4*B+3*C)*inv(5)%P
    return [(y if abs(k)==1 else z)*(1 if k>0 else -1)%P for k in w]

def hat(u):
    x,y,z=u
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0]],dtype=np.int64)%P

def series(path,n):
    m=[I]+[O]*n
    for u in path:
        h=hat(u)
        exp=[I]
        for j in range(1,n+1):
            exp.append((exp[-1] @ h)*inv(j)%P)
        for j in range(n,0,-1):
            m[j]=(m[j]+sum(m[j-k] @ exp[k] for k in range(1,j+1)))%P
    return m

def frame(path,z):
    c=(1-z*z)*inv(1+z*z)%P
    s=2*z*inv(1+z*z)%P
    f=I
    for u in path:
        h=hat(u)
        f=f @ ((I+s*h+(1-c)*(h @ h%P))%P)%P
    return f

def cols(r,t,extra):
    a=1-t*t
    rows=[]
    for j,v in enumerate(I):
        k=1 if j else 2
        rows.extend([v*(t**k*a%P),v*(t**k*(k*a+2*t*t)%P)])
    for k in range(1,r+1):
        for v in ([B,C] if k%2 else [A]):
            rows.append(v*(t**k*a*a%P))
    if extra:
        for k in range(r+1):
            for v in ([B,C] if k%2 else [A]):
                rows.append(v*(pow(inv(t),k,P)*a*a%P))
    return np.array(rows).T*t**r%P

def tested_rank(r,w,d):
    frames=[]
    for z in range(11):
        u,v=frame(w,z),frame(d,z)
        frames.append((I,u,v,u @ v%P))
    def rows():
        for t in range(2,2*r+7):
            y=cols(r,t,True)
            for _,u,v,a in frames:
                # The free polynomial removed from the first stage has the same
                # basis as nonpositive powers in the other three blocks.
                yield from np.hstack((y,u @ y,v @ y,a @ y))%P
    return [rank(np.hstack(g) for f in frames for g in zip(*f)),rank(rows())]

def split(path,r):
    n=2*r+5
    l={j:(j*A if j%2==0 else j*B+(j+1)*C)%P for j in range(1,n+1)}
    # Differential system along b: negative powers of t, constant twist
    # and positive powers of F^{-1} delta G carried separately.
    state=np.zeros((n+r+1,3),dtype=np.int64)
    for k,v in l.items():
        state[n-k]=v
    for u in path:
        h=hat(u)
        term=state.copy()
        for order in range(1,n+r+1):
            nxt=np.zeros_like(term)
            nxt[1:]=(-term[:-1] @ h.T)*inv(order)%P
            nxt[n+1]=(-nxt[n+1])%P
            state=(state+nxt)%P
            term=nxt
    # Product followed by splitting at zero, no intermediate split
    f=series(path,n+r)
    parts=[]
    for j in range(-n,r+1):
        val=sum(f[j+k].T @ l[k] for k in l if j+k>=0)%P
        parts.append((-val if j>0 else val)%P)
    return [int(np.count_nonzero(state!=np.array(parts))),
            int(np.count_nonzero(state[n])),int(np.count_nonzero(state[n+1:]))]

def compute_data():
    out={}
    for r in (2,3):
        start,w=word(r)
        neutral=[j for j in w if j>0]
        neutral=neutral+rev(neutral)
        u,v,b=axes(w),axes(w,True),axes(neutral)
        m=series(u,r+1)
        out['word'+str(r)]=[len(w),int(sorted(w)==sorted(neutral)),
            int(all(np.array_equal(x,O) for x in m[1:-1])),
            int(np.array_equal(m[-1],series(axes(start),r+1)[-1]) and np.any(m[-1])),
            int(all(np.array_equal(x,O) for x in series(b,r+3)[1:]))]
        out['rank'+str(r)]=tested_rank(r,u,v)+tested_rank(r,b,v)
        out['split'+str(r)]=split(u+v,r)+split(b,r)
    # Matrices through degree 4 with nonzero hidden terms (formal controls).
    axis=np.array([[0,0,0],[0,0,-1],[0,1,0]])
    def readings(tau):
        def jet(b,h):
            return [I,O,b*axis,h*np.array([[0,0,1],[0,0,0],[-1,0,0]]),b*b*(axis @ axis)//2]
        prefix=[I,O,O,O,O]
        output=[]
        # use 2*tau so that the fourth coefficient is integral
        for g in [jet(0,7),jet(0,-7),jet(0,9),jet(0,0),jet(2*tau,-5)]:
            prefix=[sum(prefix[k] @ g[j-k] for k in range(j+1)) for j in range(5)]
            output.append(int(prefix[2][2,1]//2))
        return output
    out['trial']=readings(1)+readings(0)+readings(-1)
    # Units bound width + work of each initial pulse, length unit chosen last.
    row_max=1
    column_max=1
    gap=2*row_max
    span=5*column_max+4*gap
    delay=span+1
    out['order']=[gap-row_max,delay-span]
    return out

replay_data = compute_data
