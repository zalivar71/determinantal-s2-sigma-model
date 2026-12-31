from pathlib import Path
import json
from mpmath import mp

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

W=(3,2,-3,-2)
BLANK=(3,-3,2,-2)
def inverse(word):
    return tuple(-i for i in word[::-1])

def fourier(word):
    # D = F transpose. Exact dyadic Fourier matrices for rotations about axes.
    blocks={0:mp.eye(3)}
    for axis in word:
        u=abs(axis)-1
        v,w=(u+1)%3,(u+2)%3
        j=mp.zeros(3)
        j[w,v]=mp.sign(axis)
        j[v,w]=-j[w,v]
        proj=mp.zeros(3)
        proj[u,u]=1
        new={}
        for h,a in blocks.items():
            for r,b in ((0,proj),(1,(mp.eye(3)-proj+1j*j)/2),
                        (-1,(mp.eye(3)-proj-1j*j)/2)):
                new[h+r]=new.get(h+r,mp.zeros(3))+b*a
        blocks=new
    return blocks

def columns(word,n):
    # rows K, Q, r_e, r_h on input, then the same on output
    blocks=fourier(word)
    S=mp.zeros(3)
    T=mp.zeros(3)
    result={}
    for k in range(1,n+1):
        a=sum((1j*2*mp.pi*h)**(k-1)/mp.factorial(k-1)*b for h,b in blocks.items())
        d=a.apply(mp.re)
        S=S+d
        T=T+S
        for axis in ([1,2] if k%2 else [0]):
            v=[int(i==axis) for i in range(3)]
            result[k,axis]=(v+[k*x for x in v]+[-v[1]*int(k==1),v[2]*int(k==1)]
                +list(S[:,axis])+list(T[:,axis])+[-d[1,axis],d[2,axis]])
    return result

def pivots(cols):
    A=mp.matrix(cols).T
    ids=list(range(A.cols))
    rank=0
    for i in range(A.rows):
        v,r,c=max((abs(A[u,t]),u,t) for u in range(i,A.rows) for t in range(i,A.cols))
        if v<mp.mpf('1e-38'):
            break
        ids[i],ids[c]=ids[c],ids[i]
        A[i,:],A[r,:]=A[r,:],A[i,:]
        A[:,i],A[:,c]=A[:,c],A[:,i]
        for u in range(i+1,A.rows):
            x=A[u,i]/A[i,i]
            for t in range(i,A.cols):
                A[u,t]-=x*A[i,t]
        rank+=1
    return ids[:rank]

def jets(t,u,n):
    # d/d angle of a pair of fixed-length arcs b in the transported frame
    b=mp.mpf(1)/5
    i=3-u
    sign=1
    out=[]
    for k in range(1,n+1):
        out.append((k,i,sign*((t+b)**k-t**k)/mp.factorial(k)))
        sign*=1 if (i-u)%3==1 else -1
        i=3-i-u
    return out

def combine(D,jet,n):
    y=[mp.mpf(0)]*16
    for k,i,v in jet[:n]:
        for a,w in enumerate(D[k,i]):
            y[a]+=w*v
    return y

def advance(y,word,length):
    # Independent triangular system on l_k, directly integrating each circle
    for axis in word:
        i=abs(axis)-1
        j,k=(i+1)%3,(i+2)%3
        z=[mp.mpc(row[j],row[k]) for row in y]
        poly=[(-1j*length*mp.sign(axis))**r/mp.factorial(r) for r in range(len(y))]
        y=[row[:] for row in y]
        for m,row in enumerate(y):
            value=sum(poly[r]*f for r,f in enumerate(z[m:]))
            row[j],row[k]=value.real,value.imag
    return y

def read(y):
    return ([sum(row[i] for row in y) for i in range(3)]
            +[sum(m*row[i] for m,row in enumerate(y,1)) for i in range(3)]
            +[-y[0][1],y[0][2]])

def gap(a,b):
    return max(abs(x-y) for r,s in zip(a,b) for x,y in zip(r,s))

def compute_data():
    mp.dps=70
    n=56
    D=columns(W,n)
    data={'ranks':[len(pivots(list(columns(w,22).values()))) for w in (W,BLANK,(3,))]}
    paths=[jets(mp.mpf(j)/5,u,n) for j in range(11) for u in (1,2)]
    cols=[combine(D,path,n) for path in paths]
    ids=pivots(cols)
    data['angle_rank']=len(ids)
    A=mp.matrix([cols[i] for i in ids]).T
    data['condition']=float(mp.mnorm(A,mp.inf)*mp.mnorm(A**-1,mp.inf))
    alt=[jets(mp.mpf(j)*2/5,u,n) for j in range(-5,6) for u in (1,2)]
    ac=[combine(D,path,n) for path in alt]
    ip=pivots(ac)
    data['second_rank']=len(ip)
    mat=mp.matrix([ac[i] for i in ip]).T
    data['second_condition']=float(mp.mnorm(mat,mp.inf)*mp.mnorm(mat**-1,mp.inf))
    target=[0]*6+[1,0]+[0]*6+[2,-1]
    coef=mp.lu_solve(A,mp.matrix(target))
    data['max_coefficient']=float(max(abs(x) for x in coef))
    short=mp.matrix([combine(D,paths[i],40) for i in ids]).T*coef
    data['cutoff_error']=float(max(abs(a-b) for a,b in zip(short,target)))
    y=[[mp.mpf(0) for _ in range(3)] for _ in range(n)]
    for i,c in zip(ids,coef):
        for k,r,w in paths[i]:
            y[k-1][r]+=c*w
    L=2*mp.pi
    w=advance(y,W,L)
    data['before']=list(map(float,read(y)))
    data['after']=list(map(float,read(w)))
    data['blank_error']=float(gap(y,advance(y,BLANK,L)))
    data['reverse_error']=float(gap(y,advance(w,inverse(W),L)))
    # Probe along e, then exact retracing
    step=mp.mpf('0.01')
    mid=advance(w,(3,),step)
    tiny=mp.mpf('1e-14')
    data['initial_slope']=float((read(advance(w,(3,),tiny))[0]-read(w)[0])/tiny)
    data['partial_K']=float(read(mid)[0])
    data['probe_return_error']=float(gap(w,advance(mid,(-3,),step)))
    return data

replay_data = compute_data
