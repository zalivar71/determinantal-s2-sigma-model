from pathlib import Path
import json
from mpmath import mp

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def fourier(word):
    # transpose of the path matrix, as frequencies in turns
    blocks={0:mp.eye(3)}
    for y,z in word:
        j=mp.matrix([[0,-z,y],[z,0,0],[-y,0,0]])
        proj=mp.eye(3)+j*j
        new={}
        for h,a in blocks.items():
            for r,b in ((0,proj),(1,(mp.eye(3)-proj+1j*j)/2),
                        (-1,(mp.eye(3)-proj-1j*j)/2)):
                new[h+r]=new.get(h+r,mp.zeros(3))+b*a
        blocks=new
    return blocks

def moment(blocks,k):
    return sum((1j*2*mp.pi*h)**k/mp.factorial(k)*b for h,b in blocks.items()).apply(mp.re)

def columns(word,n):
    result={}
    for m in range(4):
        blocks=fourier(word*m)
        S,T=mp.zeros(3),mp.zeros(3)
        for k in range(1,n+1):
            d=moment(blocks,k-1)
            S=S+d
            T=T+S
            for axis in ([1,2] if k%2 else [0]):
                result.setdefault((k,axis),[]).extend(list(S[:,axis])+list(T[:,axis])+[-d[1,axis],d[2,axis]])
    return result

def pivots(cols):
    A=mp.matrix(cols).T
    ids=list(range(A.cols))
    rank=0
    for i in range(A.rows):
        v,r,c=max((abs(A[u,t]),u,t) for u in range(i,A.rows) for t in range(i,A.cols))
        if v<mp.mpf('1e-78'):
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
    y=[mp.mpf(0)]*32
    for k,i,v in jet[:n]:
        for a,w in enumerate(D[k,i]):
            y[a]+=w*v
    return y

def advance(rows,word,L):
    # local frame e1, w cross e1, w for each arc
    poly=[(-1j*L)**r/mp.factorial(r) for r in range(len(rows))]
    for y,z in word:
        c=[mp.mpc(a,z*b-y*d) for a,b,d in rows]
        out=[]
        for i,(a,b,d) in enumerate(rows):
            w=sum(poly[r]*f for r,f in enumerate(c[i:]))
            p=y*b+z*d
            out.append([w.real,z*w.imag+y*p,-y*w.imag+z*p])
        rows=out
    return rows

def read(y):
    return ([sum(row[i] for row in y) for i in range(3)]
            +[sum(m*row[i] for m,row in enumerate(y,1)) for i in range(3)]
            +[-y[0][1],y[0][2]])

def gap(a,b):
    return max(abs(x-y) for r,s in zip(a,b) for x,y in zip(r,s))

def compute_data():
    mp.dps=135
    r=mp.sqrt(3)/2
    word=[(0,1),(r,-.5),(-r,-.5)]
    blank=[v for y,z in word for v in [(y,z),(-y,-z)]]
    data={}
    for j in (1,2,3):
        F=fourier(word*j)
        w=mp.matrix([0,-r,-.5])
        data['stage_'+str(j)]=[float(mp.norm(moment(F,1))),float(moment(F,2)[1,2]),
            float(mp.norm(F[3*j])),float(mp.norm(F[3*j-1].T*w))]
    n=94
    D=columns(word,n)
    data['ranks']=[len(pivots(list(D.values())[:60]))]+[
        len(pivots(list(columns(w,40).values()))) for w in (word[:1],[])]
    paths=[jets(mp.mpf(j)/2,u,n) for j in range(-9,10) for u in (1,2)]
    cols=[combine(D,path,n) for path in paths]
    ids=pivots(cols)
    data['angle_rank']=len(ids)
    A=mp.matrix([cols[i] for i in ids]).T
    data['condition']=float(mp.mnorm(A,mp.inf)*mp.mnorm(A**-1,mp.inf))
    target=sum(([0]*6+[a,b] for a,b in [(1,0),(2,-1),(2,-1),(3,0)]),[])
    coef=mp.lu_solve(A,mp.matrix(target))
    data['max_coefficient']=float(max(abs(x) for x in coef))
    short=mp.matrix([combine(D,paths[i],76) for i in ids]).T*coef
    data['cutoff_error']=float(max(abs(a-b) for a,b in zip(short,target)))
    y=[[mp.mpf(0) for _ in range(3)] for _ in range(n)]
    for i,c in zip(ids,coef):
        for k,r,w in paths[i]:
            y[k-1][r]+=c*w
    data['blank_error']=float(gap(y,advance(y,blank,mp.pi)))
    marks=[]
    residual=[]
    slope=[]
    for i in range(4):
        out=read(y)
        marks+=list(map(float,out[-2:]))
        residual.append(float(max(map(abs,out[:6]))))
        if i in (1,2):
            slope.append([y[1][0],y[2][1],-y[3][0]])
        if i<3:
            y=advance(y,word,2*mp.pi)
    data['readings']=marks
    data['closure']=residual
    data['slopes']=[float(u[0]) for u in slope]
    data['jet_diff']=[float(b-a) for a,b in zip(*slope)]
    return data

replay_data = compute_data
