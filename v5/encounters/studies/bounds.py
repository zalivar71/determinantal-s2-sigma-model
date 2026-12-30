from itertools import product
from mpmath import iv

def proof():
    iv.dps=45
    a,l,q,d=map(iv.mpf,('.28','.44','.08','.00001'))
    m=(iv.pi-a/2)/3
    x=(iv.sin(m)*(1+2*iv.cos(l))-iv.sin(m+2*q))/(2*iv.sin(m-q))
    p=iv.atan2(iv.sqrt(1-x*x),x)
    ang=[a,m-l,m,m+l,m-q-p,m+2*q,m-q+p]
    if not (all(a<z<iv.pi/2 for z in ang[1:])): raise ValueError("numerical precondition")
    lam=[iv.sin(z)/(1+iv.cos(z)) for z in ang]
    v=[iv.cos(z) for z in ang]
    k=[1/iv.sin(z) for z in ang]
    Q={(i,j):2*iv.log(abs((lam[i]-lam[j])/(lam[i]+lam[j]))) for i in range(7) for j in range(i)}
    def weight(I):
        return sum(Q[i,j] for i in I for j in I if i>j)
    L=2048
    alpha=iv.mpf('.08')
    if not (alpha*(max(v[1:])-min(v[1:]))<v[0]-max(v[1:])): raise ValueError("numerical precondition")
    D=[0]*4+[L]*3
    cuts=[]
    for j,t in enumerate((-alpha*L,L//2,(1+alpha)*L)):
        M=list(range(1,1+j*3))
        intercept=-sum(Q[i,0] for i in M)/k[0]
        u=iv.mpf([-1,1])*d
        z=[k[i]*((v[0]-v[i])*(t-D[i])+intercept+u/k[0]) for i in range(7)]
        E=E1=0
        for bits in product((0,1),repeat=7):
            I=[i for i in range(7) if bits[i]]
            if I==M or I==[0]+M:
                continue
            term=iv.exp(weight(I)-weight(M)+sum(z[i] for i in I)-sum(z[i] for i in M))
            E+=term
            E1+=term*abs((sum(k[i] for i in I)-sum(k[i] for i in M))/k[0])
        if not (iv.sqrt(2)*E<1-iv.exp(-d) and iv.sqrt(2)*E1<iv.exp(-d)): raise ValueError("numerical precondition")
        cuts.append(intercept+u/k[0])
    diff=iv.mpf(4)/3*(cuts[0]-2*cuts[1]+cuts[2])
    lo,hi='0.10297','0.10302'
    if not (iv.mpf(lo)<diff<iv.mpf(hi)): raise ValueError("numerical precondition")
    return dict(L=L,lo=lo,hi=hi,interval=str(diff),dps=iv.dps)
