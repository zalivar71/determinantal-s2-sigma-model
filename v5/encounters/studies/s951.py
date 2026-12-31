from pathlib import Path
import math
import json

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def inv(word):
    return tuple(-a for a in word[::-1])

def reflect(word):
    return tuple(-a if abs(a)==2 else a for a in word)

def response(word,degree,second=False):
    # y = 2*pi*delta*x. Track theta_k(r) and exp(i theta)_k(r)
    # as polynomials in the fraction r along each successive circle.
    state=[0.0]*(degree+1)
    for a in word:
        s=1 if a>0 else -1
        u,v=(s,0) if abs(a)==1 else (0,s)
        if second:
            u,v=v,-u
        t=[[0.0]]
        w=[[1+0j]]
        for k in range(1,degree+1):
            t.append([state[k]]+[(v*z.real-u*z.imag)/(k*(i+1))
                                  for i,z in enumerate(w[-1])])
            state[k]=math.fsum(t[k])
            if k==degree:
                break
            c=[0j]*(k+1)
            for l in range(1,k+1):
                for i,b in enumerate(t[l]):
                    for j,z in enumerate(w[k-l]):
                        c[i+j]+=1j*l*b*z/k
            w.append(c)
    return state[1:]

def compute_data():
    d={}
    word=(2,)
    for j in range(2,6):
        half=word+inv(word)+(1,-1)
        word=word+(1,)+inv(word)+(-1,)
        mirror=reflect(word)
        tag=str(j)+'_'
        d[tag+'count']=len(word)
        d[tag+'along_e']=response(word,j)
        d[tag+'along_h']=response(word,j,True)
        d[tag+'inverse_gap']=max(map(abs,response(half,j+1)))
        d[tag+'mirror']=response(mirror,j)
        d[tag+'repeated']=response(word*3,j)[-1]
        d[tag+'pair']=response(word+mirror,j+1)
        if j==2:
            d['pair_h']=response(word+mirror,3,True)
        # 6-node quadrature for 1/4 int int (x^j-y^j)^2 on the square.
        nodes=[((1+s*x)/2,w/2) for s in (-1,1) for x,w in (
            (0.2386191860831969,0.4679139345726910),
            (0.6612093864662645,0.3607615730481386),
            (0.9324695142031520,0.1713244923791704))]
        d[tag+'chord']=math.fsum(u*v*(x**j-y**j)**2/4
                                  for x,u in nodes for y,v in nodes)
    return d

replay_data = compute_data
