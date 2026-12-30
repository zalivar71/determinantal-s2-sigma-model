import itertools
import json
from collections import Counter
from pathlib import Path
from geometry import F,plus,prepare,view,read,sheets,BadView,BadData,multiply

def encode(d):
    return json.dumps(d,sort_keys=True,ensure_ascii=False,allow_nan=False,indent=2)+'\n'

def cycle(k):
    x,y,z=k
    return [k,(z,x,y),(y,z,x)]

points=[(-2,-1,0),(2,-1,0),(2,1,0),(-2,1,0)]
rect=[list(x) for x in zip(*(cycle(p) for p in points))]
near=cycle((1,3,101))
directions=near+[tuple(x*y for x,y in zip(p,r)) for p in itertools.permutations(range(1,5),3)
                 for r in itertools.product((-1,1),repeat=3)]

def one(g,k):
    event_sets=[]
    for method in (0,1):
        try:
            event_sets.append(view(g,k,method))
        except BadView as ex:
            event_sets.append(str(ex))
    if event_sets[0]!=event_sets[1]:
        raise AssertionError(('projection mismatch',k))
    e=event_sets[0]
    if isinstance(e,str):
        return dict(k=k,refused=e)
    result=read(e)
    x,y,t=sheets(e)
    mod=result['mod']
    if not ([x, y] == [result['pairs'][2], result['pairs'][1]]): raise ValueError("numerical condition in study 774")
    if not (result['value'] == (t % mod if mod else t)): raise ValueError("numerical condition in study 774")
    result['k']=k
    result['diagram']=[[[j,str(t),'ABC'[i],int(over),s] for j,t,i,over,s,key in row] for row in e]
    return result

def batch(curves,ks):
    g=prepare(curves)
    rows=[one(g,k) for k in ks]
    rejects=Counter(r['refused'] for r in rows if 'refused' in r)
    return dict(margins=list(map(str,g[-1])),rows=rows,rejects=dict(rejects))

def first(curves):
    g=prepare(curves)
    for k in near+directions[3:]:
        r=one(g,k)
        if 'refused' not in r:
            return r
    raise BadView('exhausted')

def reorders():
    out=[]
    for perm in itertools.permutations(range(3)):
        for mask in range(8):
            c=[rect[i][::-1] if mask>>j&1 else rect[i] for j,i in enumerate(perm)]
            out.append([perm,mask,first(c)['integer']])
    for i,j,k in itertools.product(range(4),repeat=3):
        c=[r[s:]+r[:s] for s,r in zip((i,j,k),rect)]
        out.append([[i,j,k],-1,first(c)['integer']])
    return out

def controls():
    nested='ABabA'+'ABab'[::-1].swapcase()+'a'
    val=(0,0,0)
    word=[]
    for c in nested:
        i=1 if c.isupper() else -1
        val=multiply(val,(i,0,0) if c.upper()=='A' else (0,i,0))
        if word and word[-1]==c.swapcase():
            word.pop()
        else:
            word.append(c)
    while len(word)>1 and word[0]==word[-1].swapcase():
        word=word[1:-1]
    saddles=[]
    for mask in range(4):
        # visits at 0,1,2,3 in order; diametrically opposite visits form a switch
        nxt=[(j+1+(2 if mask>>(j%2)&1 else 0))%4 for j in range(4)]
        todo=set(range(4))
        walks=[]
        while todo:
            k=min(todo)
            row=[]
            while k in todo:
                todo.remove(k)
                row.append(k)
                k=nxt[k]
            walks.append(row)
        saddles.append(dict(mask=mask,walks=walks,count=2+len(walks)))
    jets=[]
    for e in (F(1,100),F(1,200)):
        for v in (F(1,2),F(1,3)):
            # Finite F at origin has sphere metric factor 1/(1+e^2/4)
            r=1/(1+e**2/4)
            D=(1-r*r*v*v)*(1+r*r/4)
            jets.append(dict(e=str(e),v=str(v),time=str(e/v),end=str(e-4*e*v),
                             hessian=str(-F(3,4)**2),D=str(D),decimal=float(D)))
    return dict(word=nested,cyclic=''.join(word),triple=val,saddles=saddles,jets=jets)

def compute():
    far=[[plus(p,(8*i,0,0)) for p in l] for i,l in enumerate(rect)]
    mirror=[[(-x,y,z) for x,y,z in l] for l in rect]
    delta=[[plus(p,tuple(F(((j+4*i+1)*(v+2))%7-3,1000) for v in range(3)))
            for j,p in enumerate(l)] for i,l in enumerate(rect)]
    bad=[]
    for curves in ([rect[0],rect[0],rect[2]],[[rect[0][0]]+rect[0],rect[1],rect[2]]):
        try:
            prepare(curves)
        except BadData as err:
            bad.append(str(err))
        else:
            raise AssertionError('invalid input')
    hopf=[rect[0],[(0,0,-1),(0,2,-1),(0,2,1),(0,0,1)],far[2]]
    return dict(curves=rect,base=batch(rect,directions),far=batch(far,near),
                near_bad=batch(rect,cycle((0,0,1))+[(s,3,10**12) for s in (-1,1)]),
                changed=batch(delta,near),mirror=first(mirror),hopf=first(hopf),
                bad=bad,permutations=reorders(),controls=controls())
