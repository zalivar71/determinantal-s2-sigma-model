from pathlib import Path
import math,json
p=Path(__file__).resolve().parents[1]
b=.8
zero=(0,0,0)
ez=(0,0,1)


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def add(x,y):
    return tuple(i+j for i,j in zip(x,y))


def mul(x,r):
    return tuple(i*r for i in x)


def cross(x,y):
    i,j,k=x
    l,r,s=y
    return (j*s-k*r,k*l-i*s,i*r-j*l)


def n(j,t=0):
    a=j*math.pi/2+t
    return (math.cos(a),math.sin(a),0)


def geom(sign):
    v,w=zero,zero
    for i in range(4):
        x=add(mul(n(i),2),ez)
        for j in range(4):
            for m in (-1,0,1):
                y=n(j,m*math.pi/6)
                h=add(x,mul(y,-dot(y,x)))
                g=mul(h,-(sign*m if m else 1)/dot(h,h)**2.5)
                v=add(v,g)
                w=add(w,cross(x,g))
    return [*v,*w,dot(v,w)/math.sqrt(dot(v,v))]


def moment(mirror,shift=zero,boost=zero):
    flow,total,center=zero,zero,zero
    data=[]
    for i in range(4):
        r=mul(n(i),2)
        x=add(r,shift)
        v=add(add(mul(cross(ez,r),mirror*.5),ez),boost)
        total=add(total,cross(x,v))
        flow=add(flow,v)
        center=add(center,mul(x,.25))
        data.append((x,v))
    pair=zero
    for x,v in data:
        for y,w in data:
            pair=add(pair,mul(cross(add(x,mul(y,-1)),add(v,mul(w,-1))),1/8))
    central=add(total,mul(cross(center,flow),-1))
    width=[sum((x[i]-center[i])*(x[j]-center[j]) for x,_ in data)/4
           for i in range(3) for j in range(i,3)]
    return [dot(total,flow)/math.sqrt(dot(flow,flow))/b**2,*pair,*central,*width]


def single():
    E=0
    P,M=zero,zero
    for j in range(4):
        pos=mul(n(j),2)
        v=add(mul(ez,.25),mul(cross(ez,pos),-.125))
        imp=mul(v,3*1.5**2)
        E+=1.5**2*(5+dot(imp,v)/1.5**2/2)
        P=add(P,imp)
        M=add(M,cross(pos,imp))
    return [E,*P,*M]


def compute_data():
    return dict(positive=geom(1),negative=geom(-1),absent=geom(0),
                drift=moment(1),mirror=moment(-1),shift=moment(1,(3,-2,7)),
                added=moment(1,(3,-2,7),(1,2,-1)),single=single())

replay_data = compute_data
