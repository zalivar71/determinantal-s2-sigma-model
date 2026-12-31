import math,json
from fractions import Fraction as Q
from pathlib import Path
p=Path(__file__).resolve().parents[1]

def encode(d):
    return json.dumps(d,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2)+'\n'

def compute_data():
    v,x,y,z=.24,-.31,.11,.5
    D=math.sqrt(1+x*x+y*y+z*z-v*v)
    projection=[(v+nu*x)**2/D for nu in (1,-1)]
    f,g,h,u=.9,.7,-.4,.15
    def moment(s,t,angle):
        c=2*f*f*g*g
        c1=2*f*f*g*h
        return s*u*u*(t*c*math.cos(2*angle)+c1*math.sin(2*angle))+u**4*g*g*(
            (h*h-g*g)/4*math.sin(4*angle)+t*g*h/2*math.cos(4*angle))
    angular=[moment(s,t,0) for s in (1,-1) for t in (1,-1)]
    mass=Q(16,15)*Q(3,5)
    delta=Q(16,105)*Q(1,20)
    shift=Q(1,7)
    return dict(projection=projection,angular=angular,contrast=2*f*f*g*g*u*u,
                rotated=moment(1,-1,.37),single=float(delta-shift*mass),
                pair=float(2*delta),slope=[-.5*(v+nu*x)**2 for nu in (1,-1)],
                translated=1.5)

replay_data = compute_data
