import json
import math
from pathlib import Path

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, ensure_ascii=False, sort_keys=True, allow_nan=False, indent=2)+'\n'


def compute_data():
    a,b=.6,.8
    alpha=.45
    ray=[2*math.pi, (math.cos(alpha)-1)*.7]
    odd=[1-math.sqrt((1+g*g)*(a*a+b*b/(1+l*l)))
         for g,l in ((.8,.25),(0.,.75))]
    even=[b*b-math.sqrt(b*b*1.16*1.49+a*a*1.49)]
    Y,Yp,c,k,z=1.2,.25,1.3,1.1,.3
    turn=[]
    for v in (-.2,.2):
        fp=c-k*(z+v)**2/2
        fm=c-k*(z-v)**2/2
        turn.extend((-4*Y**2*k*k*z*v,Yp**2*fp*fm/b))
    wall=[-.5*(2*c*Yp)**2]
    # constant trace and zero flux through the plane, expanding disk
    edge=[-a*alpha*2*math.pi*1.4*.3]
    return dict(ray=ray,odd=odd,even=even,turn=turn,wall=wall,edge=edge)

replay_data = compute_data
