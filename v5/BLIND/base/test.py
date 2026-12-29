"""Comparison only. Remove this file to generate the results without targets."""
import math
from pathlib import Path
import runpy

def require(test,label):
    if not test: raise ValueError(label)

def near(x,y,tol,label):
    require(math.isfinite(x) and abs(x-y)<=tol,(label,x,y,tol))

def verify(d):
    require(d['lower_bound']=='73/837','band fraction')
    for row in d['square'][-2:]:
        near(row['degree'],2,1e-10,'degree')
        near(row['shear'],.132438637,6e-10,'shear')
    for row in d['spectral'][-2:]:
        for k,v in dict(eta=.035785091265,M=.728407755232,
                        narrow=.0056242038571,wide=.196511313934).items():
            near(row[k],v,4e-10,k)
        near(row['residual'],0,1e-11,'complex residual')
    for row in d['transport'][-2:]:
        near(row['crossings'][0],.65866551436,3e-7,'out')
        near(row['crossings'][1],1.60853440343,3e-7,'in')
        near(row['turn_time'],1.18267975992,8e-7,'turn')
        near(row['rmax'],1.23828280084,1e-8,'radius')
        require(.20<row['sampled_foot_min']<row['sampled_foot_max']<.62,'feet')

if __name__=='__main__':
    data=runpy.run_path(str(Path(__file__).with_name('derive.py')))['run']()
    verify(data)
    for group,key in [('square','shear'),('spectral','wide'),('transport','rmax')]:
        last=data[group][-1]
        previous=last[key]
        last[key]=previous+1e-4
        try: verify(data)
        except ValueError: pass
        else: raise RuntimeError('tamper accepted')
        last[key]=previous
    print('PASS: 3 numerical routes, 3 refinement levels each, 3 rejected perturbations')
