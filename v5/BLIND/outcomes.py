"""Independent arithmetic for the four tests. Standard library only."""
import json, math, copy
from pathlib import Path
from math import sin, cos, tanh, cosh, acos, asin, sqrt, fsum, pi
def require(test,reason):
    if not test: raise ValueError(reason)
def close(a,b,tol=1.e-9):
    require(math.isfinite(a) and abs(a-b)<tol, (a,b,tol))
def quad(N):
    # Midpoints on a half line, reflection, and a uniform cycle average.
    k=a=.6
    c=sqrt(1-a*a)
    w=sqrt(1-k*k)
    dx=20/(N*k)
    def term(i):
        x=k*dx*(i+.5)
        h=1/cosh(x)
        def density(j):
            chi=2*pi*j/64
            f=2*h/w/(1+(k*h*cos(chi)/w)**2)
            return f*f*(h*h+(c*sin(chi)*tanh(x))**2)
        return fsum(density(j) for j in range(64))/64
    S=2*dx/a*fsum(map(term,range(N)))
    return -S*a*k**3/8
def local_identity():
    # Evaluate both sides before integration. No decay or Cauchy history is inferred.
    from itertools import product
    count=0
    for k,t,theta_t,theta_x,l,m in product((.07,.6,.92),(-1.3,-.4,.15,1.1),(-.6,.25),(-.3,.7),(.2,1.4,2.4),(-1.1,.5)):
        x,y,z=sin(l)*cos(m),sin(l)*sin(m),cos(l)
        w=sqrt(1-k*k)
        V=w*cos(t)-k*sin(t)*x
        U=w*sin(t)+k*cos(t)*x
        D=w*w+k*k*x*x
        A=-2*math.atan(k*x/w)
        xX=-z*U
        zX=x*U-theta_t*y+k*cos(t)*y*y
        VX=-theta_x*U-k*sin(t)*xX
        DX=2*k*k*x*xX
        g=theta_t**2+theta_x**2+sin(t)**2
        ge=(theta_t-2*k*w*y*V/D)**2+(theta_x-2*k*w*z*U/D)**2+sin(t-A)**2
        close(g-ge,-4*k*w*((zX*V+z*VX)*D-z*V*DX)/D**2,1.e-11)
        count+=1
    return count

def test_clock(d):
    require(len(d['limits'])==len(d['seeds'])==4,'four perturbations')
    result=[]
    for row,lim in zip(d['seeds'],d['limits'],strict=True):
        k=row['q']
        R=8*(row['high']-k)
        w=sqrt(1-k*k)
        b=acos(1-R/4)
        delta=w*R/4+k*sqrt(R/2)
        require(0<R<4 and lim['mode']==row['mode'] and row['e']==lim['eps'],'seed')
        for key,z in [('R',R),('b',b),('delta',delta),('margin',w-delta),('angle',min(2*asin(k),pi-2*asin(k))-b)]:
            close(lim[key],z,1.e-12)
        require(w>delta and lim['angle']>0,'unresolved turn')
        result.append([lim['mode'],lim['eps'],pi/(w+delta),pi/(w-delta)])
    return result
def test_transfer(d):
    coef=quad(256)
    close(coef,quad(128),2.e-8)
    close(coef,-.319657195,1.e-8)
    waves=d['waves']
    require([(r['n'],r['box']) for r in waves]==[(12,38),(18,38),(24,38),(24,44)],'discretizations')
    for w in waves:
        require([(a['turn'],a['q']) for a in w['records']]==[(i,q) for i in [1,2,3] for q in [0,.02,.1,.24]],'waves')
    for p,q in zip(waves,waves[1:]):
        err=max(abs(x[c]-y[c]) for x,y in zip(p['records'],q['records'],strict=True) for c in ('b','i','r'))
        require(err<7.e-6,'resolution')
    p=waves[2]['records']
    measured=(p[1]['b']-1)/(.02*2*pi/.48)**2
    close(measured,-.318247904145)
    close(p[9]['b'],.810148645013)
    close(p[7]['r'],.979464921546)
    close(p[7]['b'],-.0329141189043)
    for row in d['turns']: close(row['E']-.6*row['Q'],row['W'])
    require([x['n'] for x in d['turns']]==[12,20,32],'turn series')
    return [coef,measured,abs(measured/coef-1)]
def trap(y,t):
    require(len(t)==len(y) and min(b-a for a,b in zip(t,t[1:]))>0,'times')
    return fsum((b-a)*(u+v)/2 for a,b,u,v in zip(t,t[1:],y,y[1:]))
def mix(cols,sign):
    return [fsum(x*k for x,k in zip(xs,sign,strict=True)) for xs in zip(*cols,strict=True)]
def bound(x):
    return next((i for i,(D,a,f,j) in enumerate(zip(*(x[c] for c in ['D_min','theta_max_deg','f_nyq','dual_div_max']),strict=True))
                 if not (D>=.05 and a<45 and f<.01 and j==0)),len(x['t']))
def test_three(d):
    groups=d['groups']
    read=lambda s:groups['B3B_A25_'+s]
    runs=[read(s) for s in ('B_SIM_PPP','PAIR_13_14','PAIR_14_M17','PAIR_13_M17','SINGLE_13','SINGLE_14','SINGLE_M17','EMPTY_BG')]
    t=runs[0]['t']
    require(all(x['t']==t and bound(x)==len(t) for x in runs),'common time')
    require(all(x['fixed']['center_%s']==runs[0]['fixed']['center_%s'] for x in runs),'common cube')
    def unit(v):return [z/math.hypot(*v) for z in v]
    def dot(u,v):return fsum(a*b for a,b in zip(u,v,strict=True))
    s,v=d['axis']
    s=unit(s)
    e=unit([x-dot(s,v)*y for x,y in zip(v,s,strict=True)])
    close(dot(s,e),0)
    def calc(key):
        return mix([[dot(e,y) for y in x['fixed'][key]] for x in runs],[1,-1,-1,-1,1,1,1,-1])
    I=calc('P%s')
    out=calc('Phi_P%s_net')
    faces=mix([calc('face_P%s_'+f) for f in ('mx','px','my','py','mz','pz')],[1]*6)
    for a,b in zip(faces,out,strict=True):close(a,b,1.e-8)
    balances=[]
    for j in (0,-8):
        delta=I[-1]-I[j]
        phi=trap(out[j:],t[j:])
        balances.append([t[j],delta,phi,delta+phi])
    close(t[-1],36)
    for val,expected in zip(balances[0][1:],[-67.734,67.477,-.257],strict=True):close(val,expected,.00051)
    close(balances[1][-1],-2.32,.006)
    def changes(g):
        return [(round(g['t'][i],2),n) for i,n in enumerate(g['n_closed_loops'][:bound(g)]) if i==0 or n!=g['n_closed_loops'][i-1]]
    high=groups['B3A_B_SIM_PPP']
    close(high['t'][bound(high)],37.8)
    loops=[changes(high),changes(runs[0])]
    require(loops==[[(0,3),(15.3,1),(21.6,2),(29.7,1)],[(0,3),(14.4,1),(19.8,2),(22.5,1)]],'loop sequence')
    ratios=[]
    for mode,stop,value in [('A',18,2.36),('B',15.3,1.59)]:
        plus,minus=[groups['B3A_'+mode+'_SIM_PP'+s] for s in 'PM']
        require(plus['t']==minus['t'],'sign times')
        j=min(bound(plus),bound(minus))
        close(minus['t'][j],stop)
        ratio=minus['dw_peak'][j-1]/plus['dw_peak'][j-1]
        close(ratio,value,.005)
        ratios.append([plus['t'][j-1],ratio])
    return dict(balances=balances,loops=loops,ratios=ratios,t=t,signal=[x-I[0] for x in I],outward=[trap(out[:j+1],t[:j+1]) if j else 0 for j in range(len(t))])
def test_four(d):
    records=[]
    for angle in ('0','90'):
        runs=[d['pairs']['B36B_'+key+'_B'+angle] for key in ('RR','LL','RL','LR')]
        require(all(x['t']==runs[0]['t'] for x in runs),'joint times')
        n=sum(t<=d['cut']+1.e-8 for t in runs[0]['t'])
        t=runs[0]['t'][:n]
        close(t[-1],33.3)
        def contrast(k):return mix([x[k][:n] for x in runs],[.25,.25,-.25,-.25])
        H=mix([contrast('right'),contrast('left')],[.5,-.5])
        change=H[-1]-H[0]
        flux=trap(contrast('F_mid_Txx'),t)-trap(contrast('F_bnd_Txx'),t)
        records.append([angle,change,flux,change-flux])
    for row,target in zip(records,((1.05437242,1.05815065),(-.36817062,-.36572649)),strict=True):
        close(row[1],target[0],1.e-7)
        close(row[2],target[1],1.e-7)
    return records
def evaluate(d):
    for k,n,m in [('35a_rev1',53,42),('35b',27,20),('36a_rev1',56,53),('36b',25,25)]:
        f=d['campaigns'][k]['flags']
        require((len(f),sum(f.values()))==(n,m),k)
        if k=='35b':
            require(all(v for name,v in f.items() if name.startswith('B3B_A25_') and name in d['groups']),'lower rate')
    return dict(clock=test_clock(d),transfer=test_transfer(d),three=test_three(d),four=test_four(d))
def chart_data(d,out):
    records=d['waves'][2]['records']
    parts=[[[1,2,3]]+[[x[c] for x in records[j::4]] for c in ('b','r')] for j in range(4)]
    g=d['groups']
    high=g['B3A_B_SIM_PPP']
    low=g['B3B_A25_B_SIM_PPP']
    times=high['t'][:bound(high)]
    require(low['t']==times[:len(low['t'])],'times for plot')
    parts.append([times, high['n_closed_loops'][:len(times)],low['n_closed_loops']+[None]*(len(times)-len(low['t']))])
    y=out['three']
    parts.append([y['t'],y['signal'],[-x for x in y['outward']]])
    return parts

def self_test(d):
    def damage(key,x):
        if key=='turn':x['seeds'][0]['high']+=.1
        if key=='phase':x['waves'][2]['records'][7]['r']=0
        if key=='admission':x['campaigns']['35b']['flags']['B3B_A25_EMPTY_BG']=False
        if key=='face':x['groups']['B3B_A25_B_SIM_PPP']['fixed']['face_P%s_mx'][3][0]+=.2
        if key=='outer':x['pairs']['B36B_LL_B90']['F_bnd_Txx'][2]+=1
    for name in ('turn','phase','admission','face','outer'):
        tmp=copy.deepcopy(d)
        damage(name,tmp)
        try:evaluate(tmp)
        except ValueError:continue
        raise ValueError('accepted changed '+name)
    print('PASS | rejected altered turn, projection, admission, face and boundary')

def main():
    d=json.loads(Path(__file__).with_name('intervals.json').read_text())
    print('PASS | local defect identity',local_identity(),'pointwise samples')
    out=evaluate(d)
    for k,v in out.items():print('PASS |',k,str(v)[:320])
    return out
if __name__=='__main__':main()
