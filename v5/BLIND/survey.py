"""Selected checks from sampled fields and records. Run here with python3 -IBS -O survey.py."""
import math,json
from pathlib import Path
from statistics import linear_regression

root=Path(__file__).resolve().parent
def need(test,what):
    if not test:raise ValueError(what)
def slope(rows,key):
    return linear_regression([x['t'] for x in rows],[key(x) for x in rows]).slope
def slices(data,control):
    from statistics import median
    need(data['source_sha256']=='b88d24a8fe98f8a2c3bad92b4fd099083b6b993a1e5e645e8d8919acf184f25d','slice source')
    def width(ray,h):
        j=ray.index(max(ray))
        need(max(ray[0],ray[-1])<h<ray[j],'unbracketed ray')
        l=max(q for q in range(j) if ray[q]<h)
        r=min(q for q in range(j+1,len(ray)) if ray[q]<h)
        return r-l-(h-ray[r])/(ray[r-1]-ray[r])-(h-ray[l])/(ray[l+1]-ray[l])
    out={};bridges=0
    for name,q in data['cuts'].items():
        cuts=list(zip(q['time'],q['row'],q['column'],q['work'],strict=True))
        if name.startswith('S340B'):
            series=control['releases'][name]['values']
            need(max(series['frac_resolved_sections'][:51])==0 and len(cuts)==26,'resolution')
            for _,_,_,line in cuts:
                m=len(line)//2
                i=line.index(max(line[:m]))
                j=line.index(max(line[m:]),m)
                bridges+=min(line[i:j+1])>=max(line)*.5
        for threshold in (.75,.77,.85):
            widths=[]
            for t,row,col,_ in cuts:
                need(t<=q['limit']+1e-10,'late plane')
                m=len(row)//2
                rays=[list(map(abs,half)) for x in (row,col) for half in (x[m:],x[m::-1])]
                widths.append(q['h']*median(width(z,threshold) for z in rays))
            out[name,threshold]=widths
    need(bridges==130,'diameter continuity')
    for threshold in (.75,.77,.85):
        left,ref,right=[out['S340B_'+k,threshold] for k in ('TH_MINUS10','REF_P451','TH_PLUS10')]
        need(left[0]<ref[0]<right[0] and left[-1]>ref[-1]>right[-1],'width crossings')
    vals=[round(x,4) for name in ('TH_MINUS10','REF_P451','TH_PLUS10') for x in out['S340B_'+name,.77][::25]]
    need(vals==[4.6014,5.1378,5.1225,4.9705,5.627,4.8085],vals)
    print('PASS | 130 diameter checks, four rays at three levels, width endpoints at 0.77',vals)
    return out


def identities():
    import cmath,itertools
    cases=0
    for a in (.01,.25,.6,.91):
        c=math.sqrt(1-a*a)
        B=a/(2*c)
        for k in (.02,B,.31,2.1):
            for f in (-k,-k+B*B/k):
                T=lambda e:cmath.exp(1j*f*e)
                need(abs(T(.3)*T(.8)-T(1.1))<2e-13,'phase composition')
        for n in (0.,.1,.6,.99):
            need(math.sqrt(c*c+a*a*n*n)-c+1e-14>=(1-c)*n*n,'cost chord')
            for v,p,q in itertools.product((.2*c,.8*c),(-2.,-.3,0.,.4,1.8),(.2,-.4)):
                t=math.sqrt(1-n*n)
                z1,z2=t*p,q/t
                x,y=a*t-v*z1,-v*z2
                det=(1+z1*z1-x*x)*(1+z2*z2-y*y)-(z1*z2-x*y)**2
                calc=(c*c-v*v+a*a*n*n)*q*q/(1-n*n)+a*a*n*n-2*a*v*n*n*p+(1-v*v/c**2-(1-v*v)*n*n)*p*p
                need(abs(det-(c+a*v*p/c)**2-calc)<1e-11,'height identity')
                cases+=1
    for p,x,y,z in itertools.product((-.6,.1,.7),repeat=4):
        R=math.sqrt(1+x*x+y*y+z*z-p*p)
        left=(1+x*x+y*y+z*z+p*z)/R-1
        right=(x*x+y*y+(z+p)**2+(R-1)**2)/(2*R)
        need(abs(left-right)<1e-13 and left>=-1e-13,'directional deficit')
    print('PASS |',cases,'height determinants, cost chord, linear transmission and directional deficit samples')


def verify(d):
    identities()
    slices(json.loads((root/"cuts.json").read_text()),d["control"])
    records=d['records']
    counts=[(len(k['flags']),sum(k['flags'].values())) for k in records.values()]
    need(counts==[(13,10),(11,8),(8,2),(6,3),(12,11),(9,5),(9,7),(14,14)],'run inventory')
    def s(n,key,ok=True):
        t=d['series'][str(n)][key]
        need(records[str(n)]['flags'][key] is ok,key)
        need(all(len(x)==len(t['t']) and all(map(math.isfinite,x)) for x in t.values()),key)
        return t
    raw=d['coarse']
    z=raw['series']
    need(raw['n_clamped']==0 and not raw['aborted_blowup'] and raw['L_vec']==[54,54,81],'grid')
    need(len(z)==41 and all(abs(x['t']-.9*k)<1e-8 for k,x in enumerate(z)),'sample times')
    need(all(not x['oriented'] and x['n_pierced']==0 for x in z[:8]),'initial empty samples')
    for x in z[8:]:
        c,=x['oriented']
        need(c['edges']==x['n_pierced']>0 and c['wrap']==[0]*3 and c['area_xy']<0,'loop signature')
    limit=min(x['min_modulus']*math.sin(x['phase_margin']/2) for x in z)
    need(.00015526<limit<.00015528,'projection margin')
    need(min(x['D_min'] for x in z)>.708 and max(x['theta_max_deg'] for x in z)<22,'admission')
    def dual(x):return x['oriented'][0]['z']
    dc=slope(z[8:],dual)
    need(abs(dc-d['reported']['base']['dual_speed'])<1e-10,'oriented slope')
    vals=[]
    for label,key in [('base','B1_BIRTH_BASE_H045_L54'),('fine','B1_BIRTH_FINE_H0375_L54'),('wide','B1_BIRTH_WIDE_H045_L675')]:
        t=s(26,key)
        start=next(k for k,u in enumerate(t['n_pierced']) if u>0)
        need(start==8 and abs(t['t'][8]-7.2)<1e-8,'first detection')
        center=linear_regression(t['t'][8:],t['z_cm'][8:]).slope
        vals.append((t['r_star'][-1],center))
        if label!='wide':
            reported=d['reported'][label]
            need(abs(reported['core_speed']-center)<1e-8 and abs(reported['final_r']-t['r_star'][-1])<1e-8,label)
    need(abs(slope(z[8:],lambda x:x['z_cm'])-vals[0][1])<1e-9,'centre fit')
    pct=lambda x,y:100*(y/x-1)
    results=[pct(vals[0][0],vals[k][0]) for k in [1,2]]+[pct(vals[0][1],vals[1][1]),pct(dc,d['reported']['fine']['dual_speed'])]
    need([round(x,3) for x in results]==[.325,3.881,-.004,-.305],results)
    tandem=s(26,'B1_WAKE_TANDEM_PAIR')
    entry=lambda k,t:tandem[k][min(range(len(tandem['t'])),key=lambda i:abs(tandem['t'][i]-t))]
    need(4.725<entry('sub_dw_back_pct',15.84)<4.726 and entry('sub_dw_front_pct',15.84)<.00252,'residual')
    rr=[]
    for key in ['BASE','FINE_H','WIDE_L']:
        t=s(27,'B1_LIVE_BIRTH_'+key)
        need(t['t'][-1]==54 and t['n_closed_loops'][-1]==1,key)
        rr.append(round(t['r_star'][-1],3))
    need(rr==[6.49,6.516,6.554],rr)
    sizes=[]
    for key in ('Q02_NEAR_THRESH_LOW','Q01_BASE_REF','Q03_MID_AMP','Q04_HIGH_AMP_15X'):
        t=s(30,key)
        need(t['n_closed_loops'][-1]==1 and abs(t['t'][-1]-48.6)<1e-6,key)
        sizes.append(round(t['r_star'][-1],4))
    need(sizes==[4.5764,6.1546,7.9901,9.3551],sizes)
    hit=s(31,'B2_LIVE_DOUBLE_HEAL_CALIB')
    ref=s(31,'B2_LIVE_UNDAMAGED_LZ108')
    for q in (hit,ref):
        need(q['t'][-1]==67.5 and q['n_closed_loops'][-1]==1,'last observation')
    changes=[round(pct(ref[k][-1],hit[k][-1]),1) for k in ('r_star','core_fwhm')]
    need(changes==[7.1,-15.8],changes)
    pair=s(32,'B1_H2_LONGLIFE_RX180_160')
    need(abs(pair['H_hopf'][-1]-2)<.001 and pair['R_12'][-1]-pair['R_12'][0]>9,'two centres')
    s(32,'B3_H2_LONGLIFE_RX180_128_CONV',False)
    t=s(33,'B1_KEEP_LATERAL_BREACH_HIT')
    need(t['n_closed_loops'][:2]==[129,1] and len(t['t'])==46,'event')
    counts=[]
    for k in ('4p1','4p5','4p9'):
        ok=t['keep_cert_'+k]
        deg=t['keep_deg_'+k]
        upper=t['keep_N3_max_'+k]
        need(sum(ok)==45 and not ok[0] and all(x==1 for x in deg[1:]),k)
        counts.append(sum(a and b<.77 for a,b in zip(ok,upper)))
    need(counts==[17,24,27],counts)
    need(math.lcm(2,3,5)==30 and abs((1-.77)/2-.115)<1e-14,'normalizations')
    print('PASS | 41 base observations, oriented slope',dc,'minimum projected margin',limit)
    print('Changes in percent | radius, wider box, centre, contour (fine contour supplied)',results)
    print('Radii at 54',rr,'at 48.6',sizes,'at 67.5 changes in percent',changes)
    print('PASS | fixed cap sufficient samples',counts,'of 46. No interpolation between times.')
    control=d['control']
    need(not control['gate'] and control['probe_count']==0 and control['status']=='STOPPED_NO_RESOLVED_FREQ_IN_34_0B','probe gate')
    for grid,expected in zip(('grid1_coarse','grid2_fine'),([7.3201,8.3497],[7.3311,8.3431])):
        x=control['grids'][grid]
        need([round(x[k]['W_init_post']-x['REF']['W_init_post'],4)for k in ('COMP_M10','EXP_P10')]==expected,'static work')
    runs=control['releases']
    need(len(runs)==9 and all(x['admitted'] for x in runs.values()),'free controls')
    for name,x in runs.items():
        a=x['values']
        need(abs(a['P_tot'][0]/x['target']-1)<1e-4 and min(a['D_min'])>0 and max(a['theta_max_deg'])<45,name)
    for k,(prefix,suffixes,expected) in enumerate([
        ('S340A_',('COMP_A60','REF_A60','EXP_A60'),[[.16635,.34784],[.07507,.20587]]),
        ('S340B_',('AX_MINUS10','REF_P451','AX_PLUS10'),[[.09708,.09369],[.09708,.09369]])]):
        end=control['windows'][k][('t_clean_max','t_clean_P451')[k]]
        rows=[runs[prefix+suffix]['values'] for suffix in suffixes]
        ref=rows[1]
        times=ref['t']
        need(all(x['t']==times and set(x['n_closed_loops'])=={1} for x in rows),'one loop per sample')
        need(all(abs(x['P_tot'][0]/ref['P_tot'][0]-1)<1e-9 for x in rows),'matched initial momentum')
        need(rows[0]['Q_tot'][0]>ref['Q_tot'][0]>rows[2]['Q_tot'][0],'initial axial mismatch')
        need(rows[0]['r_star'][0]<ref['r_star'][0]<rows[2]['r_star'][0],'opposite deformations')
        for frac,target in zip((.5,.75),expected):
            ids=[j for j,t in enumerate(times) if frac*end-1e-9<=t<=end+1e-9]
            out=[]
            for x in rows[::2]:
                delta=lambda j:abs(x['r_star'][j]-ref['r_star'][j])
                out.append(round(max(delta(j) for j in ids)/delta(0),5))
            need(out==target,(prefix,frac,out))
            if frac==.75:
                cells=' | '.join(f'{v:.5f}' for v in out)
                need(cells in (root/'06-rings.md').read_text(),'comparison table')
            print('PASS |',prefix,'fraction',frac,'interval',times[ids[0]],times[ids[-1]],'max relative offsets',out)


if __name__=='__main__':verify(json.loads((root/'observations.json').read_text()))

