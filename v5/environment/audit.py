"""Audit stored scalar observations, recompute labels, keep different preparations apart."""
import json,math
from pathlib import Path
root=Path(__file__).parent
def need(test,msg):
    if not test:raise ValueError(msg)
def read(d):
    result={}
    m=d['common']['media']
    need(len(m)==4,'media')
    for key,v in m.items():
        flags=[]
        for name,x in v['states'].items():
            ok=x['th_max_deg']<=45 and x['D_min']>=.05 and x['dE_rel_max']<=.005
            need(x['adm']==ok and x['times']==[0,4,8,12],'guards')
            if name.startswith('H'):flags.append(ok)
        need(flags==[False,False],'two incomplete linked histories')
        need(v['states']['Hp3_Proton_D3']['th0_deg']>45,'entry')
        need(v['pair']['all_runs_adm'],'probe')
        need(all(p['k']>0 for p in v['wave']['samples']),'finite modes')
    need(m['V1_HOT_FM']['reported'].startswith('PASS'),'reported label')
    p=m['V4_COLD_AF']['pair']
    for name in ('sep_pol','sep_W0'):
        vals=[p[name][k][p['times'].index(8)] for k in ('PP','MM','PM')]
        need(vals[0]==vals[1]>0>vals[2],'sign at 8')
        result[name]=vals
    need(p['sep_W0']['PM'][p['times'].index(10)]>0,'temporary sign')
    y=d['budget']['today']
    q=y['q']
    cost=d['budget']['units']['density_unit']*q*q/math.hypot(1,q)
    result['uniform_over']=cost/y['upper_J_m3']
    need(math.isclose(result['uniform_over'],y['homogeneous_over'],rel_tol=1e-10),'conditional budget')
    result['mass_templates']=[x['W_p_star']/x['W_e_star'] for x in d['rulers']['rows']]
    need(round(result['mass_templates'][0],3)==3.368 and round(result['mass_templates'][-1],3)==1.49,'symmetric functional')
    need(all(d['receivers']['admitted']),'receivers')
    a=d['receivers']['times']['12.0']
    result['receiver_difference']=[a['isotropic_bath_supergap'][i]['dx_CM_even']-a['quiet_vacuum'][i]['dx_CM_even'] for i in ('R1','R2','R3_az')]
    need(min(result['receiver_difference'])<0<max(result['receiver_difference']),'receiver dependence')
    t=d['transport']
    f=t['fixed']
    need(f['discrete_init_parity']['max_pointwise_w_diff_disc']<1e-12,'matched work')
    pm=('P_plus','P_minus')
    for label in ('nonlinear','linear_fft_48cube'):
        series=[]
        for key in pm:
            z=f[label][key]
            if label=='nonlinear':
                need(z['strictly_admissible'] and z['fail'] is None and z['dW_rel_max']<.0002,'3D')
                z=z['trace']
            need(z[-1]['t']==16,'3D end')
            series.append(z)
        for k in ('W_R6','W_R9'):
            x,y=[z[-1][k] for z in series]
            result[label+'_'+k]=[x/y,(x/series[0][0]['W_tot'])/(y/series[1][0]['W_tot'])]
    for label in ('cooling_060_to_005','static_060_to_060'):
        z=t['front'][label]
        for key in pm:
            need(z[key]['strictly_admissible'] and z[key]['trace'][-1]['t']==40,'1D')
        a,b=[z[key]['trace'][-1] for key in pm]
        result[label]=[a['J_c16']/b['J_c16'],a['J_c16']/a['J_tot'],b['J_c16']/b['J_tot']]
    need(54<result['cooling_060_to_005'][0]<55 and max(result['cooling_060_to_005'][1:])<.005,'relative vs absolute')
    need(43<result['static_060_to_060'][0]<44,'static')
    return result
if __name__=='__main__':
    data=json.loads((root/'data/comparison.json').read_text())
    out=read(data)
    print(json.dumps(out,indent=2))
    for mutation in ('bad_flag','wrong_control','wrong_end'):
        d=json.loads(json.dumps(data))
        if mutation=='bad_flag':d['common']['media']['V1_HOT_FM']['states']['Hp3_Proton_D3']['adm']=True
        if mutation=='wrong_control':d['transport']['front']['static_060_to_060']=d['transport']['front']['cooling_060_to_005']
        if mutation=='wrong_end':d['transport']['fixed']['nonlinear']['P_plus']['trace'][-1]['t']=12
        try:read(d)
        except ValueError:continue
        raise ValueError(mutation)
    print('PASS comparison and three rejected mutations')

def pilot(p):
    n=p['meta']
    need(n['Ng']==128 and n['h']*128==n['L']==64,'cube')
    need(set(p['A'])=={'d14','d18'} and set(p['B'])=={'d16','d20','d24'},'distances')
    need(p['fields']==['t','W','Q','Dmin','th_deg'],'pilot columns')
    for key,g in p['A'].items():
        for label in ('PP','MM','PM'):
            z=g[label]
            need([x[0] for x in z]==list(range(0,29,2)),'control times')
            need(all(x[4]<45 and x[3]>.05 and abs(x[1]/z[0][1]-1)<.005 for x in z),'control guard')
        a,b=g['PP'][0],g['MM'][0]
        delta=abs(a[1]-b[1])
        rel=2*delta/(a[1]+b[1])
        lower=(delta-1e-8)/n['L']**3
        need(.000228<rel<.000229 and lower>1.74e-8 and 0<=g['init_max']<1e-14,'two work diagnostics')
        need(abs(a[2]+b[2])>.7,'total moments')
        print(key,'work gap, relative gap, density lower bound',delta,rel,lower)
    for g in p['B'].values():
        for label in ('PP','MM','PM'):
            z=g[label]
            need([r[0] for r in z]==[0,1.5,3] and max(r[4] for r in z[:2])<45<z[2][4],'first angle failure')
    need(all(p['B96'][k][0][0]==0 and p['B96'][k][0][4]>45 for k in ('PP','MM','PM')),'coarse entry')
    need(len(p['long'])==5 and all(a[0]==0 and b[0]==3 and a[4]<45<b[4] for a,b in p['long'].values()),'long samples')
if __name__=='__main__':
    pilot(json.loads((root/'data/pilot.json').read_text()))
    print('PASS provisional comparison, selected samples only')
