"""Reduced trajectories. Use each method's observations and the first recorded stop."""
from pathlib import Path
import json, math
root=Path(__file__).resolve().parent

def require(value,tag):
    if not value:
        raise ValueError(tag)

def admitted(row):
    end=row.get("first_fail_t")
    frames=row["frames"]
    require(all(b["t"]>a["t"] for a,b in zip(frames,frames[1:])), "time ordering")
    good=[]
    for f in frames:
        if end is not None and f["t"]>=end:
            break
        if row["series"]=="meridian":
            require(f["D_min"]>0 and f["pole"]>0, "meridian")
        else:
            require(f.get("admissible",f.get("admissible_strict")) is True and
                    f["D_min_interframe"]>=0.05 and f["theta_max_interframe_deg"]<=45 and
                    f["dW_rel"]<=0.005 and f.get("c_defect",0)<=2e-5, "invalid prefix")
        good.append(f)
    require(good and (end is None or good[-1]["t"]<end<=frames[-1]["t"]), "stop")
    return good

def ratio(a,b):
    return round(100*a/b,6)

def measure(src):
    series=src["series"]
    rows={}
    for name,row in series.items():
        ff=admitted(row)
        a,z=ff[0],ff[-1]
        entry=dict(n=len(ff),last=z["t"],stop=row.get("first_fail_t"))
        for k in ("W8_cm","W10_cm","W14_cm","r_mean","r_pk_est","sig_z","pole"):
            if k in a:
                entry[k]=[a[k],z[k],ratio(z[k],a[k])]
        if "modes" in a:
            entry["m2"]=[a["modes"]["A_N"]["2"],z["modes"]["A_N"]["2"]]
        rows[name]=entry
    for name in ("CORE96_CTRL_96","LONG96_CTRL_96x144","CORE128_CTRL_128"):
        require(series[name]["a"]==.6 and series[name]["r_tap_out"]==17.5, "preparation")
    short,long=[admitted(series[n]) for n in ("CORE96_CTRL_96","LONG96_CTRL_96x144")]
    require([a["t"] for a in short]==[b["t"] for b in long],"matching times")
    box={k:round(max(abs(a[k]-b[k]) for a,b in zip(short,long)),6) for k in ("W8_cm","r_mean")}
    ctrl,cut=[{f["t"]:f for f in admitted(series[n])} for n in ("CTRL_full","COLLAR_COS_85_135")]
    end=max(set(ctrl)&set(cut))
    reset={name:{k:ratio(row[end][k],row[10][k]) for k in ("W8_cm","W10_cm","sig_z","r_pk_est")} for name,row in (("control",ctrl),("reset",cut))}
    medium={}
    for key in ("40","50","58","66","75"):
        ref,trial,blank=[{f["t"]:f for f in admitted(series["T2B_a"+key+"_"+s])} for s in ("quiet","sea04","bare04")]
        t=max(set(ref)&set(trial)&set(blank))
        medium[key]=[t,round(trial[t]["W8_cm"]-blank[t]["W8_at_cm"]-ref[t]["W8_cm"],5)]
    inertia={}
    for key,d in src["transverse"].items():
        require(d["all_admissible"] and d["theta_max_all"]<=45 and d["D_min_all"]>=.05, "kick")
        fits={}
        for start in [0,2,5,6,7,8]:
            times=d["t_series"][start:]
            mean=sum(times)/len(times)
            def mass(x):
                vx=sum((t-mean)*y for t,y in zip(times,x[start:]))/sum((t-mean)**2 for t in times)
                return round(d["dPx_series"][0]/vx,3)
            fits[str(start)]=[mass(d[n]) for n in ("xW_all_sym","xW8_sym","xC_sym")]
        inertia[key]=fits
    ctr=src["centres"]
    estimates={k:ratio(ctr[-1]["W8"][k],ctr[0]["W8"][k]) for k in ("moving","same_z","path","best")}
    require(ctr[-1]["t"]==26 and round(estimates["moving"],2)==1.85 and round(estimates["best"],2)==37.84,"centre choice")
    return dict(centres=estimates,records=rows,common_reset_end=end,retained_percent=reset,
                box_peak_difference=box,medium_end_and_residual=medium,transverse=inertia)

def main():
    src=json.loads((root/"profiles.json").read_text())
    out=measure(src)
    require(out==json.loads((root/"readings.json").read_text()),"profile replay")
    require(out["common_reset_end"]==21 and out["transverse"]["dt05"]["6"]==[698.86,757.869,803.766],"odd response")
    require(out["records"]["CORE128_CTRL_128"]["last"]==39.99 and out["records"]["axis_H250"]["last"]==200,"records")
    for k in ("admissible","theta_max_interframe_deg","D_min_interframe"):
        frame=src["series"]["CORE96_CTRL_96"]["frames"][2]
        original=frame[k]
        frame[k]={"admissible":False,"theta_max_interframe_deg":46,"D_min_interframe":0.0}[k]
        try:
            measure(src)
        except ValueError:
            pass
        else:
            raise ValueError("missed corruption")
        frame[k]=original
    print("PASS",len(out["records"]),"profiles, three rejected mutations, finite windows only")

if __name__=="__main__":
    main()
