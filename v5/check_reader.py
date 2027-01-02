"""Exercise both reading modes, including isolation from worked data."""
import re
import runpy
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

here = Path(__file__).resolve().parent
reader = runpy.run_path(str(here/"ask.py"))


def need(ok, what):
    if not ok:
        raise ValueError(what)


def clean(text):
    hints = r"(?i)\b(Bell|CHSH|Friedmann|BAO|quantum|electron|vacuum|Dirac|Lorentz|neutron|proton|photon|cosmology|Coulomb|Planck|comoving|redshift|answer|solution|zenodo|github|BLIND)\b|https?://|\.json|\]\("
    return not re.search(hints, text)


def verify():
    keys=reader["PROBLEMS"]
    folder=here/"BLIND_START"
    need({p.name for p in folder.iterdir()}=={"README.md",*(k+".md" for k in keys)}, "task inventory")
    for term in ("vacuum","CHSH","https://example.org","readings.json","[X](x.md)"):
        need(not clean("input "+term),term)
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp)
        shutil.copyfile(here/"ask.py",base/"ask.py")
        shutil.copytree(folder,base/"BLIND_START")
        cmd=[sys.executable,"-IBS","-O","ask.py"]
        for k in keys:
            text=subprocess.check_output(cmd+[k,"--blind"],cwd=tmp,encoding="utf-8")
            need(clean(text) and text.count("## Problem")==1 and text==reader["task"](k),k)
        for args in (["Q07","--blind"],["../README","--blind"],["2.1","--blind","--text"],["10.99","--blind"]):
            result=subprocess.run(cmd+args,cwd=tmp,capture_output=True)
            need(result.returncode==2 and not result.stdout,args)
    g=reader["Guide"]()
    need(len(g.questions)==191 and len(g.sections)==190,"scope")
    claims=g.records["claims"]
    checks=g.records["checks"]
    need(set(claims)==set(g.sections)|{"ring"},"coverage")
    need({k.split(".")[0] for k in keys if "." in k}==set(map(str,range(11))),"volumes")
    need(len(keys)==23 and {k for k in keys if "." not in k}=={"ring","pair","layer","flux","variation","transfer","origin","memory","order","recross","concentration"},"extra questions")
    need(sum(any(checks[x]["level"]=="R2" for x in claims[k]) for k in g.sections)==16,"R2 register")
    for k in [*claims,*g.questions]:
        row=g.route(k)
        seq=row["steps"]
        need(len(seq)==len(set(seq)) and all(set(g.sections[s]["prior"])<=set(seq[:i]) for i,s in enumerate(seq)),k)
        need(row["evidence"] and set(row["evidence"])<=set(checks),k)
        if k in g.sections and g.sections[k]["kind"]=="numerical":
            need(any(checks[key]["level"]=="R2" for key in row["evidence"]),k)
        need("## Scope" in g.render(k,True) or k=="ring",k)
    for check in checks.values():
        need(check["level"] in {"R0","R1","R2","R3"} and check["limit"], check)
        paths=check["inputs"]+re.findall(r'BLIND/\S+\.py',check["command"])
        for path in paths:
            need((here/path).is_file() and (here/path).resolve().is_relative_to(here),path)
    need(g.route("2.5")["steps"]=="0.1 0.2 0.6 1.1 1.5 2.1 2.5".split(),"route 2.5")
    need("envelope" in g.route("9.2")["additional"],"envelope")
    need(checks["flight"]["level"]=="R3" and "Not rerun" in checks["flight"]["limit"],"flight")
    for p in [here/"BLIND/02-waves.md",here/"BLIND/books/02-waves.md"]:
        s=p.read_text()
        need(all(t in s for t in (r'c=\sqrt{1-a^2}',r'\phi=at+\theta',r'V=\tau+z-I',r'\Xi=U+2F/a+I')),p)
    try:
        reader["closure"](["x"],lambda k:["x"])
    except ValueError:
        pass
    else:
        raise ValueError("cycle")
    print("PASS 23 isolated prompts, 11 volumes, 190 sections, 191 questions, 8 numerical sections and negative controls")


if __name__=="__main__":
    verify()
