"""Reproduce the standalone lab from the public reduced records. Standard library only."""
import json
from pathlib import Path
import runpy
import sys

here = Path(__file__).resolve().parent
root = here.parent / "v5" / "BLIND" / "survival"
flight = root / "flight"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def need(condition, reason):
    if not condition:
        raise ValueError(reason)


def dataset():
    series = read(root / "profiles.json")["series"]
    admit = runpy.run_path(str(root / "profile.py"))["admitted"]
    single = {}
    for key in ("CORE128_CTRL_128", "CORE128_M2_05_128", "CORE128_NOISE3D_015_128"):
        single[key] = [[f[k] for k in ("t", "z_unwrapped", "r_mean", "W8_cm", "W10_cm", "sig_z")]
                       for f in admit(series[key])]
        need(len(single[key]) == 21 and single[key][-1][0] == 39.99, key)
    data = read(flight / "later.json")
    cases = data["cases"]
    need(runpy.run_path(str(flight / "later.py"))["measure"](cases) == data["results"], "pair")
    pair = []
    a, b = cases["inpair"], cases["inblank"]
    need(a["series"]["t"] == b["series"]["t"], "matched control times")
    for i, t in enumerate(a["series"]["t"]):
        lines = sorted(a["lines"][i], key=lambda q: q[1])
        need(len(lines) == (0 if t < 14 else 2), "line count")
        work = [a["moving"][i][k]-b["moving"][i][k] for k in ("8", "12", "14")] if t >= 44 else [None]*3
        pair.append([round(t, 2), *[value for q in lines for value in q[:2]], *work] if lines
                    else [round(t, 2), None, None, None, None, *work])
    d = read(flight / "geometry.json")
    need(runpy.run_path(str(flight / "geometry.py"))["measure"](d) == d["results"], "encounter")
    hit = {}
    for n, record in d["geometry"].items():
        stop = record["case"]["stop"]
        need(stop["t"] == 17.92, "stop")
        points = {row["t"]: row for row in record["track"]}
        hit[n] = []
        for i in range(29):
            t = round(.64*i, 2)
            tag = [code for code, lo, hi, count in record["case"]["stages"] if lo <= t <= hi]
            need(len(tag) == int(t < stop["t"]), "missing classification")
            sample = points.get(t, stop if t == stop["t"] else {})
            hit[n].append([t, tag[0] if tag else "stop", sample.get("length"), sample.get("D")])
    need([hit[n][21][1] for n in ("96", "120", "128")] == ["?", "NN", "?"], "ambiguous frame")
    return dict(single=single, pair=pair, hit=hit)


def check(write=False):
    source = (here / "template.html").read_text(encoding="utf-8")
    need(source.count("/*DATA*/") == 1, "data slot")
    data = json.dumps(dataset(), separators=(",", ":"), allow_nan=False)
    need("<" not in data, "unsafe data")
    payload = source.replace("/*DATA*/", data).encode()
    output = here / "index.html"
    if write:
        output.write_bytes(payload)
    need(output.read_bytes() == payload, "lab differs from the records or template")
    print("PASS S2 lab | 3 controls, 201 axial samples, 3 encounter records including ambiguous frames")


if __name__ == "__main__":
    check(write=sys.argv[1:] == ["--write"])
