"""Generate two self-contained SVGs from the flight record and an exact plane wave."""
import json
import math
import runpy
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
survival = here.parent / "v5" / "BLIND" / "survival"
aqua, violet, white, dim = "#6ef3e0", "#bf9aff", "#f0f6ff", "#adc1dc"


def begin(height, title, desc):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="{height}" viewBox="0 0 1040 {height}" role="img">',
            f'<title>{title}</title><desc>{desc}</desc>',
            '<defs><linearGradient id="night" x2="1" y2="1"><stop stop-color="#08172c"/><stop offset="1" stop-color="#101129"/></linearGradient></defs>',
            f'<rect width="1040" height="{height}" rx="16" fill="url(#night)"/>']


def label(x, y, value, color=white, size=23, weight=500, anchor="start"):
    return f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{weight}" fill="{color}">{value}</text>'


def line(x, y, xx, yy, color, width=1, opacity=1):
    return f'<path d="M{x:.2f} {y:.2f}L{xx:.2f} {yy:.2f}" fill="none" stroke="{color}" stroke-width="{width}" opacity="{opacity}"/>'


def flight():
    data = json.loads((survival / "profiles.json").read_text())
    row = data["series"]["CORE128_CTRL_128"]
    frames = runpy.run_path(str(survival / "profile.py"))["admitted"](row)
    last = frames[-1]
    if len(frames) != 21 or last["t"] != 39.99:
        raise ValueError("Check the control record")
    g = begin(466, "One prepared ring, 21 samples",
              "Travel along z. Ellipses show measured mean radius at the recorded centre. Work in a moving window increases by 0.525 percent while the radius falls by 3.73 percent.")
    g += [label(38, 48, "A travelling ring", white, 32, 700),
          label(1000, 46, "3D CONTROL    /    128³", dim, 20, 600, "end")]
    # A circle at constant z, viewed obliquely. The axial and radial units share a scale.
    scale = 23.0
    def ellipse(f, color, width, opacity):
        x = 89 + f["z_unwrapped"] * scale * math.sqrt(1 - 0.32**2)
        r = scale * f["r_mean"]
        return f'<ellipse cx="{x:.2f}" cy="205" rx="{0.32*r:.2f}" ry="{r:.2f}" fill="none" stroke="{color}" stroke-width="{width}" opacity="{opacity}"/>'
    g += [line(37, 205, 641, 205, "#738db3", 1.5), line(630, 198, 641, 205, dim, 2),
          line(630, 212, 641, 205, dim, 2), label(649, 212, "z", dim)]
    for i, f in enumerate(frames):
        g.append(ellipse(f, aqua, 2, 0.22 if i else 0.70))
    g += [label(89, 346, "0", dim, 22, 500, "middle"),
          label(338, 346, "Model time", dim, 22, 500, "middle"),
          label(587, 346, "39.99", dim, 22, 500, "middle"), line(700, 85, 700, 359, "#344763")]
    # A static endpoint and complete plots remain visible with motion disabled.
    for i, (key, name, color) in enumerate([("W8_cm", "Window work", aqua), ("r_mean", "Mean radius", violet)]):
        y = 110 + 153*i
        points = [(735 + 258*f["t"]/last["t"], 100*(f[key]/frames[0][key]-1)) for f in frames]
        hi, lo = max(v for _, v in points), min(v for _, v in points)
        sy = lambda v: y + 38 + (hi-v)*51/(hi-lo)
        g += [label(735, y, name, white, 22),label(999, y, f"{points[-1][1]:+.{3-i}f}%", color, 22, 700, "end"),
              line(735, sy(0), 993, sy(0), "#50617d", 1.5),
              '<polyline fill="none" stroke="'+color+'" stroke-width="3" points="'+' '.join(f"{x:.2f},{sy(v):.2f}" for x,v in points)+'"/>']
        for x,v in points:
            g.append(f'<circle cx="{x:.2f}" cy="{sy(v):.2f}" r="2.7" fill="{color}"/>')
    g += [line(38, 388, 1000, 388, "#344763"),label(38, 433, "21 recorded positions   /   Reference circles at the measured mean radius", dim, 22)]
    # One pass. Hold each recorded frame until the next sample. No extrapolation.
    g.append('<style>@media (prefers-reduced-motion:no-preference){')
    for i,f in enumerate(frames):
        pct = 100*f["t"]/last["t"]
        end = 100*frames[i+1]["t"]/last["t"] if i+1<len(frames) else 100
        start = "0%{opacity:0}" if i else ""
        g.append(f'@keyframes s{i}{{{start}{pct:.4f}%{{opacity:1}}{end:.4f}%{{opacity:0}}}} .s{i}{{animation:s{i} 9s steps(1,end) 1}}' if i<len(frames)-1 else f'@keyframes s{i}{{0%{{opacity:0}}100%{{opacity:1}}}} .s{i}{{animation:s{i} 9s steps(1,end) 1}}')
    g.append('}</style>')
    for i,f in enumerate(frames):
        g += [f'<g class="s{i}" opacity="{int(i==len(frames)-1)}">',ellipse(f,aqua,14,0.12),ellipse(f,aqua,7,0.32),ellipse(f,white,3,1),'</g>']
    return g


def wave():
    g = begin(430, "Watch a direction change at one location",
              "At three times a pulse of rotated unit arrows advances to the right. The highlighted site stays fixed.")
    g += [label(38,48,"One field, three snapshots",white,30,700),label(1004,46,"EXACT PLANE WAVE",dim,19,600,"end"),
          '<rect x="498" y="77" width="60" height="282" rx="14" fill="#26345a"/>']
    for i,t in enumerate((-4,0,4)):
        cy = 120 + 96*i
        g.append(label(30,cy+8,f"t = {t}",dim,23))
        for z in range(-8,9):
            u=(t-z)/3
            angle = 2.4*math.exp(1-1/(1-u*u)) if abs(u)<1 else 0.
            cx=528+53*z
            color=white if z==0 else (violet if angle else aqua)
            g += [f'<g transform="translate({cx} {cy}) rotate({-math.degrees(angle):.3f})">',
                  f'<path d="M0 16V-17M-7 -9L0 -17L7 -9" fill="none" stroke="{color}" stroke-width="4" stroke-linecap="round" stroke-linejoin="round"/>','</g>']
    g.append(label(528,401,"Same location at each time",white,23,600,"middle"))
    return g


if __name__ == "__main__":
    for name, make in [("flight",flight),("wave",wave)]:
        path=here/(name+".svg")
        payload=("\n".join(make()+["</svg>"])+"\n").encode()
        if sys.argv[1:]==["--write"]:
            path.write_bytes(payload)
        elif path.read_bytes()!=payload:
            raise ValueError(path.name)
        print("PASS",path.name)
