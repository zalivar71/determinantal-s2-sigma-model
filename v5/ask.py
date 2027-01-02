"""Select a single problem or trace the declared prerequisites of a worked claim."""
import argparse
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
START = ROOT / "BLIND_START"
BLIND = ROOT / "BLIND"
PROBLEMS = ("0.2", "1.1", "2.1", "2.5", "3.1", "4.1", "5.1", "6.1",
            "7.1", "8.1", "9.1", "10.1", "ring", "layer", "pair", "flux", "variation", "transfer", "origin", "memory", "order", "recross", "concentration")


def task(key):
    # No route titles, code, published records or solutions in this mode.
    if key not in PROBLEMS:
        raise ValueError("No reviewed prompt for this key. Choose " + ", ".join(PROBLEMS))
    return "\n\n".join((START / name).read_text(encoding="utf-8").strip()
                       for name in ("README.md", key + ".md")) + "\n"


def load(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def closure(keys, edges):
    done, active, order = set(), set(), []

    def visit(k):
        if k in active:
            raise ValueError("Cycle at " + k)
        if k in done:
            return
        active.add(k)
        for parent in edges(k):
            visit(parent)
        active.remove(k)
        done.add(k)
        order.append(k)

    for k in keys:
        visit(k)
    return order


class Guide:
    def __init__(self):
        self.graph = load("BLIND/paths.json")
        self.sections = self.graph["sections"]
        self.questions = {r["id"]: r for r in load("routes.json")}
        self.records = load("reproduction.json")
        self.sources = {}

    def extract(self, path, prefix):
        if path not in self.sources:
            self.sources[path] = (BLIND / path).read_text(encoding="utf-8")
        raw = self.sources[path]
        loc = raw.index("\n## " + prefix + " ") + 1
        part = raw[loc:].split("\n## ", 1)[0].split('\n<a id="s', 1)[0]
        return re.sub(r'\[([^\]\n]+)\]\(([^)]+)\)',r'\1 (\2)',part.strip())

    def route(self, key):
        question = self.questions.get(key)
        k = question["step"] if question else key
        if k not in self.sections and k != "ring":
            raise ValueError("Unknown ID. Use --find WORD or --list.")
        roots = ["0.6"] if k == "ring" else [k]
        steps = closure(roots, lambda s: self.sections[s]["prior"])
        deps = self.graph["dependencies"]
        blocks = closure([x for s in steps for x in self.sections[s]["requires"]],
                         lambda x: deps[x] if x in deps else self.external(x))
        regimes = list(dict.fromkeys(r for s in steps for r in self.sections[s]["regime"]))
        return dict(target=k, question=question, steps=steps,
                    blocks=[x for x in blocks if x in deps],
                    additional=[x for x in blocks if x not in deps],
                    assumptions={r:self.graph["regimes"][r] for r in regimes},
                    evidence=self.records["claims"][k])

    @staticmethod
    def external(x):
        if x not in {"square","radial","envelope"}:
            raise ValueError("Unknown extra premise " + x)
        return []

    def render(self, key, full=False):
        r = self.route(key)
        target = r["target"]
        lines = ["# Worked reconstruction · " + key, "This view includes worked results. Record what you already knew."]
        if r["question"]:
            lines.append(r["question"]["question"])
        lines += ["## Conditions by step", "Read each condition where it enters. Different steps can use distinct preparations."]
        lines.extend("- " + name + " · " + text for name,text in r["assumptions"].items())
        lines += ["- Extra inputs · " + ", ".join(r["additional"])] if r["additional"] else []
        lines += ["\n## Common calculations"]
        for x in r["blocks"]:
            path, label = ("base/NUMERICS.md",x[1:]) if x.startswith("N") else ("base/CORE.md",x)
            lines.append("BLIND/" + path + " §" + label)
            if full:
                lines.append(self.extract(path,label+"."))
        lines.append("## Read in this order")
        for s in r["steps"]:
            row=self.sections[s]
            lines.append(f'{s} · {row["kind"]} · {row["title"]} · {", ".join(row["regime"])} · BLIND/{row["file"]}#s{s}')
            if full:
                lines.append(self.extract(row["file"],s))
        if target == "ring":
            lines += ["## Additional preparation", "Take the rotating exterior at a = 0.60, the supplied meridional map, taper, velocity and mesh in BLIND/survival/flight/README.md. Read BLIND/survival/ring.md and PASSPORT.md. The initial map has no derivation from the preceding balances here."]
        else:
            lines += ["## Scope", self.sections[target]["boundary"]]
            lines += ["Further reading · BLIND/"+self.graph["studies"][str(i)] for i in self.sections[target]["readings"]]
        lines += ["## Evidence for this target", "Run commands from the edition directory containing ask.py. See REPRODUCIBILITY.md for the scale."]
        for rid in r["evidence"]:
            e = self.records["checks"][rid]
            lines += [e["level"]+" · "+e["scope"], "Inputs · "+", ".join(e["inputs"])]
            if e["command"]:
                lines.append(e["command"])
            lines.append("Limit · "+e["limit"])
        if target != "ring":
            lines += ["R1 · Verify the distributed files for this route, including the target " + self.sections[target]["file"] + ", with python3 -IBS -O BLIND/verify_all.py. File integrity alone does not establish a claim."]
        if r["question"]:
            lines += ["## Comparison after reconstruction",r["question"]["answer"],
                      "Further review · "+r["question"]["review"]]
        return "\n\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key",nargs="?",help="Section such as 2.5, question such as Q03, or ring")
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--blind",action="store_true",help="Print a reviewed problem only")
    mode.add_argument("--text",action="store_true",help="Include the worked sections")
    mode.add_argument("--list",action="store_true",help="List reviewed problem keys")
    mode.add_argument("--find",metavar="WORD",help="Search the interpretation index")
    args=parser.parse_args()
    if args.list or args.find is not None:
        if args.key:
            parser.error("Use a key or a listing, not both.")
        if args.list:
            print(" ".join(PROBLEMS))
            return
        matches=[q["id"]+" · "+q["question"] for q in Guide().questions.values()
                 if args.find.strip() and args.find.casefold() in q["question"].casefold()]
        if not matches:
            parser.error("No question matched.")
        print("\n".join(matches))
        return
    if not args.key:
        parser.error("Supply a key or use --list.")
    try:
        if args.blind:
            print(task(args.key),end="")
        else:
            print(Guide().render(args.key,args.text))
    except ValueError as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
