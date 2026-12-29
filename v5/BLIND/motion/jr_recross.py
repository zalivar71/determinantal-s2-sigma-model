"""At t=16 a returning zero is underresolved. Test whether it opens into a resolved loop.
Require a second radius above 4h with index +1 at a common integer time in t=17..20.
"""
from jr_passage import Path,HERE,tempfile,compile_solver,scan,push,write,sys
def main(dest):
    with tempfile.TemporaryDirectory()as d:
        td=Path(d);compile_solver(td);rows=[]
        for h,taper in [(.10,49.),(.08,39.)]:
            scan(td,2,.72425,h,20.,taper,push[1],rows,(24,16,3))
            write(dest,rows)
if __name__=='__main__':main(Path(sys.argv[1])if len(sys.argv)>1 else HERE/'jr-recross.json')
