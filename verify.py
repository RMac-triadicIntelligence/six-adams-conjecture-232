"""Offline regression tests of the v1 count model. No archived policies needed."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product, combinations
import sys, tempfile, json, csv

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import exact
import recount

def check():
    if not __debug__:
        raise SystemExit('Run without -O')
    with tempfile.TemporaryDirectory() as td:
        dest=Path(td)
        states=exact.run(dest)
        def rows(name):
            with (dest/(name+'.csv')).open() as f:
                return list(csv.DictReader(f))
        assert set(states)==set(product(range(2),range(2),range(4),range(6),range(78)))
        for (_,_,p,m,u),score in states.items():
            e=p+m
            t=e+u
            assert score==(F(e*(85-t)+(8-e)*t,2*t*(85-t)) if 0<t<85 else -1)
        assert max(states.values())==F(13,24)
        assert sum(s==-1 for s in states.values())==8
        assert sum(s==F(13,24) for s in states.values())==16
        # Independent check using individual signed records and all 45
        # assignments of two Y records that overlap the Tifrunner genes.
        counts=set()
        for ft,fy in product(range(2),repeat=2):
            t=1-2*ft
            y=[(1-2*fy)*x for x in [1]*7+[-1,0,0]]
            for pair in combinations(range(10),2):
                base=[t]*11+[v for j,v in enumerate(y) if j not in pair]
                for rule,options in [('omit_both',[()]),('retain_one',product(*[(t,y[j]) for j in pair]))]:
                    for keep in options:
                        records=base+list(keep)
                        counts.add((ft,fy,rule,records.count(1),records.count(-1),records.count(0)))
        logged={(int(r['flip_T']),int(r['flip_Y']),r['rule'],int(r['paternal']),int(r['maternal']),int(r['other'])) for r in rows('deduplication')}
        assert counts==logged
        assert [(int(r['paternal']),int(r['maternal']),int(r['passes_both'])) for r in rows('parents')]==[(20,1,1),(14,7,0),(7,14,0),(1,20,0)]
        assert len(rows('panels'))==109 and min(int(r['plant_gene_slots_outside_a']) for r in rows('panels'))==6
        summary=json.loads((dest/'summary.json').read_text())
        assert F(summary['equal_gap_min_fraction'])==F(43,120)
        assert summary['min_margin_one_per_gene']==5 and summary['min_margin_omit_shared']==4
        stored=ROOT/'results'
        names={p.name for p in dest.iterdir()}
        assert len(names)==7
        for name in sorted(names):
            assert (dest/name).read_bytes()==(stored/name).read_bytes(),name
        print('PASS. All 7,488 states, the duplicate choices, panel bounds and seven numerical files checked.')

if __name__=='__main__':
    check()
    recount.check()
