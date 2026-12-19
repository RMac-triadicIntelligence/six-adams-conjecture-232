"""Finite count audit of Genome Gazing #232, v1. No workbench imports."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json, csv, sys

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT/'input/counts.json').read_text())
D = DATA['fig4a']
B = DATA['fig4b']


def write(folder, name, header, rows):
    with (folder/(name+'.csv')).open('w', newline='', encoding='utf-8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def pct(x):
    return f'{100 * float(x):.6f}'


def triple(d):
    return d['paternal'], d['maternal'], d['tests']-d['paternal']-d['maternal']


def swap(v, rev):
    p, m, u = v
    return (m,p,u) if rev else (p,m,u)


def add(a,b):
    return tuple(i+j for i,j in zip(a,b))


def passes(p,m,n):
    return 100*p >= D['min_paternal_pct']*n and p >= D['min_fold_over_maternal']*m


def run(folder):
    folder.mkdir(exist_ok=True,parents=True)
    t, y, c = [triple(D[k]) for k in ('Tifrunner','YH','control')]
    nt,ny,nc = map(sum,(t,y,c))
    n = nt+ny
    a = n-D['unique_target_genes']
    target_pool = F(sum(t[:2])+sum(y[:2]),n)
    target_mean = (F(sum(t[:2]),nt)+F(sum(y[:2]),ny))/2
    control_pool = F(sum(c[:2]),nc)
    states, labels, allocations, missing = {}, [], [], []
    dedup = []
    weights, empty_upper = [], []
    for ft,fy in product(range(2),repeat=2):
        p,m,u = add(swap(t,ft),swap(y,fy))
        cp_values=set()
        for tp,tm,tu in product(*(range(h+1) for h in c)):
            t0=(tp,tm,tu)
            y0=tuple(h-k for h,k in zip(c,t0))
            cp,cm,cu=add(swap(t0,ft),swap(y0,fy))
            cp_values.add(cp)
            assert cp+cm==8 and cu==77
            ct,cy = sum(t0),sum(y0)
            if ct and cy:
                rt,ry=F(tp+tm,ct),F(y0[0]+y0[1],cy)
                mean,weighted=(rt+ry)/2,(nt*rt+ny*ry)/n
                weights.append(weighted)
                extra=[str(mean),pct(mean),pct(target_mean-mean),pct(weighted),pct(target_pool-weighted)]
            else:
                mean=F(-1)  # sentinel only, excluded from every rate calculation
                wt=F(nt if not ct else ny,n)
                upper=wt+(1-wt)*control_pool
                empty_upper.append(upper)
                missing.append([ft,fy,'Tifrunner' if not ct else 'YH',pct(control_pool/2),
                    pct((control_pool+1)/2),pct(target_mean-(control_pool+1)/2),pct(upper),pct(target_pool-upper)])
                extra=['']*5
            key=(ft,fy,tp,tm,tu)
            states[key]=mean
            allocations.append([*key,ct,cy,cp,cm,*extra])
        labels.append([ft,fy,p,m,u,pct(F(p,n)),int(100*p>=D['min_paternal_pct']*n),
            int(p>=D['min_fold_over_maternal']*m),int(passes(p,m,n)),min(cp_values),max(cp_values)])
        # All T records were originally paternal. Enumerate the Y categories
        # of the shared genes, then every choice of record for each duplicate.
        assert t==(nt,0,0)
        for pp,mm,uu in product(*(range(h+1) for h in y)):
            if pp+mm+uu!=a:
                continue
            y_dups=swap((pp,mm,uu),fy)
            t_dups=swap((a,0,0),ft)
            base=tuple(h-i-j for h,i,j in zip((p,m,u),t_dups,y_dups))
            for how in ['omit_both','retain_one']:
                options=[(0,0,0)] if how=='omit_both' else product(*(range(h+1) for h in y_dups))
                for keep in options:
                    k=a-sum(keep) if how=='retain_one' else 0
                    d=add(add(base,keep),swap((k,0,0),ft))
                    assert sum(d)==n-(a if how=='retain_one' else 2*a)
                    dedup.append([ft,fy,pp,mm,uu,how,k,*keep,*d,d[0]-d[1],int(passes(*d[:2],sum(d)))])
    write(folder,'parents','flip_T flip_Y paternal maternal other paternal_pct hits_40pct hits_5fold passes_both control_paternal_min control_paternal_max',labels)
    write(folder,'allocations','flip_T flip_Y p_T m_T other_T controls_T controls_Y control_paternal control_maternal equal_rate equal_pct equal_gap_pp weighted_pct weighted_gap_pp',allocations)
    write(folder,'empty_plant','flip_T flip_Y missing_plant equal_low_pct equal_high_pct equal_gap_floor_pp weighted_high_pct weighted_gap_floor_pp',missing)
    write(folder,'deduplication','flip_T flip_Y shared_Y_original_p shared_Y_original_m shared_Y_other rule keep_T keep_Y_p keep_Y_m keep_Y_other paternal maternal other signed_margin passes_both',dedup)
    # Overlap of the 8 paired genes with both, only T, only Y,
    # or neither of the 4a test lists. Independent of the bias criterion.
    b=B['target_paired']
    panels=[]
    for both,only_t,only_y in product(range(a+1),range(nt-a+1),range(ny-a+1)):
        neither=b-both-only_t-only_y
        if neither>=0:
            outside=only_t+only_y+2*neither
            panels.append([both,only_t,only_y,neither,b-both,outside])
    write(folder,'panels','in_both_a in_T_only_a in_Y_only_a in_neither_a pairs_incomplete_in_a plant_gene_slots_outside_a',panels)
    max_control=max(states.values())
    opt=sorted({s[2:] for s,r in states.items() if r==max_control})
    write(folder,'max_control','p_T m_T other_T controls_T controls_Y equal_rate equal_gap_pp',
          [[*s,sum(s),nc-sum(s),str(max_control),pct(target_mean-max_control)] for s in opt])
    f3=DATA['fig3']
    hybrid=F(f3['paternal']+f3['maternal'],f3['tested'])
    hx=F(f3['control_paternal']+f3['control_maternal'],f3['control_tested'])
    summary=dict(states=len(states),control_allocations=len(states)//4,
        empty_plant_states=len(missing),maximizers=sum(r==max_control for r in states.values()),
        target_pooled_pct=pct(target_pool),control_pooled_pct=pct(control_pool),
        pooled_gap_pp=pct(target_pool-control_pool),observed_rate_ratio=str(target_pool/control_pool),
        target_equal_pct=pct(target_mean),control_equal_max_pct=pct(max_control),
        equal_gap_min_pp=pct(target_mean-max_control),equal_gap_min_fraction=str(target_mean-max_control),
        target_mix_gap_min_pp=pct(target_pool-max(weights)),empty_equal_gap_floor_pp=pct(target_mean-(control_pool+1)/2),
        empty_target_mix_gap_floor_pp=pct(target_pool-max(empty_upper)),
        shared_genes_a=a,panel_compositions=len(panels),min_slots_outside_a=min(row[-1] for row in panels),
        min_pairs_incomplete_in_a=min(row[-2] for row in panels),min_new_gene_ids=min(row[3] for row in panels),
        min_margin_one_per_gene=min(abs(r[-2]) for r in dedup if r[5]=='retain_one'),
        min_margin_omit_shared=min(abs(r[-2]) for r in dedup if r[5]=='omit_both'),
        fig3_either_pct=pct(hybrid),fig3_controls_either_pct=pct(hx),fig3_reexpressed_pct=pct(F(f3['reexpressed_first_generation'],f3['paternal'])))
    assert all((r[-2]>0)==(not r[0]) and r[-1]==int(not (r[0] or r[1])) for r in dedup)
    assert all((row[2]>row[3])==(not row[0]) and row[8]==int(not(row[0] or row[1])) for row in labels)
    (folder/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return states


if __name__=='__main__':
    if not __debug__: raise SystemExit('Use Python without -O')
    d=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'results'
    run(d)
    print((d/'summary.json').read_text())
