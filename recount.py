"""Second derivation of the bounds and the team results. Never imports exact.py."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
ARMS = ('shared', 'one_board', 'shared_random', 'solo', 'uniform')


def rows(path):
    with (ROOT / path).open(encoding='utf-8', newline='') as handle:
        yield from csv.DictReader(handle)


def independent_rates():
    """Group by control sample size and total extreme count, then split by sign."""
    rates = {}
    for size in range(86):
        for extreme in range(max(0, size - 77), min(8, size) + 1):
            if size in (0, 85):
                mean = weighted = None
            else:
                left = F(extreme, size)
                right = F(8 - extreme, 85 - size)
                mean = (left + right) / 2
                weighted = (13 * left + 10 * right) / 23
            for p in range(max(0, extreme - 5), min(extreme, 3) + 1):
                rates[p, extreme - p, size - extreme] = (mean, weighted)
    assert len(rates) == 1872
    assert sum(v[0] is None for v in rates.values()) == 2
    best = max(v[0] for v in rates.values() if v[0] is not None)
    assert best == F(13, 24)
    assert F(9, 10) - best == F(43, 120)
    return rates


def pct(rate):
    return f'{float(rate) * 100:.6f}'


def check_counts():
    rates = independent_rates()
    observed = {}
    summary = json.loads((ROOT / 'results/summary.json').read_text(encoding='utf-8'))
    y_target = F(21, 23)
    equal_target = F(9, 10)
    max_weighted = max(r[1] for r in rates.values() if r[1] is not None)
    assert summary['target_mix_gap_min_pp'] == pct(y_target - max_weighted)
    assert summary['empty_equal_gap_floor_pp'] == pct(equal_target - (1 + F(8, 85)) / 2)
    assert summary['empty_target_mix_gap_floor_pp'] == pct(y_target - (13 + 10 * F(8, 85)) / 23)
    assert summary['observed_rate_ratio'] == str(y_target / F(8, 85))
    for idx, r in enumerate(rows('results/allocations.csv')):
        t, y, p, m, other = (int(r[k]) for k in ('flip_T', 'flip_Y', 'p_T', 'm_T', 'other_T'))
        assert t in (0, 1) and y in (0, 1)
        assert idx == (((2 * t + y) * 4 + p) * 6 + m) * 78 + other
        assert int(r['controls_T']) == p + m + other == 85 - int(r['controls_Y'])
        paternal = (m if t else p) + (5 - m if y else 3 - p)
        assert int(r['control_paternal']) == paternal == 8 - int(r['control_maternal'])
        equal, weighted = rates[p, m, other]
        fields = ('equal_rate', 'equal_pct', 'equal_gap_pp', 'weighted_pct', 'weighted_gap_pp')
        expected = ('',) * 5 if equal is None else (
            str(equal), pct(equal), pct(equal_target - equal),
            pct(weighted), pct(y_target - weighted))
        assert tuple(r[k] for k in fields) == expected, idx
        observed[idx] = equal
    assert len(observed) == 7488
    assert sum(v == F(13, 24) for v in observed.values()) == 16
    for r in rows('results/parents.csv'):
        margin = 13 * (1 - 2 * int(r['flip_T'])) + 6 * (1 - 2 * int(r['flip_Y']))
        p = (21 + margin) // 2
        assert p == int(r['paternal']) == 21 - int(r['maternal'])
        assert int(r['passes_both']) == (5 * p >= 2 * 23 and p >= 5 * (21 - p))
    return observed


def check_teams(rates):
    """Team sets retain only distinct numerical outcomes, including the common start."""
    sets = defaultdict(dict)
    start = (1 * 6 + 2) * 78 + 38   # (0, 0, 1, 2, 38)
    for row in rows('workbench/team_sets.csv'):
        arm = row['condition']
        pair = int(row['pair'])
        ids = list(map(int, row['allocation_ids'].split()))
        assert ids == sorted(set(ids))
        assert start in ids and 1 <= len(ids) <= 193 and ids[0] >= 0 and ids[-1] < len(rates)
        assert arm in ARMS and pair not in sets[arm]
        sets[arm][pair] = set(ids)
    assert set(sets) == set(ARMS)
    winners = {k for k, rate in rates.items() if rate == F(13, 24)}
    with TemporaryDirectory() as temp:
        dest = Path(temp) / 'summary.csv'
        with dest.open('w', encoding='utf-8', newline='') as handle:
            out = csv.writer(handle, lineterminator='\n')
            out.writerow(['condition', 'runs', 'combined_states', 'mean_states',
                          'all_four_orientations', 'reached_max_control'])
            for arm in ARMS:
                assert set(sets[arm]) == set(range(192))
                trials = list(sets[arm].values())
                all_four = sum(len({s // 1872 for s in trial}) == 4 for trial in trials)
                hits = sum(bool(trial & winners) for trial in trials)
                n = len(trials)
                out.writerow([arm, n, len(set.union(*trials)),
                              f'{sum(map(len, trials)) / n:.3f}', all_four, hits])
        assert dest.read_bytes() == (ROOT / 'workbench/summary.csv').read_bytes()
        print(dest.read_text(encoding='utf-8').rstrip())


def check():
    if not __debug__:
        raise SystemExit('Run Python without -O')
    rates = check_counts()
    check_teams(rates)
    print('PASS. Independent rates, 7,488 rows and 960 team outcome sets.')


if __name__ == '__main__':
    check()
