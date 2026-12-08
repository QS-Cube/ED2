#!/usr/bin/env python3
"""Validate the retained job-31789 tables; no native solver or raw archive replay."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median

VP = Path(__file__).resolve().parents[2] / 'docs' / 'vp'
LANES = ('coverage-0', 'coverage-1of8', 'coverage-1of4', 'coverage-1of2',
         'coverage-3of4', 'coverage-full', 'padded-plus-csr',
         'padded-then-release', 'direct-two-pass', 'direct-spool')
CACHED = (0, 2964, 5929, 11859, 17789, 23719, 23719, 23719, 23719, 23719)
D = 23719


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def finite(row, key):
    x = float(row[key])
    require(math.isfinite(x), 'nonfinite ' + key)
    return x


def validate(vp):
    data = vp / 'data'
    receipt = json.loads((data / 'wkdim-31789-validation.json').read_text())
    require(receipt['schema'] == 'ed2-wkdim-reviewed-evidence-v1'
            and receipt['status'] == 'PASS' and receipt['job'] == '31789.jpmjpr1911',
            'incorrect evidence identity')
    names = {'data/wkdim-31789-trials.csv', 'data/wkdim-31789-hx-blocks.csv',
             'data/wkdim-31789-summary.csv', 'wkdim_31789_coverage.svg',
             'wkdim_31789_full_cache.svg'}
    require(set(receipt['file_sha256']) == names, 'wrong retained-file inventory')
    for name, digest in receipt['file_sha256'].items():
        require(hashlib.sha256((vp / name).read_bytes()).hexdigest() == digest,
                'retained-file digest mismatch: ' + name)
    trials = rows(data / 'wkdim-31789-trials.csv')
    blocks = rows(data / 'wkdim-31789-hx-blocks.csv')
    summary = rows(data / 'wkdim-31789-summary.csv')
    expected = {(lane, rep) for lane in LANES for rep in (1, 2, 3)}
    key = lambda r: (r['lane'], int(r['repetition']))
    t = {key(r): r for r in trials}
    require(len(trials) == len(t) == 30 and set(t) == expected, 'trial coverage')
    b = {(key(r), int(r['block'])): r for r in blocks}
    require(len(blocks) == len(b) == 90 and set(b) == {(k, i) for k in expected for i in (1, 2, 3)},
            'block coverage')
    s = {r['lane']: r for r in summary}
    require(len(summary) == len(s) == 10 and set(s) == set(LANES), 'summary coverage')
    for rep in (1, 2, 3):
        require({int(t[lane, rep]['order']) for lane in LANES} == set(range(1, 11)), 'run order')
    metrics = ('setup_s', 'basis_s', 'cache_s', 'solve_s', 'core_s', 'trial_elapsed_s', 'hx_s', 'rss_mib')
    for (lane, rep), r in t.items():
        index = LANES.index(lane)
        cached = CACHED[index]
        csr = 449581 if index >= 6 else 0
        payload = (400 * cached if index <= 6 else 0) + (8 * (D + 1) + 20 * csr if csr else 0)
        for k, value in (('seed', 202612 + rep), ('dimension', D), ('steps', 165),
                         ('solve_hx_derived', 331), ('cached', cached),
                         ('wk_dim', cached if index < 5 else -1), ('csr_records', csr),
                         ('cache_payload_bytes', payload), ('spool_bytes', 20 * csr if index == 9 else 0)):
            require(int(r[k]) == value, lane + ': ' + k)
        require(r['status'] == 'PASS' and 0 <= finite(r, 'residual') <= 1e-6
                and abs(finite(r, 'e') - 736.7224213680655) <= 1e-7
                and abs(finite(r, 'e') - finite(r, 'rayleigh')) <= 1e-8
                and abs(finite(r, 'norm') - 1) <= 1e-10
                and 0 <= finite(r, 'uniform_error') <= 2e-10
                and 0 <= finite(r, 'hx_delta') <= receipt['max_hx_delta'], 'physics record')
        require(all(finite(r, k) > 0 for k in metrics)
                and sum(finite(r, k) for k in metrics[:4]) <= finite(r, 'core_s') + 1e-6
                and finite(r, 'core_s') <= finite(r, 'trial_elapsed_s'), 'timing scope')
        br = [b[((lane, rep), i)] for i in (1, 2, 3)]
        require(len({int(x['repetitions']) for x in br}) == 1, 'block repetitions')
        values = []
        for x in br:
            n = int(x['repetitions'])
            duration = finite(x, 'seconds')
            require(n > 0 and duration >= .2, 'short/invalid timing block')
            value = duration / n
            require(value == finite(x, 'seconds_per_action'), 'block mean mismatch')
            values.append(value)
        require(median(values) == finite(r, 'hx_s'), 'trial Hx median mismatch')
    for lane in LANES:
        g = [t[lane, rep] for rep in (1, 2, 3)]
        ref = 'coverage-0' if lane.startswith('coverage-') else 'coverage-full'
        z = s[lane]
        require(z['baseline'] == ref and int(z['n']) == 3, 'paired baseline')
        for k in ('cached', 'cache_payload_bytes', 'csr_records', 'spool_bytes'):
            require(all(int(r[k]) == int(z[k]) for r in g), 'summary ' + k)
        require(finite(z, 'cache_fraction') == int(z['cached']) / D, 'coverage fraction')
        checks = {k: [finite(r, k) for r in g] for k in metrics}
        for kind in ('hx', 'core'):
            k = kind + '_s'
            checks[kind + '_speedup'] = [finite(t[ref, rep], k) / finite(t[lane, rep], k) for rep in (1, 2, 3)]
        for k, values in checks.items():
            for name, statistic in (('median', median), ('min', min), ('max', max)):
                require(finite(z, k + '_' + name) == statistic(values), 'summary mismatch: ' + lane + ' ' + k)
        require(finite(z, 'max_residual') == max(finite(r, 'residual') for r in g), 'residual summary')
    require(max(finite(r, 'residual') for r in trials) == receipt['max_residual']
            and max(finite(r, 'e') for r in trials) - min(finite(r, 'e') for r in trials) == receipt['energy_span']
            and max(abs(finite(r, 'e') - finite(r, 'rayleigh')) for r in trials) == receipt['max_rayleigh_delta']
            and min(finite(r, 'seconds') for r in blocks) == receipt['min_block_s']
            and max(finite(r, 'seconds') for r in blocks) == receipt['max_block_s'], 'receipt numerical aggregates')
    return s


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--vp', type=Path, default=VP)
    args = p.parse_args()
    s = validate(args.vp)
    print('ED2_WKDIM_31789_TABLES_PASS: 30 trials, 90 blocks, 10 conditions; paired Hx/core = {:.6f}/{:.6f}'.format(
        float(s['coverage-full']['hx_speedup_median']), float(s['coverage-full']['core_speedup_median'])))


if __name__ == '__main__':
    main()
