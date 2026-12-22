"""Recompute the numbers reported for the linearized Cahn-Hilliard example.

Run from any folder:  python3 scripts/ch_only/ch_numbers.py
Reads the three files in data/, prints every number, and writes ch_numbers.json next to this file.
"""
import csv, json, math, os, statistics
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DATA = os.path.join(ROOT, 'data')
TOLS = ['1e-02', '1e-04', '1e-06', '1e-08', '1e-12']

rows = list(csv.DictReader(open(os.path.join(DATA, 'RESULTS_SURROGATE_BNB_PDE.csv'))))
scales = {r['source']: float(r['Af_numerical_reference'])
          for r in csv.DictReader(open(os.path.join(DATA, 'field-scale-20261103', 'TARGET_SCALES.csv')))}
sub = {r['case']: r for r in csv.DictReader(open(os.path.join(
    DATA, 'sub-comparison-20261105', 'independent-evidence', 'CASE_METRICS.csv'))) if r['route'] == 'analytic'}


def F(x):
    return float(x)


def method_cols(r, m):
    """(lower, upper, width, B, covers) for method key m."""
    return (F(r[m + '_lower']), F(r[m + '_upper']), F(r[m + '_width']), F(r[m + '_B']), r[m + '_covers'] == 'True')


METHODS = [('B2', 'B2')] + [('SD', 'B2+DS')]
for t in TOLS:
    METHODS += [('BNB_' + t, 'B&B(%s)' % t), ('BNBcapSD_' + t, 'DS cap B&B(%s)' % t)]


def summary(sel, label):
    out = {}
    for key, name in METHODS:
        w = [F(r[key + '_width']) for r in sel]
        wb2 = [F(r['B2_width']) for r in sel]
        E = [F(r['E_star']) for r in sel]
        B = [F(r[key + '_B']) for r in sel]
        dw = [100 * (1 - a / b) for a, b in zip(w, wb2)]
        dw512 = [100 * (1 - F(r[key + '_width']) / F(r['B2_width'])) for r in sel if r['n'] == '512']
        out[name] = dict(
            coverage='%d/%d' % (sum(r[key + '_covers'] == 'True' for r in sel), len(sel)),
            narrower_than_B2='%d/%d' % (sum(a < b for a, b in zip(w, wb2)), len(sel)),
            median_dw_pct=statistics.median(dw),
            median_dw512_pct=statistics.median(dw512) if dw512 else None,
            median_w_over_Df=statistics.median([a / scales[r['source']] for a, r in zip(w, sel)]),
            median_w_over_E=statistics.median([a / e for a, e in zip(w, E)]),
            median_B_over_E=statistics.median([b / e for b, e in zip(B, E)]),
            B_over_E_le_10='%d/%d' % (sum(b / e <= 10 for b, e in zip(B, E)), len(sel)),
        )
        if key.startswith('BNB_'):
            at512 = [r for r in sel if r['n'] == '512']
            out[name]['DS_narrower_at_512'] = '%d/%d' % (
                sum(F(r['SD_width']) < F(r[key + '_width']) for r in at512), len(at512))
    return out


analytic = [r for r in rows if r['route'] == 'analytic']

# ---- C-H only ------------------------------------------------------------------------------------
ch = sorted([r for r in analytic if r['source'] == 'spinodal'], key=lambda r: (int(r['p']), int(r['n'])))
assert len(ch) == 10
res = dict(source='spinodal (linearized Cahn-Hilliard, 18 modes)', Delta_f=scales['spinodal'], configs=[])
for r in ch:
    n, p = int(r['n']), int(r['p'])
    N = n * n
    c = dict(n=n, p=p, N=N, E_star=F(r['E_star']), e_lower=F(r['e_lower']), e_upper=F(r['e_upper']),
             ref_width=F(r['e_upper']) - F(r['e_lower']),
             ref_rel_width=(F(r['e_upper']) - F(r['e_lower'])) / F(r['E_star']),
             A_P=int(r['active_fit']), A_f=int(r['active_source']))
    for key, name in METHODS:
        lo, up, w, B, cov = method_cols(r, key)
        c[name] = dict(lower=lo, upper=up, width=w, B=B, covers=cov, w_over_E=w / c['E_star'], B_over_E=B / c['E_star'])
    c['ratio_B2_DS'] = c['B2']['width'] / c['B2+DS']['width']
    c['dw_DS_pct'] = 100 * (1 - c['B2+DS']['width'] / c['B2']['width'])
    c['B_DS_vs_B2'] = ('smaller' if c['B2+DS']['B'] < c['B2']['B'] else 'equal' if c['B2+DS']['B'] == c['B2']['B'] else 'larger')
    for t in TOLS:
        c['boxes_beyond_mesh_' + t] = int(r['boxes_P_' + t]) + int(r['boxes_f_' + t]) - 2 * N
        c['boxes_total_' + t] = int(r['boxes_P_' + t]) + int(r['boxes_f_' + t])
        c['status_' + t] = r['status_' + t]
        c['refined_' + t] = int(r['boxes_P_' + t]) > N or int(r['boxes_f_' + t]) > N
    s = sub[r['case']]
    rl, ru = Fraction(s['sub_lower']), Fraction(s['sub_upper'])
    c['root_bracket'] = dict(lower=float(rl), upper=float(ru), width=float(ru - rl),
                             equals_B2=abs(float(ru - rl) - c['B2']['width']) <= 1e-15 * c['B2']['width'],
                             DS_relation=s['width_relation'], B_relation=s['B_relation'])
    res['configs'].append(c)

for p in (2, 3):
    cs = [c for c in res['configs'] if c['p'] == p]
    res['rates_p%d' % p] = dict(
        DS=[math.log2(a['B2+DS']['width'] / b['B2+DS']['width']) for a, b in zip(cs, cs[1:])],
        B2=[math.log2(a['B2']['width'] / b['B2']['width']) for a, b in zip(cs, cs[1:])],
        E=[math.log2(a['E_star'] / b['E_star']) for a, b in zip(cs, cs[1:])],
        B_DS=[math.log2(a['B2+DS']['B'] / b['B2+DS']['B']) for a, b in zip(cs, cs[1:])])
    res['ratios_p%d' % p] = [c['ratio_B2_DS'] for c in cs]
    res['dw_p%d' % p] = [c['dw_DS_pct'] for c in cs]
    res['B_equal_count_p%d' % p] = sum(c['B_DS_vs_B2'] == 'equal' for c in cs)

res['summary'] = summary(ch, 'ch')
cfg = res['configs']
res['max_boxes_beyond_mesh_1e-06_1e-08'] = max(max(c['boxes_beyond_mesh_1e-06'], c['boxes_beyond_mesh_1e-08']) for c in cfg)
res['min_boxes_beyond_mesh_1e-06_1e-08'] = min(min(c['boxes_beyond_mesh_1e-06'], c['boxes_beyond_mesh_1e-08']) for c in cfg)
res['max_boxes_total_1e-12'] = max(c['boxes_total_1e-12'] for c in cfg)
res['capped_1e-12'] = sum('box_cap' in c['status_1e-12'] for c in cfg)
res['max_retained_union_bound'] = max(c['A_P'] + c['A_f'] for c in cfg)
res['max_ref_rel_width'] = max(c['ref_rel_width'] for c in cfg)
res['median_ref_rel_width'] = statistics.median(c['ref_rel_width'] for c in cfg)
res['status_table'] = {t: dict(both_converged=sum(c['status_' + t] == 'converged/converged' for c in cfg),
                               capped=sum('box_cap' in c['status_' + t] for c in cfg),
                               refined=sum(c['refined_' + t] for c in cfg),
                               max_boxes=max(c['boxes_total_' + t] for c in cfg)) for t in TOLS}
res['root_equals_B2'] = sum(c['root_bracket']['equals_B2'] for c in cfg)
res['DS_vs_root'] = {k: sum(c['root_bracket']['DS_relation'] == k for c in cfg) for k in ('win', 'tie', 'loss')}
res['B_vs_root'] = {k: sum(c['root_bracket']['B_relation'] == k for c in cfg) for k in ('win', 'tie', 'loss')}
res['hybrid_vs_root_all'] = {t: sum(c['DS cap B&B(%s)' % t]['width'] <= c['root_bracket']['width'] for c in cfg) for t in TOLS}
# grids on which B&B is narrower than DS (p = 2 and p = 3)
for t in ('1e-06', '1e-08', '1e-12'):
    for p in (2, 3):
        res['BnB_narrower_than_DS_n_%s_p%d' % (t, p)] = [c['n'] for c in cfg if c['p'] == p and c['B&B(%s)' % t]['width'] < c['B2+DS']['width']]

Df = res['Delta_f']
for name in ('B2', 'B2+DS'):
    res['B_over_Df_le_1_' + name] = sum(c[name]['B'] / Df <= 1 for c in cfg)
    res['B_over_Df_le_0.01_' + name] = sum(c[name]['B'] / Df <= 0.01 for c in cfg)
    res['max_B_over_Df_' + name] = max(c[name]['B'] / Df for c in cfg)
for p in (2, 3):
    red = [100 * (1 - c['B2+DS']['B'] / c['B2']['B']) for c in cfg if c['p'] == p]
    res['B_reduction_pct_p%d' % p] = red
    res['median_B_reduction_pct_p%d' % p] = statistics.median(red)

json.dump(res, open(os.path.join(HERE, 'ch_numbers.json'), 'w'), indent=1)
for k in sorted(x for x in res if x.startswith(('B_over_Df', 'max_B_over_Df', 'B_reduction', 'median_B_reduction'))):
    print(k, res[k])

# ---- printout ------------------------------------------------------------------------------------
print('\nC-H per configuration:')
print('  p   n   E*         wB2        wDS        ratio  dw%    wBnB6      wBnB8      wBnB12     (AP,Af) B: DS vs B2  beyond6 beyond8 status12')
for c in cfg:
    print('  %d %4d  %.3e  %.3e  %.3e  %5.2f  %5.1f  %.3e  %.3e  %.3e  (%d,%d)  %s  %d %d %s'
          % (c['p'], c['n'], c['E_star'], c['B2']['width'], c['B2+DS']['width'], c['ratio_B2_DS'], c['dw_DS_pct'],
             c['B&B(1e-06)']['width'], c['B&B(1e-08)']['width'], c['B&B(1e-12)']['width'], c['A_P'], c['A_f'],
             c['B_DS_vs_B2'], c['boxes_beyond_mesh_1e-06'], c['boxes_beyond_mesh_1e-08'], c['status_1e-12']))
for p in (2, 3):
    print('rates p=%d' % p, {k: ['%.2f' % v for v in vs] for k, vs in res['rates_p%d' % p].items()})
    print('ratios p=%d' % p, ['%.2f' % v for v in res['ratios_p%d' % p]], 'dw%', ['%.1f' % v for v in res['dw_p%d' % p]],
          'B equal count', res['B_equal_count_p%d' % p])
print('\nC-H summary (10 configurations):')
for name, c in res['summary'].items():
    print('  %-22s %s' % (name, {k: (('%.4g' % v) if isinstance(v, float) else v) for k, v in c.items()}))
for k in ['Delta_f', 'max_boxes_beyond_mesh_1e-06_1e-08', 'min_boxes_beyond_mesh_1e-06_1e-08', 'max_boxes_total_1e-12',
          'capped_1e-12', 'max_retained_union_bound', 'max_ref_rel_width', 'median_ref_rel_width', 'status_table',
          'root_equals_B2', 'DS_vs_root', 'B_vs_root', 'hybrid_vs_root_all']:
    print(k, res[k])
for k in sorted(x for x in res if x.startswith('BnB_narrower')):
    print(k, res[k])
c = [x for x in cfg if x['n'] == 512 and x['p'] == 2][0]
print('\nn=512, p=2 endpoints (x1e-9):')
print('  ref   [%.7f, %.7f]  width %.3e' % (c['e_lower'] * 1e9, c['e_upper'] * 1e9, c['ref_width']))
print('  B2    [%.7f, %.7f]' % (c['B2']['lower'] * 1e9, c['B2']['upper'] * 1e9))
print('  DS    [%.7f, %.7f]' % (c['B2+DS']['lower'] * 1e9, c['B2+DS']['upper'] * 1e9))
print('  B(B2)/E* %.3f  B(DS)/E* %.3f' % (c['B2']['B_over_E'], c['B2+DS']['B_over_E']))
