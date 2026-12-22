"""Build candidates.csv, candidates_shape_cut.csv and comparison/*.csv from the work folder ($ROMAN_LMC_DIR).
usage: ROMAN_LMC_DIR=work python3 make_release.py OUTDIR
Run after compare/{xm2,overlap,heldout,ogle_recall,periods_cmp,compl}.py and imagecheck/{grade,imgsum,grade_ext}.py."""
import os, sys, csv, json
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'compare'))
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import beta
from load import R, P, CD, cats

OUT = sys.argv[1]
J = lambda f: json.load(open(f))
C = J(R + 'p3/cat3.json')['cat']
main = [c for c in C if c['new'] and c['clean'] and c['eb_like']]        # "new" = not in the older catalogues
cut = [c for c in C if c['new'] and c['clean'] and not c['eb_like']]     # set aside by the shape cut
periods = J(R + 'p3/periods3_no1006.json')['stars']
grades = {int(k): v for k, v in J(P + 'grades.json').items()}
rand50 = set(J(R + 'p3/rand50_ids.json'))
O = cats()

def is_eb(k, x):
    c = x['cls']
    return ((k == 'vishnu' and c == 'eclipse_candidate') or (k == 'cao_ecl' and x.get('sky') == 'EB-like')
            or (k == 'cao_per' and c in ('EA', 'EW')) or k in ('bn_faint', 'bn_singles', 'kamat')
            or (k == 'scope' and c in ('EA', 'EB', 'EW')) or (k == 'bn_bright' and c in ('eclipse', 'partial', 'pair')))

def level(k, x):   # 3 eclipsing, 2 variable of another or no type, 1 only in an unvetted or rejected table
    if is_eb(k, x):
        return 3
    if (k in ('cao_dipA', 'cao_rej') or (k == 'scope' and x['cls'] in ('blend', 'ccd artifact'))
            or (k == 'cao_ecl' and str(x.get('sky')).startswith('Artifact'))):
        return 1
    return 2

# Kamat's star is one of the hard-coded single-star reports; keep it apart from BN's two
O['kamat'] = [x for x in O['singles'] if x['id'].startswith('ROUS')]
O['bn_singles'] = [x for x in O['singles'] if x['id'].startswith('BN')]
GROUPS = {'vishnu597': ['vishnu'], 'scope_ml': ['scope'],
          'cao_skydex': ['cao_ecl', 'cao_per', 'cao_dipA', 'cao_slow', 'cao_rej'],
          'bn': ['bn_faint', 'bn_bright', 'bn_ngc1916', 'bn_singles'], 'kamat': ['kamat']}
TREE = {k: cKDTree(np.array([[x['ra'] * CD, x['dec']] for x in L])) for k, L in O.items() if L}
WORD = {3: 'eclipsing', 2: 'other_variable', 1: 'unvetted_or_rejected', 0: 'no'}

def match(c):
    out = {}
    for name, keys in GROUPS.items():
        best, sep = 0, None
        for k in keys:
            if k not in TREE:
                continue
            d, j = TREE[k].query([c['ra'] * CD, c['dec']])
            if d * 3600 < 0.3:
                lv = level(k, O[k][j])
                sep = d * 3600 if sep is None else min(sep, d * 3600)
                best = max(best, lv)
        out[name] = (best, sep)
    return out

# Wang et al. 2025 (JWST) periodic variables, within 0.5"
W = []
rows_ = [l.rstrip('\n').split('\t') for l in open(P + 'dl_viz/J_ApJS_279_56.tsv') if l.strip() and l[0] != '#']
h = [x.strip() for x in rows_[0]]
for r in rows_[1:]:
    try:
        W.append((float(r[h.index('_RAJ2000')]) * CD, float(r[h.index('_DEJ2000')])))
    except (ValueError, IndexError):
        pass
TW = cKDTree(np.array(W))

def row(c, with_period):
    m = match(c)
    lv = max(v[0] for v in m.values())
    gold = not c['q']['A']['edge_min'] and not c['q']['B']['edge_min']
    r = dict(id=f"RLMC-{c['id']:04d}", ra_deg=f"{c['ra']:.6f}", dec_deg=f"{c['dec']:.6f}", f146_ab=f"{c['F146']:.2f}")
    r['class'] = 'gold' if gold else 'standard'
    for e in 'AB':
        r[f'depth_{e}'] = f"{c['dep' + e]:.3f}"
        r[f'snr_{e}'] = f"{c['snr' + e]:.1f}"
        r[f'dip_bjd_tdb_{e}'] = f"{c['t' + e]:.4f}"
    r['detector_A'], r['detector_B'] = c['det'], c['detB']
    if with_period:
        p = periods.get(str(c['id']))
        r['period_d'] = f"{p['P_best']:.5f}" if p and p['contrast'] >= 0.01 and p['P_best'] <= 1 else ''
        g = grades.get(c['id'])
        r['image_sample'] = '' if g is None else ('unlisted' if lv == 0 and c['id'] not in rand50 else 'random')
        for e in 'AB':
            u = (g or {}).get(e, {})
            r[f'image_{e}'] = '' if not u.get('real') else ('dip_seen' if u['real']['ok'] else 'not_seen')
            r[f'image_testable_{e}'] = '' if not u.get('inj') else ('yes' if u['inj']['ok'] else 'no')
        r['artefact_by_eye'] = 'yes' if c['id'] in (3154, 3565) else ''
    r['listed_anywhere'] = WORD[lv]
    for name, (v, sep) in m.items():
        r[f'in_{name}'] = WORD[v]
        r[f'sep_{name}_arcsec'] = '' if sep is None else f'{sep:.3f}'
    r['in_jwst_wang2025'] = 'yes' if TW.query([c['ra'] * CD, c['dec']])[0] * 3600 < 0.5 else 'no'
    return r

def write(name, rows):
    with open(os.path.join(OUT, name), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

write('candidates.csv', [row(c, True) for c in sorted(main, key=lambda c: c['id'])])
write('candidates_shape_cut.csv', [row(c, False) for c in sorted(cut, key=lambda c: c['id'])])

# ---- summary tables (counts only, no rows of anybody's list)
def table(name, header, rows):
    with open(os.path.join(OUT, 'comparison', name), 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)

def ci(k, n):
    return [f'{beta.ppf(.025, k + .5, n - k + .5) if k else 0:.2f}', f'{beta.ppf(.975, k + .5, n - k + .5) if k < n else 1:.2f}']

NM = {'vishnu': 'vishnu597', 'scope': 'scope_ml', 'cao': 'cao_skydex', 'bn': 'bn', 'ours': 'this_work'}
ov = J(P + 'overlap.json')
table('list_sizes.csv', ['list', 'stars_called_eclipsing'], [[NM[k], v] for k, v in ov['n'].items()])
table('number_of_lists_per_star.csv', ['lists_calling_it_eclipsing', 'stars'], list(ov['support'].items()))
pair = ov['pair_21_22.5_notOCVS']
table('agreement_f146_21_to_22.5.csv', ['row_list', 'n'] + ['fraction_also_in_' + NM[k] for k in NM],
      [[NM[a], pair[a]['n']] + ['' if a == b else f'{pair[a][b]:.2f}' for b in NM] for a in NM])
table('ogle_eclipsing_binaries_recovered.csv', ['list', 'recovered', 'of', 'P_below_1d', 'P_1_to_2d', 'P_2_to_4d', 'P_above_4d'],
      [[k, v['k'], v['n']] + [f'{a}/{b}' for a, b in v['byP']] for k, v in J(P + 'ogle_recall.json').items()])
im = J(P + 'img_summary.json')
lab = {'rand': 'all random candidates', 'rand50': 'original random 50', 'rand_bright': 'F146 < 22', 'rand_faint': 'F146 >= 22',
       'rand_gold': 'gold', 'rand_notgold': 'standard', 'unlisted16': 'the 16 in no list', 'ogle': 'known OGLE binaries'}
table('image_check_ours.csv', ['sample', 'n', 'dip_seen_either_window', 'dip_seen_both', 'both_ci95_low', 'both_ci95_high',
                               'artificial_dip_recovered_both', 'testable', 'testable_seen_both'],
      [[v_, im[k]['n'], im[k]['real']['any'], im[k]['real']['both'], *ci(im[k]['real']['both'], im[k]['n']),
        im[k]['inj']['both'], im[k]['testable'], im[k]['testable_both']] for k, v_ in lab.items()])
ge = J(P + 'grades_ext.json')
rows = []
for s in ('scope only', 'cao only', 'bn only', 'vishnu only', 'two', 'three or four'):
    q = [x for x in ge if x['stratum'] == s]
    k, n = sum(x['real'] for x in q), len(q)
    rows.append([s, n, k, *ci(k, n), sum(x['inj'] for x in q), sum(x['real'] for x in q if x['inj'])])
table('image_check_by_number_of_lists.csv', ['listed_in', 'n', 'dip_seen', 'ci95_low', 'ci95_high', 'testable', 'testable_seen'], rows)
table('periods_vs_published.csv', ['list', 'tolerance', 'n', 'same', 'half', 'double', 'agree_any', 'chance'],
      [[*k.rsplit('_', 1), v['n'], v['same'], v['half'], v['double'], v['fam'], f"{v['chance']:.3f}"] for k, v in J(P + 'periods_cmp.json').items()])
for fname, rows_csv in (('our_stars_in_each_list.csv', 'candidates.csv'), ('shape_cut_stars_in_each_list.csv', 'candidates_shape_cut.csv')):
    q = list(csv.DictReader(open(os.path.join(OUT, rows_csv))))
    table(fname, ['list', 'eclipsing', 'other_variable', 'unvetted_or_rejected', 'not_in_list', 'n'],
          [[k, *[sum(r['listed_anywhere' if k == 'any_list' else 'in_' + k] == w for r in q) for w in ('eclipsing', 'other_variable', 'unvetted_or_rejected', 'no')], len(q)]
           for k in (*GROUPS, 'any_list')])
