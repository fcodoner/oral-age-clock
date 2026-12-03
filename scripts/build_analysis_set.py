#!/usr/bin/env python3
"""
Phase 1: build the verified analysis set for the salivary age-clock reanalysis.

Reads  : metadata/FINAL_sample_set_M1.tsv   (harvest, incl. all_attributes)
         features/sample_metadata.tsv       (cohort, region, route, age, class)
Writes : features/analysis_set_<mode>.tsv   one per TRIAD_ES mode
         features/inclusion_audit.tsv       every sample, every decision, with reason
         features/criteria_coverage.tsv     which criteria could be evaluated, per cohort

Principle: a sample is healthy only if the deposited record positively says so.
Absence of a disease flag is not evidence of health.

Francisco M. Codoner, IATA-CSIC. ORCID 0000-0003-3671-8148
"""
import csv, collections, re, sys, os

csv.field_size_limit(10 ** 7)
MIN_N = 40                      # fixed minimum samples per fold
SPAN_GRID = [20, 25, 30, 35, 38, 39, 40, 45, 50]   # reported sensitivity curve
MIN_AGE = 18

# ---------------------------------------------------------------- helpers
def kv(s):
    d = {}
    for part in (s or '').split(' | '):
        if '=' in part:
            k, v = part.split('=', 1)
            d[k.strip().lower()] = v.strip()
    return d

SITE_FIELDS = ['env_medium', 'host_body_product', 'host_tissue_sampled', 'isolation_source',
               'tissue', 'env_material', 'env_local_scale', 'sample_type', 'host_body_site',
               'host_body_habitat', 'x_body_site',
               # empo_* catch non-biological controls: USA_48040 contains sterile water blanks
               'empo_1', 'empo_2', 'empo_3', 'sample_site']
SITE_OK  = re.compile(r'saliva|mouth|oral|rinse|gargle', re.I)
SITE_BAD = re.compile(r'tongue|skin|plaque|subgingival|buccal|stool|fecal|faecal|nasal|blank|water', re.I)

def body_site(b, a):
    """-> (verdict, evidence). verdict in {ok, reject, unknown}"""
    seen = []
    for f in SITE_FIELDS:
        v = a.get(f) or (b.get(f) if f in b else '')
        if v: seen.append(f + '=' + v)
    blob = ' '.join(seen)
    if not blob:
        return 'unknown', 'no body-site field in record'
    if SITE_BAD.search(blob):
        return 'reject', SITE_BAD.search(blob).group(0) + ' in ' + blob[:90]
    if SITE_OK.search(blob):
        return 'ok', blob[:90]
    return 'unknown', blob[:90]

SUBJ_FIELDS = ['host_subject_id', 'host subject id', 'subject_id', 'participant_id',
               'volunteer', 'subjectid', 'study_subjectid', 'sampleid', 'isolate', 'aliquot']

def subject(c, b, a):
    """Explicit per-cohort subject identity. None means one sample per subject already."""
    al = (b.get('sample_alias') or '')
    if c == 'JAPAN_17623':
        return a.get('host_subject_id', al).rsplit('-', 1)[0]
    if c == 'USA_48040':
        m = re.match(r'(\d+)', a.get('host_subject_id', ''))
        return m.group(1) if m else al
    if c == 'USA_27304':
        return 'DROP' if a.get('timepoint') not in ('1', '') else None
    if c == 'ANTARCTIC_19274':
        m = re.search(r'of\s+(\S+)$', a.get('aliquot', ''))
        return m.group(1) if m else al
    if c == 'JAPAN_11746':
        return a.get('host_subject_id', al)
    return None

# ---------------------------------------------------------------- health rules
# Each returns (status, condition, evidence_field).
# status: healthy | disease | unresolved | exclude
def health(c, b, a, label):
    t  = (b.get('sample_title') or '').strip()
    al = (b.get('sample_alias') or '').strip()
    hs = (b.get('health_status_raw') or '').strip()

    # --- cohorts excluded as a whole, with the reason
    WHOLE = {
        'AGP_ORAL':    'tongue swab, not saliva; 11 LabControl blanks; subset_healthy false for 106 of 441',
        'SLL2_ES':     'chronic-disorder flags never applied; source study reports disorders as the largest compositional factor',
        'JAPAN_25734': 'oral cancer study; no case-control field in the deposited record',
        'USA_12320':   'COVID-19 severity study; no severity field in the deposited record',
        'ISRAEL_38062': 'every participant an allogeneic HSCT recipient; 133 of 181 with graded oral mucositis',
        'CHINA_48248': 'orthodontic patients under active appliance treatment',
        'SUN20_CN':    'five study arms (Health, P, T2DM, DAP, Met); only the H arm is healthy and it is below the size rule',
        'YU20_CN':     'four undecoded alias groups (U, NE, C, E) with a 10-level replicate key; healthy arm cannot be established',
    }
    if c in WHOLE:
        return 'exclude', '', WHOLE[c]

    # --- health positively readable from a deposited field
    if c == 'LEE17_CN':
        return ('healthy', '', 'health_status_raw=' + hs) if 'Healthy Control' in hs \
               else ('disease', 'OSCC' if 'OSCC' in hs else 'precancerous lesion', 'health_status_raw=' + hs)
    if c == 'USA_74379':
        return ('healthy', '', 'host_disease=' + a.get('host_disease', hs)) \
               if a.get('host_disease', hs) in ('CON', 'Control') \
               else ('disease', 'GERD', 'host_disease=' + a.get('host_disease', hs))
    if c == 'KUMPITSCH20_EU':
        v = a.get('nose/mouth/teeth/throat disorder', '')
        return ('healthy', '', 'disorder=' + v) if v == 'healthy' else ('disease', 'OSCC', 'disorder=' + v)
    if c == 'CHEN18_US':
        v = a.get('diseased', '')
        return ('healthy', '', 'Diseased=' + v) if v == 'n' else ('disease', 'oral disease, unspecified', 'Diseased=' + v)
    if c == 'HIJAZI20_EU':
        v = a.get('host_disease', '')
        if 'healthy' in v.lower(): return 'healthy', '', 'host_disease=' + v
        return 'disease', ('oral lichen planus' if 'lichen' in v.lower() else v), 'host_disease=' + v
    if c == 'WANG16_CN':
        v = a.get('host_disease', '')
        return ('healthy', '', 'host_disease=' + v) if v == 'healthy' \
               else ('disease', 'oral lichen planus', 'host_disease=' + v)
    if c == 'WANG20_CN':
        v = a.get('tissue', '')
        return ('healthy', '', 'tissue=' + v) if v == 'HC saliva' \
               else ('disease', 'oral lichen planus', 'tissue=' + v)
    if c == 'SOHAIL19_QA':
        v = a.get('experimental_factor', '')
        return ('healthy', '', 'experimental_factor=' + v) if v == 'Control' \
               else ('disease', 'type 2 diabetes', 'experimental_factor=' + v)
    if c == 'TAIWAN_39064':
        if al.startswith('Normal'): return 'healthy', '', 'alias=' + al
        return 'disease', ('OSCC' if al.startswith('OSCC') else 'oral verrucous hyperplasia'), 'alias=' + al
    if c == 'TAIWAN_37501':
        return 'disease', ('OSCC' if al.startswith('SCC') else 'oral submucous fibrosis'), 'alias=' + al
    if c == 'WOLF17_EU':
        return ('healthy', '', 'alias=' + al) if al.startswith('H_') else ('disease', 'OSCC', 'alias=' + al)
    if c == 'RELVAS21_EU':
        g = a.get('grades_global_oral_health', '')
        return ('healthy', '', g) if g.endswith('_0') else ('disease', 'oral health ' + g, g)
    if c == 'USA_30897':
        v = a.get('study_hivstatus', '')
        return ('healthy', '', 'Study_HIVStatus=' + v) if v == 'HIVneg' else ('disease', 'HIV', 'Study_HIVStatus=' + v)
    if c == 'NETHERLAN_46654':
        v = a.get('condition', '')
        return ('healthy', '', 'condition=' + v) if v == 'healthy' else ('unresolved', '', 'condition=' + v)
    if c == 'SOUTHKORE_13236':
        return ('healthy', '', 'sample_title=' + t) if t == 'Control' else ('disease', 'HNSCC', 'sample_title=' + t)
    if c == 'JAPAN_10651':
        nm = a.get('sample name', al)
        if nm.startswith('IgAN'): return 'disease', 'IgA nephropathy', 'sample name=' + nm
        if nm.startswith('CT-'):  return 'disease', 'chronic tonsillitis', 'sample name=' + nm
        return 'healthy', '', 'sample name=' + nm
    if c == 'JAPAN_10985':
        return 'disease', 'ulcerative colitis', 'sample_title=' + t
    if c == 'SPAIN_83278':
        g = a.get('group', ''); pd = a.get('periodontal.dx', '')
        if g == 'SS':  return 'disease', "Sjogren's syndrome", f'Group={g} Periodontal.DX={pd}'
        if pd not in ('0', ''): return 'disease', 'periodontal diagnosis ' + pd, f'Group={g} Periodontal.DX={pd}'
        return 'healthy', '', f'Group={g} Periodontal.DX={pd}'
    if c == 'TIAN17_US':
        if al.startswith('HC'): return 'healthy', '', 'alias=' + al
        pre = re.match(r'[A-Za-z]+', al)
        return 'disease', 'Crohn/GI arm ' + (pre.group(0) if pre else al), 'alias=' + al
    if c == 'LINDHEIM16_EU':
        iso = a.get('isolate', al)
        return ('healthy', '', 'isolate=' + iso) if iso.startswith('C') else ('disease', 'PCOS patient arm', 'isolate=' + iso)
    if c == 'USA_39492':
        pi = a.get('perio__index', ''); de = a.get('dentate', '')
        if pi == 'Yes': return 'disease', 'positive periodontal index', f'perio__index={pi}'
        if de == 'No':  return 'disease', 'edentulous', f'dentate={de}'
        if pi == 'No':  return 'healthy', '', f'perio__index={pi} dentate={de}'
        return 'unresolved', '', f'perio__index={pi} dentate={de}'
    if c == 'CHINA_43872':
        return 'healthy', '', 'isolate=' + a.get('isolate', al) + ' (healthy-donor arm)'
    if c == 'TRIAD_ES':
        return 'triad', '', 'alias=' + al + ' (group key pending from authors)'
    if c in ('SPAIN_74796', 'PORTUGAL_74247'):
        return (('healthy', '', 'source label, not verifiable from the deposited record')
                if label != 'periodontitis'
                else ('disease', 'periodontitis', 'source label, not verifiable from the deposited record'))

    # --- grade B: no per-sample field, but the source study has no disease arm at all
    NO_DISEASE_ARM = {
        'ANTARCTIC_19274': 'Antarctic expedition members; no disease arm in the source study',
        'CHAUDHARI20_IN':  'village population survey; no disease arm',
        'INDIA_36346':     'high-altitude population study; no disease arm',
        'CHINA_41273':     'male salivary survey; no disease arm',
        'USA_27304':       'salivary amylase copy-number study; no disease arm',
        'USA_29169':       'measurement-standards study; no disease arm',
        'USA_48040':       'collection-method study; no disease arm',
        'JAPAN_11746':     'preservation-temperature study; no disease arm',
        'JAPAN_17623':     'parent-child transmission study; no disease arm',
        'ZHU20_CN':        'no disease arm in the source study',
        'ZHU20_CN_2':      'no disease arm in the source study',
    }
    if c in NO_DISEASE_ARM:
        return 'healthy_B', '', NO_DISEASE_ARM[c]

    # --- no positive evidence either way
    return 'unresolved', '', 'no health field in the deposited record'


# ---------------------------------------------------------------- load
def load(path, key=None):
    with open(path, encoding='utf-8', errors='replace') as f:
        rd = csv.DictReader(f, delimiter='\t')
        rows = list(rd)
        return (rows, rd.fieldnames) if key is None else ({r[key]: r for r in rows}, rd.fieldnames)

for p in ('metadata/FINAL_sample_set_M1.tsv', 'features/sample_metadata.tsv'):
    if not os.path.exists(p):
        sys.exit('missing ' + p + ' (run from the project root)')

# everything new lands under reanalysis/ so the original analysis is untouched
OUT = 'reanalysis/data'
for p in (OUT, 'reanalysis/results', 'reanalysis/figures', 'reanalysis/scripts'):
    os.makedirs(p, exist_ok=True)
print('outputs -> reanalysis/   (nothing outside it is written)\n')

HARVEST, _ = load('metadata/FINAL_sample_set_M1.tsv', key='run_accession')
SM, SMCOLS = load('features/sample_metadata.tsv')
print(f'harvest {len(HARVEST)} rows, current analysis set {len(SM)} rows\n')

# ---------------------------------------------------------------- decide
DEC = []
for r in SM:
    run = r['run_accession']; c = r['cohort_id']
    b = HARVEST.get(run)
    a = kv(b.get('all_attributes')) if b else {}
    d = dict(r)
    d['status'], d['condition'], d['health_evidence'] = (
        health(c, b, a, (r.get('label') or '').strip()) if b
        else ('unresolved', '', 'no harvest row'))
    d['site'], d['site_evidence'] = body_site(b, a) if b else ('unknown', 'no harvest row')
    d['subject_key'] = subject(c, b, a) if b else None
    DEC.append(d)

# ---------------------------------------------------------------- criteria coverage
with open(f'{OUT}/criteria_coverage.tsv', 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['cohort', 'n', 'health_positively_established', 'body_site_verified',
                'age_present', 'subject_id_present', 'systemic_fields_present'])
    for c in sorted({d['cohort_id'] for d in DEC}):
        rs = [d for d in DEC if d['cohort_id'] == c]
        b0 = HARVEST.get(rs[0]['run_accession'], {})
        a0 = kv(b0.get('all_attributes'))
        w.writerow([c, len(rs),
            'yes' if rs[0]['status'] in ('healthy', 'disease') else 'no',
            'yes' if rs[0]['site'] == 'ok' else ('rejected' if rs[0]['site'] == 'reject' else 'no'),
            sum(1 for d in rs if d['age'] not in ('', 'NA', None)),
            'yes' if any(s in a0 for s in SUBJ_FIELDS) else 'no',
            'yes' if any(k in a0 for k in ('ibd', 'diabetes', 'antibiotic_history', 'pregnant')) else 'no'])

# ---------------------------------------------------------------- build per mode
AUDIT = []
for GRADE_AB, mode in [(g, m + ('_AB' if g else '_A'))
                       for g in (False, True)
                       for m in ('triad_all', 'triad_controls_only', 'triad_excluded')]:
    seen = collections.defaultdict(set); keep = []
    for d in DEC:
        c = d['cohort_id']; why = None; st = d['status']
        if st == 'triad':
            if mode.startswith('triad_excluded'):
                why = 'TRIAD_ES excluded in this mode'
            elif mode.startswith('triad_controls_only'):
                why = 'TRIAD_ES control list not yet available'
            else:
                st = 'healthy'
        d['grade'] = 'A' if st in ('healthy', 'disease') else ('B' if st == 'healthy_B' else '-')
        if st == 'healthy_B':
            st = 'healthy' if GRADE_AB else 'unresolved'
            if not GRADE_AB: d['health_evidence'] = 'grade B evidence, excluded from the grade-A corpus'
        if why is None:
            if st == 'exclude':     why = 'cohort excluded: ' + d['health_evidence']
            elif st == 'unresolved': why = 'health status not positively established'
            elif st == 'disease':    why = 'case: ' + d['condition']
            elif d['site'] == 'reject':  why = 'body site: ' + d['site_evidence']
            elif d['site'] == 'unknown': why = 'body site not verifiable'
            elif d['age'] in ('', 'NA', None): why = 'age missing'
            elif float(d['age']) < MIN_AGE:    why = f'age {d["age"]} below {MIN_AGE}'
            else:
                k = d['subject_key']
                if k == 'DROP':          why = 'later timepoint of the same participant'
                elif k and k in seen[c]: why = 'repeated measure of subject ' + str(k)
                else:
                    if k: seen[c].add(k)
        if why is None: keep.append(d)
        if mode == 'triad_all_A':
            AUDIT.append({'run_accession': d['run_accession'], 'cohort_id': c,
                          'status': d['status'], 'condition': d['condition'],
                          'health_evidence': d['health_evidence'],
                          'site': d['site'], 'site_evidence': d['site_evidence'], 'grade': d.get('grade','-'),
                          'included': 'yes' if why is None else 'no',
                          'exclusion_reason': why or ''})
    with open(f'{OUT}/analysis_set_{mode}.tsv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=SMCOLS + ['status', 'condition', 'health_evidence', 'grade'],
                           delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(keep)
    ages = collections.defaultdict(list)
    for d in keep: ages[d['cohort_id']].append(float(d['age']))
    print(f'=== {mode}: {len(keep)} healthy samples in {len(ages)} cohorts')
    print(f'    {"span >=":>8}  folds  samples   cohorts')
    for sp in SPAN_GRID:
        el = [(c, len(v)) for c, v in ages.items() if len(v) >= MIN_N and max(v) - min(v) >= sp]
        names = ', '.join(c for c, _ in sorted(el, key=lambda z: -z[1]))
        print(f'    {sp:8}  {len(el):5}  {sum(n for _, n in el):7}   {names}')
    print()

with open(f'{OUT}/inclusion_audit.tsv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(AUDIT[0]), delimiter='\t')
    w.writeheader(); w.writerows(AUDIT)

# ---------------------------------------------------------------- analysis 2: case-control
# Separate selection from analysis 1. Cases are compared only against controls from the
# SAME cohort, with whole cohorts held out in turn; pooling across cohorts would confound
# disease with study, which accounts for far more compositional variance than disease.
MIN_COHORTS   = 3     # pre-specified: a condition must have this many independent cohorts
MIN_PER_FOLD  = 20    # pre-specified: cases and controls required in each held-out cohort

seen2 = collections.defaultdict(set); elig = []
for d in DEC:
    if d['status'] not in ('healthy', 'disease', 'healthy_B'): continue
    if d['site'] != 'ok': continue
    if d['age'] not in ('', 'NA', None) and float(d['age']) < MIN_AGE: continue
    k = d['subject_key']
    if k == 'DROP' or (k and k in seen2[d['cohort_id']]): continue
    if k: seen2[d['cohort_id']].add(k)
    elig.append(d)

cond = collections.defaultdict(lambda: collections.defaultdict(int))
ctrl = collections.Counter()
for d in elig:
    if d['status'] == 'disease': cond[d['condition']][d['cohort_id']] += 1
    else: ctrl[d['cohort_id']] += 1

def slug(s): return re.sub(r'[^a-z0-9]+', '_', s.lower()).strip('_')

print('=== analysis 2: case-control, all conditions ===')
print(f'  rule: at least {MIN_COHORTS} cohorts, and at least {MIN_PER_FOLD} cases '
      f'and {MIN_PER_FOLD} controls in a held-out cohort\n')
print(f'  {"condition":24} {"coh":>3} {"cases":>5} {"usable folds":>12}  detail')
written = []
for lab in sorted(cond, key=lambda l: (-len(cond[l]), -sum(cond[l].values()))):
    k = cond[lab]
    folds = [c for c, n in k.items() if n >= MIN_PER_FOLD and ctrl.get(c, 0) >= MIN_PER_FOLD]
    det = ', '.join(f'{c}:{n}(+{ctrl.get(c,0)})' for c, n in sorted(k.items(), key=lambda z: -z[1]))
    mark = 'MODEL' if len(k) >= MIN_COHORTS else '  -  '
    print(f'  {mark} {lab[:22]:22} {len(k):3} {sum(k.values()):5} {len(folds):12}  {det[:78]}')
    if len(k) < MIN_COHORTS: continue
    rows = [d for d in elig
            if (d['status'] == 'disease' and d['condition'] == lab and d['cohort_id'] in k)
            or (d['status'] == 'healthy' and d['cohort_id'] in k)]
    path = f'{OUT}/casecontrol_{slug(lab)}.tsv'
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=SMCOLS + ['status', 'condition', 'health_evidence'],
                           delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(rows)
    written.append((path, lab, len(k), sum(k.values()),
                    sum(1 for d in rows if d['status'] == 'healthy'), len(folds)))

print()
for p, lab, nc, nca, nco, nf in written:
    print(f'  wrote {p}: {nca} cases, {nco} controls, {nc} cohorts, '
          f'{nf} fold(s) meeting the per-fold minimum')
if not written:
    print('  no condition met the cohort rule; nothing written for analysis 2')

print(f'\nwrote under {OUT}/ : analysis_set_*.tsv (analysis 1), '
      f'casecontrol_*.tsv (analysis 2),\n      inclusion_audit.tsv, criteria_coverage.tsv')
