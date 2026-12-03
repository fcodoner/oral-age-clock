import csv, collections, re
csv.field_size_limit(10**7)
H={}
with open('metadata/FINAL_sample_set_M1.tsv', encoding='utf-8', errors='replace') as f:
    for r in csv.DictReader(f, delimiter='\t'): H[r['run_accession']]=r
SM=[]
with open('features/sample_metadata.tsv', encoding='utf-8', errors='replace') as f:
    rd=csv.DictReader(f, delimiter='\t'); COLS=rd.fieldnames
    for r in rd: SM.append(r)
def kv(s):
    d={}
    for p in (s or '').split(' | '):
        if '=' in p:
            k,v=p.split('=',1); d[k.strip().lower()]=v.strip()
    return d
def rule(c, b, a):
    t=(b.get('sample_title') or '').strip(); al=(b.get('sample_alias') or '').strip()
    if c=='SOUTHKORE_13236':
        return ('healthy','') if t=='Control' else ('disease','HNSCC')
    if c=='ISRAEL_38062': return ('drop','HSCT recipient; oral mucositis grade '+a.get('oral_mucositis_grade','NA'))
    if c=='JAPAN_10651':
        nm=a.get('sample name',al)
        if nm.startswith('IgAN'): return ('disease','IgA nephropathy')
        if nm.startswith('CT-'):  return ('disease','chronic tonsillitis')
        return ('healthy','')
    if c=='JAPAN_10985':  return ('disease','ulcerative colitis')
    if c=='SPAIN_83278':
        return ('disease',"Sjogren's syndrome") if a.get('group')=='SS' else ('healthy','')
    if c=='JAPAN_25734':  return ('drop','oral cancer study, no arm field')
    if c=='USA_12320':    return ('drop','COVID-19 severity study, no severity field')
    if c=='TIAN17_US':    return ('healthy','') if al.startswith('HC') else ('disease','Crohn/GI arm '+al[:3])
    if c=='WANG20_CN':    return ('healthy','') if a.get('tissue')=='HC saliva' else ('disease','oral lichen planus')
    if c=='LINDHEIM16_EU':return ('healthy','') if (a.get('isolate',al)).startswith('C') else ('disease','patient arm')
    if c=='SUN20_CN':     return ('healthy','') if t.startswith('H') else ('disease','periodontitis/T2DM arm '+t[:3])
    if c=='AGP_ORAL':     return ('drop','tongue swab; 11 lab controls; subset_healthy false for 106')
    if c=='SLL2_ES':      return ('drop','chronic-disorder flags never applied (Willis 2022)')
    if c=='CHINA_48248':  return ('drop','orthodontic patients under appliance treatment')
    if c in ('USA_48040','JAPAN_17623','USA_29169','USA_27304','ANTARCTIC_19274','JAPAN_11746','YU20_CN'):
        return ('dedup', 'repeated measures')
    return (None,'')
SUBJ=['host_subject_id','host subject id','subject_id','participant_id','volunteer',
      'subjectid','study_subjectid','sampleid','isolate']
out=[]; seen=collections.defaultdict(set); log=[]
for r in SM:
    b=H.get(r['run_accession'])
    if not b: log.append((r['cohort_id'],r['run_accession'],'no harvest row')); continue
    a=kv(b.get('all_attributes'))
    act,why=rule(r['cohort_id'], b, a)
    nr=dict(r); nr['class_v2']=r['class']; nr['condition_v2']=''; nr['evidence']=''
    if act=='drop':
        nr['class_v2']='drop'; nr['evidence']=why
    elif act=='disease':
        nr['class_v2']='validate'; nr['condition_v2']=why; nr['evidence']='reclassified from archive metadata'
    elif act=='dedup':
        k=next((a[s] for s in SUBJ if s in a), r['run_accession'])
        base=re.sub(r'[-_]?(1Y6M|3Y|T\d+|FN|SN|FP|SP|raw|PMA|snap\d*|\d+)$','',str(k))
        if (r['cohort_id'],base) in seen[r['cohort_id']]:
            nr['class_v2']='drop'; nr['evidence']='repeated measure of subject '+base
        else:
            seen[r['cohort_id']].add((r['cohort_id'],base)); nr['evidence']='kept, one per subject'
    elif act=='healthy':
        nr['evidence']='confirmed healthy from archive metadata'
    out.append(nr)
with open('features/sample_metadata_v2.tsv','w',newline='') as f:
    w=csv.DictWriter(f, fieldnames=COLS+['class_v2','condition_v2','evidence'], delimiter='\t')
    w.writeheader(); w.writerows(out)
print(f"{'cohort':18} {'was train':>10} {'now train':>10} {'disease':>8} {'drop':>6}")
tr0=tr1=0
for c in sorted({r['cohort_id'] for r in out}):
    rs=[r for r in out if r['cohort_id']==c]
    a=sum(1 for r in rs if r['class']=='train'); b2=sum(1 for r in rs if r['class_v2']=='train')
    d=sum(1 for r in rs if r['class_v2']=='validate' and r['class']=='train')
    k=sum(1 for r in rs if r['class_v2']=='drop')
    tr0+=a; tr1+=b2
    if a!=b2: print(f"{c:18} {a:10} {b2:10} {d:8} {k:6}")
print(f"\nhealthy pool: {tr0} -> {tr1}")
ages=collections.defaultdict(list)
for r in out:
    if r['class_v2']=='train' and r['age'] not in ('','NA',None):
        ages[r['cohort_id']].append(float(r['age']))
print(f"\n{'fold cohort':18} {'n':>5} {'span':>6}  eligible (n>=40, span>=40)")
el=[]
for c in sorted(ages):
    n=len(ages[c]); sp=max(ages[c])-min(ages[c])
    if n>=40 and sp>=40: el.append((c,n)); print(f"{c:18} {n:5} {sp:6.0f}  YES")
    elif n>=20: print(f"{c:18} {n:5} {sp:6.0f}  no")
print(f"\nfolds: {len(el)}   fold-eligible samples: {sum(n for _,n in el)}")
if log: print(f"\n{len(log)} rows without a harvest match")
