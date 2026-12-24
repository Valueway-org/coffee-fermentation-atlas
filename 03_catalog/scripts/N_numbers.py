#!/usr/bin/env python3
"""Numbers about the catalog and the re-analysis quoted in the paper, the data card and the submission form, from released files only.

Scope (re-review 4, point 6): this script does not produce every number in those texts. Not produced here: the
second-reader model comparison (29 papers read, 27 compared, and its counts), the audit agents' re-check of 1,299
supplementary values, the cloud cost and times, dates, and the design numbers of the original papers. Each key names
one number (the script stops on a duplicate key). Most re-analysis numbers in section 7 are read from the result tables
in 05_reanalysis/results/ (written by the re-analysis scripts); only the B1 changes per unit of S01_Cesar and S04 and the
shares of Enterobacterales reads without a family are computed here, from the per-sample counts.

Usage (from the repository root):
  python3 -I 03_catalog/scripts/N_numbers.py [--data DIR] [--out FILE]
    --data  the folder with the released dataset tables (runs.tsv, papers.tsv, curation_notes_ja.tsv,
            flavor_measurements.tsv, paper_licenses.tsv): give the dataset's data/ folder. The default,
            03_catalog/dataset_view (written by G_dataset_view.py), lacks the last two tables, so the script stops there
    --out   write the numbers as a TSV (key, value, definition); default: print only

Reads, besides the dataset tables, these files of this repository:
  03_catalog/parts/D*_catalog.tsv, A_*_catalog.tsv   annotation input tables (the audit was drawn from D1-D6)
  03_catalog/parts/E_work/judged_v1.tsv              the audited sample
  03_catalog/raw/A_runs_*.tsv                        archive records as retrieved
  05_reanalysis/results/*.tsv, 05_reanalysis/02_region_calls_all_runs_v1.tsv
No value here is typed by hand. Numbers that cannot be derived from released files (for example the second-reader
comparison, the cloud cost and times) are not produced here; the paper says where they come from.
"""
import argparse
import collections
import csv
import glob
import json
import os
import re
import sys

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))
CAT = os.path.dirname(HERE)
ROOT = os.path.dirname(CAT)
ap = argparse.ArgumentParser()
ap.add_argument('--data', default=os.path.join(CAT, 'dataset_view'))
ap.add_argument('--out', default='')
A = ap.parse_args()
C = collections.Counter
OUT = []


def rd(p):
    with open(p, newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def put(key, value, how):
    if isinstance(value, float):
        value = f'{value:.1f}'
    OUT.append((key, str(value), how))


def pct(a, b):
    return round(100 * a / b, 1)


R = rd(os.path.join(A.data, 'runs.tsv'))
P = rd(os.path.join(A.data, 'papers.tsv'))
core = [r for r in R if r['class'] == 'core']
SPEC = ('washed', 'natural', 'pulped_natural')
fam = lambda r: r['process'].split(':')[0]
DOI = re.compile(r'10\.\d{4,9}/[^\s|;（(]+')

# ---------------------------------------------------------------- 1. catalog size
projects = {r['bioproject'] for r in R}
put('runs_all', len(R), 'rows of runs.tsv')
put('projects_all', len(projects), 'distinct bioproject')
put('projects_insdc', sum(1 for p in projects if p.startswith('PRJ') and not p.startswith('PRJC')), 'PRJNA/PRJEB/PRJDB')
put('projects_gsa', sum(1 for p in projects if p.startswith('PRJC')), 'NGDC GSA (PRJCA)')
put('projects_mgrast', sum(1 for p in projects if p.startswith('mgp')), 'MG-RAST (mgp)')
put('projects_core', len({r['bioproject'] for r in core}), 'class=core')
put('projects_peripheral', len(projects) - len({r['bioproject'] for r in core}), 'class=peripheral')
put('runs_core', len(core), 'class=core')
put('runs_peripheral', len(R) - len(core), 'class=peripheral')
put('studies_core', len({r['study_group'] for r in core}), 'distinct study_group in core')
labs = C(r['lab'] for r in core)
put('lab_groups', len(labs), 'distinct lab in core')
put('lab_groups_provisional', sum(1 for l in labs if l.startswith('single:')), "lab starting 'single:' (one project each)")
put('lab_groups_affiliation', sum(1 for l in labs if not l.startswith('single:')), 'lab from author affiliations')
top3 = sum(n for _, n in labs.most_common(3))
put('runs_top3_labs', top3, 'core runs of the three largest lab groups')
put('pct_top3_labs', pct(top3, len(core)), 'of core runs')
put('runs_amplicon', sum(1 for r in R if r['assay'] == 'amplicon'), 'assay=amplicon')
put('runs_shotgun', sum(1 for r in R if r['assay'] != 'amplicon'), 'assay other than amplicon')
put('runs_rna', sum(1 for r in R if 'rna' in r['assay'].lower()), 'assay mentioning RNA')
pe = [r for r in R if r['bioproject'] == 'PRJNA1207777']
put('runs_PRJNA1207777', len(pe), 'peripheral project fermented in the laboratory')

# ---------------------------------------------------------------- 2. processing method
na = [r for r in core if r['process'] == 'not_applicable']
app = [r for r in core if r['process'] != 'not_applicable']
spec = [r for r in app if fam(r) in SPEC]
put('core_not_applicable', len(na), 'core runs with process=not_applicable')
put('core_na_fruit', sum(1 for r in na if r['sample_type'] == 'fruit'), 'of those, sample_type=fruit')
put('core_na_other', sum(1 for r in na if r['sample_type'] != 'fruit'), 'of those, other sample types')
put('core_applicable', len(app), 'core runs to which a method applies')
put('core_specific', len(spec), 'process family washed / natural / pulped_natural')
put('pct_specific', pct(len(spec), len(app)), 'of applicable')
for f in SPEC:
    put('core_' + f, sum(1 for r in spec if fam(r) == f), 'process family ' + f)
put('core_other', sum(1 for r in app if fam(r) == 'other'), 'process family other')
put('core_other_full_text', sum(1 for r in app if fam(r) == 'other' and r['process_conf'] == 'full_text'), 'other with full_text')
put('core_with_value', sum(1 for r in app if r['process']), 'applicable with a value')
put('core_blank', sum(1 for r in app if not r['process']), 'applicable, blank')
cc = C(r['process_conf'] for r in core)
for k, lab in (('metadata', 'metadata'), ('full_text', 'full_text'), ('abstract_only', 'abstract_only'), ('inferred', 'inferred'), ('', 'blank')):
    put('conf_core_' + lab, cc[k], 'process_conf over all core runs')
    put('pct_conf_core_' + lab, pct(cc[k], len(core)), 'of core runs')
put('conf_metadata_all_na', sum(1 for r in core if r['process_conf'] == 'metadata' and r['process'] == 'not_applicable'), 'metadata labels that are not_applicable')
cs = C(r['process_conf'] for r in spec)
for k in ('inferred', 'full_text', 'abstract_only', 'metadata'):
    put('spec_conf_' + k, cs[k], 'process_conf among specific methods')
meta_only = [r for r in spec if not DOI.search(r['process_src'])]
paper = [r for r in spec if DOI.search(r['process_src'])]
put('spec_metadata_only', len(meta_only), 'specific, process_src cites no paper')
put('spec_metadata_only_inferred', sum(1 for r in meta_only if r['process_conf'] == 'inferred'), 'of those inferred')
put('spec_metadata_only_stated', sum(1 for r in meta_only if r['process_conf'] == 'metadata'), 'of those taken as stated')
mo = C(r['bioproject'] for r in meta_only)
for bp, n in sorted(mo.items()):
    put('spec_metadata_only_' + bp, n, 'runs')
for f in SPEC:
    n = sum(1 for r in meta_only if r['bioproject'] == 'PRJNA728639' and fam(r) == f)
    if n:
        put('PRJNA728639_' + f, n, 'metadata-only runs of PRJNA728639')
put('spec_paper', len(paper), 'specific, process_src cites a paper')
put('spec_paper_inferred', sum(1 for r in paper if r['process_conf'] == 'inferred'), 'of those inferred')
put('spec_paper_with_record', sum(1 for r in paper if re.search(r'BioSample|SRA:|ENA:', r['process_src'])), 'paper together with the submitter record')
put('spec_PRJNA706460_with_record', sum(1 for r in paper if r['bioproject'] == 'PRJNA706460' and 'BioSample' in r['process_src']), 'PRJNA706460 runs matched through sample titles')

# candidate paper: the two projects that no paper names and whose collection dates contradict the candidate (defined in the paper)
CANDIDATE = ('PRJNA1578613', 'PRJNA1578607')
cand = [r for r in spec if r['bioproject'] in CANDIDATE]
put('spec_candidate', len(cand), 'PRJNA1578613 and PRJNA1578607')
put('spec_candidate_inferred', sum(1 for r in cand if r['process_conf'] == 'inferred'), 'of those inferred')
put('spec_without_candidate', len(spec) - len(cand), 'specific minus candidate')
put('pct_without_candidate', pct(len(spec) - len(cand), len(app)), 'of applicable')
put('collection_dates_candidate', ' / '.join(sorted({r['collection_date'][:7] for r in cand})), 'collection months of the candidate runs')

# re-review 3, point 1: per run, does the paper cited in process_src name the run's project?  (papers.paper_names_project)
# re-review 4, point 3: three explicit outcomes per run, and stop if a (project, DOI) pair cannot be joined.
#   yes  = papers.tsv has the pair with paper_names_project = yes
#   no   = papers.tsv has the pair with paper_names_project = no
#   candidate_only = papers.tsv has no DOI for the project, and its mapping_note_ja names the cited DOI as a candidate
#                    (PRJNA1578613: the candidate paper 10.1002/fsn3.72145 is linked in papers.tsv only to PRJNA1578607)
pair_names = {(p['bioproject'], p['doi'].lower()): p.get('paper_names_project', '') for p in P if p['doi']}
cand_note = {p['bioproject']: p['mapping_note_ja'].lower() for p in P if not p['doi']}
unconf = []
outcome = C()
for r in paper:
    d = DOI.search(r['process_src']).group(0).rstrip('.').lower()
    k = (r['bioproject'], d)
    if k in pair_names and pair_names[k] in ('yes', 'no'):
        o = pair_names[k]
    elif k not in pair_names and d in cand_note.get(r['bioproject'], ''):
        o = 'candidate_only'
    else:
        sys.exit(f'N_numbers: cannot join run {r["run_accession"]} ({r["bioproject"]}, {d}) to papers.tsv; stop')
    outcome[o] += 1
    if o != 'yes':
        unconf.append(r)
put('spec_paper_names_yes', outcome['yes'], 'paper-sourced runs: papers.tsv marks the cited paper as naming the project')
put('spec_paper_names_no', outcome['no'], 'paper-sourced runs: papers.tsv marks the cited paper as not naming the project')
put('spec_paper_candidate_only', outcome['candidate_only'], 'paper-sourced runs citing a candidate paper that papers.tsv names only in mapping_note_ja (no DOI link)')
put('spec_unnamed', len(unconf), 'specific runs whose process_src paper does not name the project in the text we could read (papers.paper_names_project != yes)')
put('spec_unnamed_inferred', sum(1 for r in unconf if r['process_conf'] == 'inferred'), 'of those inferred')
put('spec_unnamed_abstract_only', sum(1 for r in unconf if r['process_conf'] == 'abstract_only'), 'of those abstract_only')
put('spec_unnamed_full_text', sum(1 for r in unconf if r['process_conf'] == 'full_text'), 'of those full_text')
put('spec_unnamed_projects', len({r['bioproject'] for r in unconf}), 'projects')
for bp, n in sorted(C(r['bioproject'] for r in unconf).items()):
    put('spec_unnamed_' + bp, n, 'runs')
put('spec_unnamed_excl_candidate', len(unconf) - len(cand), 'unnamed minus the runs of the two candidate projects (spec_candidate)')
put('spec_named', len(spec) - len(unconf), 'specific minus unnamed')
put('pct_named', pct(len(spec) - len(unconf), len(app)), 'of applicable')
put('spec_paper_named', len(paper) - len(unconf), 'paper-sourced runs whose paper names the project')
honey_bp = set()
honey_runs = set()
RAW = {}
for f in glob.glob(os.path.join(CAT, 'raw', 'A_runs_*.tsv')):
    for a in rd(f):
        RAW.setdefault(a['run_accession'], a)
for r in core:
    a = RAW.get(r['run_accession'], {})
    if re.search(r'honey', ' '.join(a.values()), re.I):
        honey_runs.add(r['run_accession'])
        honey_bp.add(r['bioproject'])
put('runs_record_names_honey', len(honey_runs), 'core runs whose archive record mentions honey')
put('projects_record_names_honey', len(honey_bp), 'projects')
nodoi = collections.defaultdict(int)
has = collections.defaultdict(bool)
for r in core:
    nodoi[r['bioproject']] += 1
    has[r['bioproject']] |= bool(r['paper_doi'])
blank = [bp for bp in nodoi if not has[bp]]
put('core_projects_no_doi', len(blank), "core projects whose paper_doi is blank in every run")
put('core_projects_no_doi_runs', sum(nodoi[bp] for bp in blank), 'their runs')
put('core_projects_no_doi_bioprojects', sum(1 for bp in blank if bp.startswith('PRJ')), 'of those BioProjects')
put('core_projects_no_doi_mgrast', sum(1 for bp in blank if bp.startswith('mgp')), 'of those MG-RAST')

# ---------------------------------------------------------------- 3. seven variables: filled cells without source or label
VARS = [('process', 'process'), ('variety', 'variety'), ('altitude_m', 'altitude'), ('farm', 'farm'),
        ('ferm_time_h', 'ferm_time'), ('oxygen', 'oxygen'), ('temperature_c', 'temperature')]
tot = 0
for v, s in VARS:
    n = sum(1 for r in core if r[v].strip() and (not r[s + '_src'].strip() or not r[s + '_conf'].strip()))
    put('nosrc_core_' + v, n, 'core cells filled but lacking src or conf')
    tot += n
put('nosrc_core_7vars', tot, 'sum over the seven representative columns')
nadd = sum(1 for r in core if r['additive'].strip() and (not r['additive_src'].strip() or not r['additive_conf'].strip()))
put('nosrc_core_additive', nadd, 'additive')
put('nosrc_core_with_additive', tot + nadd, 'seven + additive')
st = [r for r in core if r['sampling_time_h'].strip()]
put('core_with_sampling_time', len(st), 'core runs with sampling_time_h')
st78 = [r for r in st if not r['ferm_time_src'].strip() or not r['ferm_time_conf'].strip()]
put('core_sampling_time_no_ft_src_conf', len(st78), 'of those lacking the shared fermentation-time src or conf')
put('core_sampling_time_no_ft_src_conf_value_blank', sum(1 for r in st78 if not r['ferm_time_h'].strip()),
    'of those, ferm_time_h itself blank (not in the count of filled cells without source or confidence)')
put('core_farm_blank', sum(1 for r in core if not r['farm'].strip()), 'core farm blank')
put('core_temperature_blank', sum(1 for r in core if not r['temperature_c'].strip()), 'core temperature blank')
oxf = [r for r in core if r['oxygen'].strip()]
oxi = [r for r in oxf if r['oxygen_conf'] == 'inferred']
put('core_oxygen_filled', len(oxf), 'core oxygen filled')
put('core_oxygen_inferred', len(oxi), 'of those inferred')
put('pct_oxygen_inferred_core', pct(len(oxi), len(core)), 'of core runs')
put('pct_oxygen_inferred_filled', pct(len(oxi), len(oxf)), 'of filled')

# ---------------------------------------------------------------- 4. sampled audit
J = rd(os.path.join(CAT, 'parts', 'E_work', 'judged_v1.tsv'))
COLS10 = sorted({j['col'] for j in J})
put('audit_columns', len(COLS10), ', '.join(COLS10))
pre = 0
for f in sorted(glob.glob(os.path.join(CAT, 'parts', 'D[1-6]_catalog.tsv'))):
    pre += sum(1 for r in rd(f) for c in COLS10 if r.get(c, '').strip())
put('audit_population_cells', pre, 'filled cells of the ten columns in the input tables D1-D6 (before correction)')
gsa_mg = sum(1 for f in glob.glob(os.path.join(CAT, 'parts', 'A_*_catalog.tsv')) for r in rd(f) for c in COLS10 if r.get(c, '').strip())
put('audit_not_in_population_gsa_mgrast', gsa_mg, 'filled cells of the ten columns in the NGDC GSA and MG-RAST input tables')
put('audit_drawn', len(J), 'rows of judged_v1.tsv')
put('pct_audit_drawn', pct(len(J), pre), 'of the population')
put('audit_projects', len({j['bioproject'] for j in J}), 'projects in the sample')
put('audit_runs', len({j['run'] for j in J}), 'runs in the sample')
chk = [j for j in J if not j['verdict'].startswith('照合できない')]
ok = [j for j in chk if j['verdict'] == '正']
put('audit_checkable', len(chk), 'verdict other than cannot-verify')
put('audit_cannot_verify', len(J) - len(chk), 'cannot verify')
put('audit_acceptable', len(ok), 'verdict acceptable')
put('pct_audit_acceptable', pct(len(ok), len(chk)), 'of checkable')
for v, k in (('印が強すぎる', 'confidence_too_high'), ('根拠が無い', 'no_evidence'), ('違い', 'wrong')):
    put('audit_' + k, sum(1 for j in J if j['verdict'] == v), 'verdict')
put('audit_conf_right', sum(1 for j in chk if j['conf_ok'] == '合う'), 'confidence label judged right')
okc = [j for j in ok if j['conf_ok'] == '合う']
put('audit_acceptable_conf_right', len(okc), 'acceptable and label right')
put('pct_audit_acceptable_conf_right', pct(len(okc), len(chk)), 'of checkable')
put('audit_conf_right_not_acceptable', sum(1 for j in chk if j['conf_ok'] == '合う' and j['verdict'] != '正'), 'label right but value not acceptable')
okcs = [j for j in okc if j['src'].strip() and j['conf'].strip()]
put('audit_acceptable_conf_right_src', len(okcs), 'and both src and conf present')
put('pct_audit_acceptable_conf_right_src', pct(len(okcs), len(chk)), 'of checkable')
put('audit_cautious', sum(1 for j in J if j['conf_ok'] == '弱すぎる'), 'label more cautious than needed')
put('audit_acceptable_no_src', sum(1 for j in ok if not j['src'].strip()), 'acceptable with no source pointer')
put('audit_acceptable_link_unchecked', sum(1 for j in ok if j['mapping'] == '確かめられない'), 'acceptable whose run-to-sample link could not be checked')
shift = [j for j in J if j['time_sem'] == 'ずれ']
put('audit_time_shift', len(shift), 'time field shifted in meaning')
put('audit_time_shift_acceptable', sum(1 for j in shift if j['verdict'] == '正'), 'of those acceptable')
put('audit_acceptable_no_shift', len(ok) - sum(1 for j in shift if j['verdict'] == '正'), 'acceptable minus shifted')
put('pct_audit_acceptable_no_shift', pct(len(ok) - sum(1 for j in shift if j['verdict'] == '正'), len(chk)), 'of checkable')
cls = {r['run_accession']: r['class'] for r in R}
jp = [j for j in J if j['col'] == 'process' and cls.get(j['run']) == 'core']
jpo = [j for j in jp if j['verdict'] == '正']
put('audit_process_core', len(jp), 'process cells of core runs in the sample')
put('audit_process_core_acceptable', len(jpo), 'acceptable')
put('audit_process_core_too_high', sum(1 for j in jp if j['verdict'] == '印が強すぎる'), 'confidence too high')
put('audit_process_core_acceptable_link_unchecked', sum(1 for j in jpo if j['mapping'] == '確かめられない'), 'acceptable with unchecked link')
jps = [j for j in jp if j['value'].split(':')[0] in SPEC]
put('audit_process_core_specific', len(jps), 'audited core process cells holding a specific method')
put('audit_process_core_specific_acceptable', sum(1 for j in jps if j['verdict'] == '正'), 'acceptable')
TEN = ['additive', 'altitude_m', 'farm', 'ferm_time_h', 'ferm_total_h', 'oxygen', 'process', 'sampling_time_h', 'temperature_c', 'variety']
post = sum(1 for r in R for c in TEN if r[c].strip())
put('released_cells_10cols', post, 'filled cells of the same ten columns in the released runs.tsv (after correction)')
post_same = sum(1 for r in R if r['bioproject'] != 'PRJCA061024' and not r['bioproject'].startswith('mgp') for c in TEN if r[c].strip())
put('released_cells_10cols_excl_gsa_mgrast', post_same, 'the same without the NGDC GSA and MG-RAST projects')

# ---------------------------------------------------------------- 5. regions and archive records
notes = {n['run_accession']: n['notes_ja'] for n in rd(os.path.join(A.data, 'curation_notes_ja.tsv'))} if os.path.exists(os.path.join(A.data, 'curation_notes_ja.tsv')) else sys.exit('curation_notes_ja.tsv is missing in --data')
put('runs_region_changed_by_reads', sum(1 for v in notes.values() if '読みの領域：region_std「' in v), 'curation note of the type 読みの領域 (rules R0, R2, R3 of F_merge.py); not all changes, see region_check_changed')
put('runs_region_changed_from_unknown', sum(1 for v in notes.values() if re.search(r'読みの領域：region_std「[^」]*不明[^」]*」', v)), 'of those, previously unknown')
mixed = [r for r in core if r['region_std'].startswith('mixed:')]
put('core_mixed_runs', len(mixed), 'core runs with region_std mixed')
put('core_mixed_studies', len({r['study_group'] for r in mixed}), 'their studies')
rice = [a for a in RAW.values() if 'oryza' in a.get('biosample_attributes_json', '').lower() or 'oryza' in a.get('scientific_name', '').lower()]
put('rice_host_projects', len({a['bioproject'] for a in rice}), 'projects whose archive records name Oryza sativa')
put('rice_host_runs', len(rice), 'their runs')
RC = rd(os.path.join(ROOT, '05_reanalysis', '02_region_calls_all_runs_v1.tsv'))
# region_std before the read check (region_std of the table above) against the released value, run by run
RS = {r['run_accession']: r['region_std'] for r in R}
moved = []
for x in RC:
    old_region, new_region = x['region_std'].replace('混在', 'mixed').replace('不明', 'unknown'), RS[x['run_accession']]
    if old_region != new_region:
        moved.append((x['run_accession'], old_region, new_region))
put('region_check_changed', len(moved), 'checked runs whose region_std differs from the value before the read check')
put('region_check_changed_known', sum(1 for m in moved if 'unknown' not in m[2]), 'of those, new value has no unknown part')
put('region_check_changed_marker_only', sum(1 for m in moved if m[2].endswith('-unknown') and not m[2].startswith('mixed:')), 'of those, marker known but region unknown')
put('region_check_changed_mixed_part_unknown', sum(1 for m in moved if m[2].startswith('mixed:') and 'unknown' in m[2]), 'of those, mixed with an unknown ITS region')
put('region_check_changed_to_unknown', sum(1 for m in moved if m[2] == 'unknown'), 'of those, set to unknown (rule R1)')
put('region_check_changed_was_unknown', sum(1 for m in moved if 'unknown' in m[1]), 'of those, value before had an unknown part')
other = [m for m in moved if m[2] != 'unknown' and '読みの領域：region_std「' not in notes.get(m[0], '')]
put('region_check_changed_other_notes', len(other), 'of those, changed in another step (PRJEB29145 split, PRJNA1302651 ITS1 to ITS2)')
# compare classes within core 16S-V3V4
v34 = [r for r in core if r['region_std'] == '16S-V3V4']
for k in ('washed', 'anaerobic_sealed'):
    g = [r for r in v34 if r['compare_class'] == k]
    put(f'v3v4_{k}_runs', len(g), 'core 16S-V3V4 runs in compare_class ' + k)
    for c, n in C(r['country'].split(':')[0] or '(none)' for r in g).most_common():
        put(f'v3v4_{k}_country_{c}', n, 'runs')
    for c, n in C(r['sample_type'] for r in g).most_common(3):
        put(f'v3v4_{k}_sample_{c}', n, 'runs')
put('v3v4_sealed_washed_fruit', sum(1 for r in v34 if r['compare_class'] == 'anaerobic_sealed' and fam(r) == 'washed'), 'sealed runs with washed fruit handling')

# ---------------------------------------------------------------- 6. two crossed designs and one replicated design
for bp in ('PRJNA1254155', 'PRJNA1120893', 'PRJNA1031157'):
    g = [r for r in R if r['bioproject'] == bp]
    put(bp + '_runs', len(g), 'runs')
    put(bp + '_mixed', sum(1 for r in g if r['region_std'].startswith('mixed:')), 'region_std mixed')
    put(bp + '_biosamples', len({r['biosample'] for r in g}), 'distinct BioSample')
g = [r for r in R if r['bioproject'] == 'PRJNA1254155']
put('PRJNA1254155_16S_only', ','.join(sorted(re.sub(r'.*_(..\d+)CEN$', r'\1', r['sample_alias']) for r in g if not r['region_std'].startswith('mixed:'))), 'arms with 16S only')
put('PRJNA1254155_control_ferm_time', ','.join(r['ferm_time_h'] for r in g if 'TEST' in r['sample_alias']), 'control fermentation time (h)')
g = [r for r in R if r['bioproject'] == 'PRJNA1120893']
its72 = C((fam(r), r['oxygen_class']) for r in g if r['sampling_time_h'] == '72' and r['region_std'] == 'ITS1')
put('PRJNA1120893_72h_ITS1_arms', len(its72), 'arms (fruit handling x oxygen) with ITS1 runs at 72 h')
put('PRJNA1120893_72h_ITS1_runs_per_arm', ','.join(str(n) for n in sorted(set(its72.values()))), 'ITS1 runs per arm at 72 h')
put('PRJNA1120893_72h_ITS1_biosamples_per_arm', ','.join(str(n) for n in sorted({len({r['biosample'] for r in g if r['sampling_time_h'] == '72'
    and r['region_std'] == 'ITS1' and (fam(r), r['oxygen_class']) == k}) for k in its72})), 'distinct BioSamples per arm')
put('PRJNA1120893_process_inferred', sum(1 for r in g if r['process_conf'] == 'inferred'), 'process inferred')
put('PRJNA1120893_oxygen_inferred', sum(1 for r in g if r['oxygen_conf'] == 'inferred'), 'oxygen inferred')
put('PRJNA1120893_washed_inferred', sum(1 for r in g if fam(r) == 'washed' and r['process_conf'] == 'inferred'), 'washed and inferred')
put('PRJNA1120893_open_inferred', sum(1 for r in g if r['oxygen_class'] == 'open' and r['oxygen_conf'] == 'inferred'), 'open and inferred')
g = [r for r in R if r['bioproject'] == 'PRJNA1031157']
put('PRJNA1031157_unit_unconfirmed', sum(1 for r in g if 'unconfirmed' in r['unit_conf']), 'unit_conf marks run-to-bag link unconfirmed')

# ---------------------------------------------------------------- 7. re-analysis results (expected tables re-checked by R01)
RES = os.path.join(ROOT, '05_reanalysis', 'results')
for e in rd(os.path.join(RES, 'expected_s4_direction_counts_v1.tsv')):
    if e['ratio'] == 'B1' and e['version'] in ('main', 'excl_one_sided_zero'):
        k = f"s4_{e['ref']}_{e['version']}_{e['edition']}"
        put(k, f"labs {e['labs']} studies {e['studies']} up {e['up']} down {e['down']} split {e['split']}", 'expected_s4_direction_counts')
SJ = rd(os.path.join(RES, 'expected_s4_study_judgments_v1.tsv'))
for e in SJ:
    if e['ratio'] == 'B1' and e['end_role'] == 'end' and e['version'] == 'main' and e['ci95']:
        put(f"s4_interval_{e['study']}_{e['ref']}", f"{float(e['size']):.2f} ({e['ci95']}) units {e['units']}", 'mean change and 95% CI')
SC = rd(os.path.join(RES, 's4_sample_counts_v1.tsv'))
st4 = {s['study']: s for s in rd(os.path.join(RES, 's4_studies_v1.tsv'))}
put('s4_studies_computed', len({s['study'] for s in SC if s['ratio'] == 'B1'}), 'studies with B1 counts')
counted = [s for s in st4.values() if s['in_direction_count'] == 'yes']
put('s4_studies_counted', len(counted), 'in_direction_count=yes')
put('s4_studies_counted_provisional_labs', len({s['lab'] for s in counted if s['lab'].startswith(('single', '単独'))}), 'labs of one project among them')
put('s4_studies_not_counted', ','.join(s['study'] for s in st4.values() if s['in_direction_count'] != 'yes'), 'excluded study')
main_silva = {e['study']: e for e in SJ if e['ratio'] == 'B1' and e['ref'] == 'silva138.2' and e['end_role'] == 'end' and e['version'] == 'main'}
main_gtdb = {e['study']: e for e in SJ if e['ratio'] == 'B1' and e['ref'] == 'gtdb_r220' and e['end_role'] == 'end' and e['version'] == 'main'}
cs4 = [s['study'] for s in counted]
put('s4_silva_down_studies', ','.join(s for s in cs4 if main_silva[s]['judgment'] == 'down'), 'counted studies moving down under SILVA')
flip = [s for s in cs4 if main_silva[s]['judgment'] != main_gtdb[s]['judgment']]
for s in flip:
    put('s4_flip_' + s, f"SILVA {float(main_silva[s]['size']):.3f} GTDB {float(main_gtdb[s]['size']):+.3f}", 'study whose sign changes with the reference')
single = [s for s in cs4 if main_silva[s]['units'] in ('1', 'start 1 / end 1')]
put('s4_single_unit_studies', len(single), 'counted studies resting on one unit or one sample at each end (units 1 or start 1 / end 1)')
sys.path.insert(0, os.path.join(ROOT, '05_reanalysis', 'scripts'))
import R01_recount_v1 as R01  # noqa: E402  (its counting rules: pseudo-count, minimum depth)
uv = collections.defaultdict(lambda: collections.defaultdict(list))
for s in SC:
    if s['study'] == 'S01_Cesar' and s['ratio'] == 'B1' and s['ref'] == 'silva138.2' and s['role'] in ('start', 'end'):
        lr, _ = R01.sample_value(int(s['depth']), int(s['num']), int(s['den']))
        if lr is not None:
            uv[s['unit_ja']][s['role']].append(lr)
dd = [sum(v['end']) / len(v['end']) - sum(v['start']) / len(v['start']) for v in uv.values() if v['start'] and v['end']]
put('s4_S01_units_up', sum(1 for d in dd if d > 0), 'S01 farms with B1 up (SILVA, main)')
put('s4_S01_units_down', sum(1 for d in dd if d < 0), 'S01 farms with B1 down')


def unit_diffs(study):
    u = collections.defaultdict(lambda: collections.defaultdict(list))
    for s in SC:
        if s['study'] == study and s['ratio'] == 'B1' and s['ref'] == 'silva138.2' and s['role'] in ('start', 'end'):
            lr, _ = R01.sample_value(int(s['depth']), int(s['num']), int(s['den']))
            if lr is not None:
                u[s['unit_ja']][s['role']].append(lr)
    return {k: sum(v['end']) / len(v['end']) - sum(v['start']) / len(v['start']) for k, v in u.items() if v['start'] and v['end']}


# re-review 3, point 3: the wet-fermentation study whose units include mechanically demucilaged beans fermented under water
s04 = next(s for s in cs4 if s.startswith('S04'))
d04 = unit_diffs(s04)
for k, v in sorted(d04.items()):
    put(f's4_{s04}_unit_{k}', f'{v:+.3f}', 'B1 change per tank (SILVA, main)')
nodm = [v for k, v in d04.items() if '_DM' not in k]
put(f's4_{s04}_tanks_without_DM', len(nodm), 'tanks left without DM')
put(f's4_{s04}_sign_without_DM', 'up' if all(v > 0 for v in nodm) else 'down' if all(v < 0 for v in nodm) else 'split', 'sign without the DM tanks')
put(f's4_{s04}_lab', st4[s04]['lab'], 'its laboratory group')
# re-review 3, point 1: counted studies whose start or end runs are among the 187 runs whose paper does not name the project in the text we could read
un_runs = {r['run_accession'] for r in unconf}
hit_st = sorted({s['study'] for s in SC if s['run'] in un_runs and s['role'] in ('start', 'end') and s['study'] in cs4})
put('s4_studies_using_unnamed_runs', ','.join(hit_st), 'counted studies with start/end runs among the runs whose paper does not name the project in the text we could read')


def entero_na(study, roles):
    rows = [s for s in SC if s['study'] == study and s['ratio'] == 'B1' and s['ref'] == 'silva138.2' and s['role'] in roles]
    na_ = sum(int(s['b1_entero_family_na'] or 0) for s in rows)
    tot_ = na_ + sum(int(s['den'] or 0) for s in rows) + sum(int(s['b1_entero_other_family'] or 0) for s in rows)
    return 100 * na_ / tot_ if tot_ else 0.0


# version 1.0.1: start and end are given apart (pooling them hid how uneven the share is in PRJEB14106)
for s in cs4:
    for role in ('start', 'end'):
        put(f's4_entero_no_family_pct_{role}_{s}', round(entero_na(s, (role,)), 1), f'% of Enterobacterales reads without a family, {role} samples pooled')
for e in rd(os.path.join(RES, 'expected_s4_b1_sensitivity_v1.tsv')):
    if e['study'] in cs4 and e['size']:
        put('s4_b1_sensitivity_size_' + e['study'], f"{float(e['size']):.3f}", 'change in B1 (SILVA) with reads without a family in the denominator')
for e in rd(os.path.join(RES, 'expected_s4_b1_sensitivity_counts_v1.tsv')):
    put('s4_b1_sensitivity_counts_' + e['edition'], f"up {e['up']} down {e['down']} split {e['split']}", 'laboratory counts, same sensitivity (added after the results were seen)')
s5 = rd(os.path.join(RES, 'expected_s5_comparisons_v1.tsv'))
mains = [e for e in s5 if e['role'] == 'main']
put('s5_comparisons', len(mains), 'main comparisons')
put('s5_testable', sum(1 for e in mains if e['p_holm']), 'with a Holm-adjusted p')
put('s5_below_005', sum(1 for e in mains if e['p_holm'] and float(e['p_holm']) < 0.05), 'below 0.05 after Holm')
put('s5_testable_without_Q3-4', sum(1 for e in mains if e['p_holm'] and e['id'] != 'Q3-4'), 'testable if Q3-4 runs are not independent units')
for e in rd(os.path.join(RES, 'expected_s5_sensitivity_v1.tsv')):
    if e['reading'] in ('sensitivity_outcome_F1', 'B_sensitivity_unit_is_run') and e['diff'] and e['p'] and float(e['p']) < 0.05:
        put(f"s5_alt_{e['id']}_{e['reading']}", f"diff {float(e['diff']):.2f} p {e['p']}", 'exploratory alternative')
for e in s5:
    if e['role'] == 'secondary' and e['id'] != 'Q3-1' and e['p'] and float(e['p']) < 0.05:   # Q3-1 is in the table above
        put(f"s5_alt_{e['id']}_secondary_outcome_{e['ratio']}", f"diff {float(e['diff']):.2f} p {e['p']}", 'exploratory alternative')
rc = C(r['id'] for r in rd(os.path.join(RES, 's5_run_counts_v1.tsv')))
put('s5_run_count_rows', sum(rc.values()), 'rows of s5_run_counts_v1.tsv')
put('s5_run_count_rows_Q3-3_Q3-4', rc['Q3-3'] + rc['Q3-4'], 'rows of the two designs not checked by R00')
put('s5_comparisons_Q3-3_Q3-4', sum(1 for e in mains if e['id'] in ('Q3-3', 'Q3-4')), 'main comparisons in those two designs')

# ---------------------------------------------------------------- 8. flavor, licences, coordinates, farms
FL = rd(os.path.join(A.data, 'flavor_measurements.tsv'))
put('flavor_rows', len(FL), 'rows of flavor_measurements.tsv')
put('flavor_projects', len({f['bioproject'] for f in FL}), 'projects')
for bp, n in sorted(C(f['bioproject'] for f in FL).items()):
    put('flavor_rows_' + bp, n, 'rows')
L = rd(os.path.join(A.data, 'paper_licenses.tsv'))
put('papers_licence_rows', len(L), 'source papers')
put('papers_not_cc_by', sum(1 for l in L if l['license_class'] != 'CC-BY-4.0'), 'not CC BY 4.0 or not confirmed')
ll = [r for r in R if r['lat_lon'].strip()]
put('runs_with_coordinates', len(ll), 'lat_lon filled')
for k, n in sorted(C(r['lat_lon_src'] for r in ll).items()):
    put('coord_src_' + k, n, 'lat_lon_src')
put('coord_note_runs', sum(1 for r in R if r['lat_lon_note']), 'lat_lon_note filled')
for k, n in sorted(C(r['lat_lon_note'] for r in R if r['lat_lon_note']).items()):
    put('coord_note_' + k, n, 'runs')
put('PRJNA940080_runs', sum(1 for r in R if r['bioproject'] == 'PRJNA940080'), 'runs of the project with sample/library name mismatch')
put('coord_no_farm_src', sum(1 for r in ll if not r['farm_src'].strip()), 'runs with coordinates and no farm source pointer')
put('core_farm_inferred', sum(1 for r in core if r['farm_conf'] == 'inferred'), 'core farm_conf inferred')
pv = [r for r in R if r['farm_kind'] == 'private']
put('private_farm_runs', len(pv), "farm_kind=private")
put('private_farm_names', len({r['farm'] for r in pv}), 'distinct private farm values')
put('private_farm_runs_with_coords', sum(1 for r in pv if r['lat_lon'].strip()), 'of those with coordinates')
put('private_farm_coords_archive', sum(1 for r in pv if r['lat_lon_src'] == 'archive'), 'of those copied from the archive')
put('farm_code_PRJNA913882', ','.join(sorted({r['farm'] for r in R if r['bioproject'] == 'PRJNA913882'})), 'farm value of PRJNA913882 runs')

# ---------------------------------------------------------------- 9. data card tables
for f in ('runs', 'papers', 'flavor_measurements', 'variety_map', 'process_term_map', 'paper_licenses', 'curation_notes_ja'):
    p = os.path.join(A.data, f + '.tsv')
    if os.path.exists(p):
        put('rows_' + f, len(rd(p)), 'rows of ' + f + '.tsv')
put('bases_all_gb', round(sum(int(r['bases'] or 0) for r in R) / 1e9, 1), 'Gbase, all runs')
put('bases_core_gb', round(sum(int(r['bases'] or 0) for r in core) / 1e9, 1), 'Gbase, core')
put('bases_peripheral_gb', round(sum(int(r['bases'] or 0) for r in R if r['class'] != 'core') / 1e9, 1), 'Gbase, peripheral')
for c, n in C(r['country'].split(':')[0].strip() or 'blank' for r in core).most_common():
    put('core_country_' + c, n, 'core runs by country')
for c, n in C(r['region_std'].split(':')[0] if r['region_std'].startswith('mixed') else r['region_std'] for r in core).most_common():
    put('core_region_' + (c or 'blank'), n, 'core runs by region_std')
for c, n in C(r['compare_class'] for r in core).most_common():
    put('core_compare_' + (c or 'blank'), n, 'core runs by compare_class')
linked = {p['bioproject'] for p in P if p['doi'] and p['class'] == 'core'}
put('core_projects_linked_paper', len(linked), 'core projects with a DOI in papers.tsv')
put('core_dois', len({p['doi'] for p in P if p['doi'] and p['class'] == 'core'}), 'distinct DOIs of core projects')
put('papers_doi_rows_names_project_no', sum(1 for p in P if p.get('paper_names_project') == 'no'), 'papers rows where the paper does not name the project in the text we could read')
VC = [('process', 'process'), ('variety', 'variety'), ('altitude', 'altitude'), ('farm', 'farm'), ('ferm_time', 'fermentation time'),
      ('oxygen', 'oxygen'), ('temperature', 'temperature'), ('additive', 'additive')]
for s, lab in VC:
    cc2 = C(r[s + '_conf'] for r in core)
    for k in ('full_text', 'abstract_only', 'metadata', 'inferred', 'unverified', ''):
        put(f'conf_share_{s}_{k or "blank"}', pct(cc2[k], len(core)), f'{lab}: share of core runs with this confidence label')
    put(f'conf_blank_{s}', cc2[''], f'{lab}: core runs with the confidence label blank')
VALCOL = {'process': 'process', 'variety': 'variety', 'altitude': 'altitude_m', 'farm': 'farm', 'ferm_time': 'ferm_time_h',
          'oxygen': 'oxygen', 'temperature': 'temperature_c', 'additive': 'additive'}
for s, col in VALCOL.items():
    blank_n = sum(1 for r in core if not r[col].strip())
    put(f'value_blank_{s}', blank_n, 'core runs with the value blank')
    put(f'pct_value_blank_{s}', pct(blank_n, len(core)), 'of core runs')
tot_all = 0
for v, s in VARS + [('additive', 'additive')]:
    n = sum(1 for r in R if r[v].strip() and (not r[s + '_src'].strip() or not r[s + '_conf'].strip()))
    put('nosrc_all_' + v, n, 'all runs: filled but lacking src or conf')
    if v != 'additive':
        tot_all += n
put('nosrc_all_7vars', tot_all, 'all runs, seven variables')
put('nosrc_all_with_additive', tot_all + sum(1 for r in R if r['additive'].strip() and (not r['additive_src'].strip() or not r['additive_conf'].strip())), 'all runs, with additive')
for c in ('country', 'site', 'lat_lon', 'collection_date'):
    put('differs_from_archive_' + c, sum(1 for r in R if r['run_accession'] in RAW and r[c].strip() != (RAW[r['run_accession']].get(c) or '').strip()), 'runs whose value differs from the archive record')
UNIT = ('unit_time_h', 'layer', 'rep_kind', 'pairing', 'same_batch', 'unit_conf')
put('runs_with_unit_fields', sum(1 for r in R if any(r[c].strip() for c in UNIT)), 'runs with replicate-unit fields')
put('max_runs_per_biosample', max(C(r['biosample'] for r in R if r['biosample']).values()), 'largest number of runs under one BioSample')
put('max_process_raw_chars', max(len(r['process_raw']) for r in R), 'longest process_raw')
put('papers_cc_by', sum(1 for l in L if l['license_class'] == 'CC-BY-4.0'), 'CC BY 4.0 papers')
for k, n in sorted(C(l['license_class'] for l in L).items()):
    put('papers_licence_' + k, n, 'papers by licence class')
put('spec_unnamed_abstract_site_design', sum(1 for r in unconf if r['bioproject'] in ('PRJEB94051', 'PRJNA666881', 'PRJEB38035')), 'unnamed runs resting on an abstract whose site, design or authors match')
put('spec_unnamed_second_paper', sum(1 for r in unconf if r['bioproject'] in ('PRJNA1088924', 'PRJNA1089065', 'PRJNA706460')), 'unnamed runs resting on a second paper of the group')
put('spec_unnamed_LB_LE', sum(1 for r in unconf if r['bioproject'] in ('PRJNA1088924', 'PRJNA1089065')), 'series LB/LE of PRJNA1088924 and PRJNA1089065')
put('spec_unnamed_SP', sum(1 for r in unconf if r['bioproject'] in ('PRJNA1089976', 'PRJNA1089988')), 'series SP of PRJNA1089976 and PRJNA1089988')
for e in s5:
    if e['role'] == 'main':
        put(f"s5_end_{e['id']}_{e['treat_arm_ja'].split('（')[0]}_vs_{e['control_arm_ja'].split('（')[0]}", e['end_ja'],
            'end time of the comparison (h), by treated and control arm')

# ---------------------------------------------------------------- 10. added for re-review 4 (2026-12-20)
# region check: which runs the read check covered, and the runs it left undecided
put('region_calls_runs', len(RC), 'runs in 05_reanalysis/02_region_calls_all_runs_v1.tsv (the read check)')
amp = [r for r in R if r['assay'] == 'amplicon']
rc_runs = {x['run_accession'] for x in RC}
put('amplicon_runs', len(amp), 'amplicon runs in the catalog')
put('amplicon_runs_not_in_region_calls', sum(1 for r in amp if r['run_accession'] not in rc_runs), 'amplicon runs the read check did not cover')
put('amplicon_runs_not_in_region_calls_core', sum(1 for r in amp if r['run_accession'] not in rc_runs and r['class'] == 'core'), 'of those, core')
excl_runs = [r for r in R if '解析の対象外（作成者の決め）' in notes.get(r['run_accession'], '')]
put('region_undecided_excluded', len(excl_runs), 'runs set to unknown region and excluded (rule R1; note in curation_notes_ja)')
put('region_undecided_top_marker_differs', sum(1 for r in excl_runs if '読みの旗：' in notes.get(r['run_accession'], '')),
    'of those, the marker with most primer hits differs from the recorded marker')
# flavor_measurements: what the value column holds
kinds = C()
for f in FL:
    v = f['value'].strip()
    try:
        float(v.replace(',', ''))
        kinds['numeric'] += 1
    except ValueError:
        kinds['n.d' if v.lower().rstrip('.') == 'n.d' else ('defect_category' if f['item'] == 'Defects' else 'other_text')] += 1
for k in ('numeric', 'n.d', 'defect_category', 'other_text'):
    put('flavor_value_' + k, kinds[k], 'rows of flavor_measurements.tsv by kind of value')
put('flavor_defect_none', sum(1 for f in FL if f['item'] == 'Defects' and f['value'].strip() == 'None'), 'Defects = None (no defect recorded)')
# additive none@-: by confidence label
nn = [r for r in R if r['additive'] == 'none@-']
put('additive_none_runs', len(nn), 'runs with additive = none@-')
for k, n in sorted(C(r['additive_conf'] or 'blank' for r in nn).items()):
    put('additive_none_conf_' + k, n, 'runs with none@- by additive_conf')
put('additive_none_conf_full_text_or_abstract_only', sum(1 for r in nn if r['additive_conf'] in ('full_text', 'abstract_only')), 'runs with none@- labelled full_text or abstract_only (a count of labels, not of what the papers state)')
# sampling time moved to the notes (re-review 4, point 2)
put('sampling_time_moved_to_notes', sum(1 for v in notes.values() if 'E反映：sampling_time_h「' in v and '」→「空」' in v and ('E0155' in v or 'E0478' in v)),
    'runs whose inferred sampling time was moved from sampling_time_h to the notes')
# coordinates: known caveats together
put('coord_note_PRJNA913882', sum(1 for r in R if r['lat_lon_note'] == 'coordinate_differs_from_paper'), 'runs whose archive coordinate differs from the paper')

# ---------------------------------------------------------------- write
dup = [k for k, n in C(k for k, _, _ in OUT).items() if n > 1]
if dup:
    sys.exit(f'N_numbers: duplicate keys {dup}; every key must name one number')
w = csv.writer(open(A.out, 'w', encoding='utf-8', newline='') if A.out else sys.stdout, delimiter='\t', lineterminator='\n')
w.writerow(['key', 'value', 'definition'])
w.writerows(OUT)
if A.out:
    print(f'{len(OUT)} numbers written to {A.out}')
