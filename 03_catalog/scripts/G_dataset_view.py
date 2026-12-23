#!/usr/bin/env python3
"""Write the English-labelled dataset view (the Hugging Face tables) from the rebuilt catalog.

Reads (all in this repository; run F_merge.py first):
  03_catalog/public_data_catalog_v1.tsv, 03_catalog/paper_map_v1.tsv, 02_plan/01_variety_map_v1.tsv
Writes 03_catalog/dataset_view/: runs.tsv, curation_notes_ja.tsv, papers.tsv, variety_map.tsv
(runs.tsv also gets lat_lon_src and lat_lon_note, computed here from raw/A_runs_*.tsv; see the function latlon_src)
and compares each with the sha256 of the released dataset (DATASET_SHA below).

Not produced here: flavor_measurements.tsv, process_term_map.tsv and paper_licenses.tsv. Their source tables also
hold rows that are not released (values from papers that are not CC BY 4.0, verbatim sensory text, internal terms),
so they are released only as the finished tables in the dataset.

--farm-mode: asis (as released in v1) | mask (private farm names masked, coordinates to 2 decimals)
             | region (farm names of private and coded farms removed, coordinates to 1 decimal)
Only 'asis' is expected to match DATASET_SHA.
Usage (from the repository root): python3 -I 03_catalog/scripts/G_dataset_view.py [--farm-mode asis]
Comments and controlled Japanese values are kept as in the packaging code used for v1.
"""
import argparse, collections, csv, hashlib, os, re, sys

csv.field_size_limit(10**9)
HERE = os.path.dirname(os.path.abspath(__file__))
CAT = os.path.dirname(HERE)                           # 03_catalog
PLAN = os.path.join(os.path.dirname(CAT), '02_plan')
HF = os.path.join(CAT, 'dataset_view')
DATASET_SHA = {
    'runs.tsv': '342ff7148d57ac5b70b9ee63c5c68e9c8949ca1da5022e928f6c900afa794955',
    'curation_notes_ja.tsv': '03f41cffa0c1a49157e93a4a837251d2c489b9dce4f9c775cbbc58319a1792e3',
    'papers.tsv': '10139273bef4d5d3c576f44fe2458c165778d5dd839a177f10c41abaa371a671',
    'variety_map.tsv': 'e7ce9b0c001f66518538fb466bb1c98a345b5867c15acf2e224e863c57208c88',
}
# internal file paths in two notes of papers.tsv were replaced after packaging (2026-12-20). Since the later fix of the same day the
# input tables already carry the replacement, so this list no longer changes anything; it is kept for older inputs
PAPER_NOTE_FIX = [('（parts/D3_雲南の重複_v1.md）', '（内部の照合の記録・公開に含まない）'),
                  ('（parts/D5_work/search_results.txt）', '（検索の記録は内部・公開に含まない）')]

ap = argparse.ArgumentParser()
ap.add_argument('--farm-mode', choices=['asis', 'mask', 'region'], default='asis')
A = ap.parse_args()

def rd(p):
    with open(p, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def wr(p, cols, rows):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


# ---------- 値の英訳（決まった語だけ。自由な文は *_ja の列にそのまま残す） ----------
CONF = {'本文': 'full_text', '要旨のみ': 'abstract_only', 'メタデータ': 'metadata', '推測': 'inferred', '未確認': 'unverified', '': ''}
SAMPLE_TYPE = {'その他': 'other', 'ムシラージ': 'mucilage', '不明': 'unknown', '果実': 'fruit', '発酵水': 'fermentation_water', '豆': 'bean', '': ''}
CLASS = {'コア': 'core', '周辺': 'peripheral'}
OXC = {'開放': 'open', '半密閉': 'semi_closed', '密閉': 'sealed', '不明': 'unknown', 'not_applicable': 'not_applicable'}
CMP = {'ウォッシュド': 'washed', 'ナチュラル': 'natural', 'パルプドナチュラル': 'pulped_natural', '嫌気': 'anaerobic_sealed',
       'その他': 'other', '不明': 'unknown', 'not_applicable': 'not_applicable'}
STARTER = {'あり': 'yes', 'なし': 'no', '不明（空欄）': 'unknown', 'not_applicable': 'not_applicable'}
SAME = {'はい': 'yes', '分からない': 'unknown', 'not_applicable': 'not_applicable', '': ''}
VERD = {'正': 'correct', '正・欄の意味ずれ': 'correct;field_semantics_shift', '印が強すぎる': 'confidence_too_high',
        '印が強すぎる・欄の意味ずれ': 'confidence_too_high;field_semantics_shift', '違い': 'wrong', '違い・欄の意味ずれ': 'wrong;field_semantics_shift',
        '根拠が無い': 'no_evidence', '根拠が無い・欄の意味ずれ': 'no_evidence;field_semantics_shift',
        '照合できない・欄の意味ずれ': 'cannot_verify;field_semantics_shift', '照合できない': 'cannot_verify'}
ADDITIVE_JA = {'（市販 2 株の混合・株名非公開）': ' (commercial blend of 2 strains; strain names undisclosed)',
               '（スターターの培地）': ' (starter growth medium)',
               '[20 g/60 L の培養液のうち 10 L]': '[10 L of a 20 g/60 L culture]'}
UNIT_TIME = {'分からない': 'unknown', '発酵の前': 'before_fermentation', '乾燥の途中': 'during_drying', '0（推測）': '0',
             '槽に入れる前': 'before_tank', '0（意図した発酵の工程なし）': '0'}
SRCLOC = [('（補足・PDF の文字から読んだ）', ' (supplement; read from PDF text)'), ('（本文の表・XML から読んだ）', ' (main-text table; read from XML)'),
          ('（補足・手で写した）', ' (supplement; transcribed manually)')]
VARNOTE = [('WCR に無い', 'not in WCR catalog'), ('Cenicafé の品種', 'Cenicafé variety'), ('品種群', 'variety group'),
           ('WCR は群の説明を T8667 等に置く', 'WCR describes the group under T8667 etc.'), ('と推測', ' (inferred)'),
           ('品種ではない', 'not_a_variety'), ('著者名', 'author name'), ('国名', 'country name'), ('地名', 'place name'),
           ('種の通称', 'common name of species'), ('Conilon 群', 'Conilon group'), ('不明', 'unknown'), ('—', '-'),
           ('（', ' ('), ('）', ')'), ('・', '; ')]
STUDY_JA = [('農園', 'farms'), ('雲南', 'Yunnan'), ('ウォッシュド', 'washed'), ('ドライ・セミドライ', 'dry-semidry'),
            ('強化発酵', 'enhanced-fermentation'), ('標高の果実', 'altitude-fruits'), ('7-1系', '7-1-series')]


def region(v):
    v = v.replace('不明（細菌のITSと登録・要確認）', 'unknown(registered_as_bacterial_ITS;to_check)')
    v = v.replace('領域不明', 'unknown').replace('混在:', 'mixed:')
    return 'unknown' if v == '不明' else v.replace('-不明', '-unknown')


def lab(v):
    v = v.replace('YAU-昆明（雲南農業大学）', 'YAU-Kunming (Yunnan Agricultural University)')
    return v.replace('単独:', 'single:')


def study(v):
    for a, b in STUDY_JA:
        v = v.replace(a, b)
    return v


def layer(v):
    if v.startswith('not_applicable'): return 'not_applicable'
    return {'上': 'top', '中': 'middle', '中（middle）': 'middle', '底（bottom）': 'bottom', '表面（surface）': 'surface', '': ''}.get(v, v)


def pairing(v):
    if v.startswith('別の群'): return 'independent_groups'
    return {'対': 'paired', '分からない': 'unknown', 'not_applicable': 'not_applicable', '': ''}.get(v, v)


def unit_conf(v):
    if not v: return ''
    if v == '分からない': return 'unknown'
    if v.startswith('本文（設計）／BioSample') and v.endswith('run と袋の対応は未確認'): return 'full_text+metadata(run_to_unit_unconfirmed)'
    if v.startswith('本文（設計）／BioSample'): return 'full_text+metadata'
    if v.startswith('本文（設計）／時刻は推定'): return 'full_text+inferred_time'
    if v.startswith('本文（設計）／記号') or v.startswith('本文（時点・n）／記号'): return 'full_text+inferred_from_sample_codes'
    if v.startswith('本文'): return 'full_text'
    if v.startswith('記号からの推し（要旨'): return 'inferred_from_sample_codes(abstract_only)'
    if v.startswith('記号からの推し'): return 'inferred_from_sample_codes'
    return v


def rep_kind(v):
    if not v: return ''
    if v.startswith('別の槽'): return 'separate_vessel'
    if v.startswith('同じ槽の層'): return 'same_vessel_layers'
    if v.startswith('分からない'): return 'unknown'
    return v


def second_check(v):
    out = []
    for p in v.split('；'):
        if '=' not in p: continue
        p = re.sub(r'^E\d+:', '', p)
        f, verdict = p.split('=', 1)
        out.append(f'{f}={VERD.get(verdict, verdict)}')
    return ';'.join(out)


# ---------- 農園の出し方 ----------
INSTITUTION = re.compile(r'(Station|Nestlé|Experimental|Co\., Ltd\.|Cenicafé|research)', re.I)
CODE = re.compile(r'^(F\d+|CF\d+|\d+|farm_[A-Z])$')   # farm_A＝PRJNA913882 の農園の記号（2026-12-20 の決め・名は出さない）


def farm_kind(farm):
    """'' / code（記号・番号）/ institution（研究所・会社）/ private（個人の農園の名）"""
    if not farm: return ''
    name = farm.split(':', 1)[1] if ':' in farm else farm
    if CODE.match(name): return 'code'
    if INSTITUTION.search(name): return 'institution'
    return 'private'


def parse_latlon(s):
    s = s.strip()
    m = re.match(r'^([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])$', s)
    if m:
        la = float(m.group(1)) * (1 if m.group(2) == 'N' else -1)
        lo = float(m.group(3)) * (1 if m.group(4) == 'E' else -1)
        dec = max(len(m.group(1).split('.')[1]) if '.' in m.group(1) else 0, len(m.group(3).split('.')[1]) if '.' in m.group(3) else 0)
        return la, lo, dec
    m = re.match(r'^(-?[\d.]+)\s+(-?[\d.]+)$', s)
    if m:
        dec = max(len(x.split('.')[1]) if '.' in x else 0 for x in m.groups())
        return float(m.group(1)), float(m.group(2)), dec
    return None


def fmt_latlon(la, lo, nd):
    return f"{abs(la):.{nd}f} {'N' if la >= 0 else 'S'} {abs(lo):.{nd}f} {'E' if lo >= 0 else 'W'}"


# ---------- 座標の出どころ（再レビュー 2・9、2026-12-20） ----------
# lat_lon_src：archive＝登録（INSDC・NGDC GSA・MG-RAST の run の表 raw/A_runs_*.tsv）と文字まで同じ／
#   archive_rounded＝登録の値を小数点以下の桁を減らして写した／inferred_same_project＝その試料の登録は読んでおらず、同じプロジェクトの別の試料と同じと推測した
#   （PRJCA061024 の 12 run。raw/A_runs_gsa.tsv の _checked が「未確認」の行。国・場所・採取日も同じ推測）／changed＝どれでもない（今の表には 0 件）／paper＝登録の欄が空で、論文から補った（どの論文かは curation_notes_ja）
# lat_lon_note：座標が run の農園の位置と違う、または違う恐れがあると分かっている行だけ（全部を照らしたのではない）
REG = {}
for f in ('A_runs_all.tsv', 'A_runs_gsa.tsv', 'A_runs_mgrast.tsv'):
    for a_ in rd(os.path.join(CAT, 'raw', f)):
        REG.setdefault(a_['run_accession'], a_)
KNOWN_OFF = {'SRR34971511': 'coordinate_far_from_stated_site'}   # PRJNA1305218：site は Filandia（コロンビア）、座標は 60.17N 24.94E（ヘルシンキ付近）


def latlon_src(r):
    v = r['lat_lon'].strip()
    if not v:
        return ''
    a_ = REG.get(r['run_accession'], {})
    if '"_checked": "未確認' in (a_.get('biosample_attributes_json') or ''):
        return 'inferred_same_project'
    reg = (a_.get('lat_lon') or '').strip()
    if v == reg:
        return 'archive'
    if not reg:
        return 'paper'
    a_, b_ = parse_latlon(v), parse_latlon(reg)
    if a_ and b_ and a_[2] < b_[2] and round(b_[0], a_[2]) == round(a_[0], a_[2]) and round(b_[1], a_[2]) == round(a_[1], a_[2]):
        return 'archive_rounded'
    return 'changed'


def latlon_note(r):
    if not r['lat_lon'].strip():
        return ''
    if r['run_accession'] in KNOWN_OFF:
        return KNOWN_OFF[r['run_accession']]
    a_ = REG.get(r['run_accession'], {})
    if r['bioproject'] == 'PRJNA940080' and a_.get('library_name') and a_['library_name'] != r['sample_alias']:
        return 'sample_name_differs_from_library_name'
    # 再レビュー4 の 5（2026-12-20）：PRJNA913882 の論文 10.3390/foods12010037 §2.1 が書く農園の座標（度分秒）は、
    # 登録の座標と約 7.2 km 違う。どちらが農園の位置かは確かめていない（未確認）
    if r['bioproject'] == 'PRJNA913882':
        return 'coordinate_differs_from_paper'
    return ''


# ---------- 1. runs ----------
runs = rd(os.path.join(CAT, 'public_data_catalog_v1.tsv'))
FREE_JA = ['process_raw', 'linked_material', 'unit_arm', 'tank_id', 'lot_id', 'batch_date', 'unit_source', 'unit_key']
out, notes, farm_stats = [], [], collections.Counter()
for r in runs:
    o = dict(r)
    for c in [k for k in r if k.endswith('_conf') and k != 'unit_conf']:
        o[c] = CONF.get(r[c], r[c])
    o['sample_type'] = SAMPLE_TYPE.get(r['sample_type'], r['sample_type'])
    o['target_region'] = region(r['target_region'])
    o['region_std'] = region(r['region_std'])
    o['marker'] = 'unknown' if r['marker'] == '不明' else r['marker']
    o['variety'] = r['variety'].replace('不明', 'unknown')
    o['variety_raw'] = r['variety_raw'].replace('不明', 'unknown')
    o['class'] = CLASS[r['class']]
    o['lab'] = lab(r['lab'])
    o['study_group'] = study(r['study_group'])
    o['oxygen_class'] = OXC[r['oxygen_class']]
    o['compare_class'] = CMP[r['compare_class']]
    o['starter'] = STARTER[r['starter']]
    a = r['additive']
    for k, v in ADDITIVE_JA.items(): a = a.replace(k, v)
    o['additive'] = a
    o['layer'] = layer(r['layer'])
    o['pairing'] = pairing(r['pairing'])
    o['same_batch'] = SAME.get(r['same_batch'], r['same_batch'])
    o['unit_conf'] = unit_conf(r['unit_conf'])
    o['rep_kind'] = rep_kind(r['rep_kind'])
    o['rep_kind_note_ja'] = r['rep_kind'] if r['rep_kind'] not in ('', 'not_applicable', '別の槽', '同じ槽の層・深さ', '分からない') else ''
    o['second_check'] = second_check(r['e_check'])
    o['unit_time_h'] = UNIT_TIME.get(r['unit_time_h'], r['unit_time_h'])
    o['unit_time_note_ja'] = r['unit_time_h'] if r['unit_time_h'] in UNIT_TIME and '（' in r['unit_time_h'] else ''
    for c in FREE_JA:
        o[c + ('_ja' if c != 'process_raw' else '')] = r[c]
    # 農園の出し方
    fk = farm_kind(r['farm'])
    o['farm_kind'] = fk
    o['lat_lon_src'] = latlon_src(r)
    o['lat_lon_note'] = latlon_note(r)
    ll = parse_latlon(r['lat_lon']) if r['lat_lon'] else None
    farm_stats[(r['bioproject'], fk, ll[2] if ll else None)] += 1
    if A.farm_mode == 'mask':
        if fk == 'private':
            o['farm'] = r['farm'].split(':', 1)[0] + ':masked'
        if ll and ll[2] > 2: o['lat_lon'] = fmt_latlon(ll[0], ll[1], 2)
    elif A.farm_mode == 'region':
        if fk in ('private', 'code'):
            o['farm'] = ''
        if ll and ll[2] > 1: o['lat_lon'] = fmt_latlon(ll[0], ll[1], 1)
    notes.append({'run_accession': r['run_accession'], 'bioproject': r['bioproject'], 'notes_ja': r['notes']})
    out.append(o)

# 伏せる／丸める時は、個人の農園の名を他の欄（site・country・自由な文）からも外す
if A.farm_mode != 'asis':
    PRIVATE = sorted({r['farm'].split(':', 1)[1] for r in runs if farm_kind(r['farm']) == 'private'} | {'Chuá'}, key=len, reverse=True)  # Chuá＝自由な文で「Chuá 農園」と書かれる
    rep = 'masked' if A.farm_mode == 'mask' else ''
    for row in out + notes:
        for c, v in row.items():
            if c in ('farm',) or not isinstance(v, str): continue
            for name in PRIVATE:
                if name in v:
                    v = v.replace(name, rep or '(farm)')
            row[c] = re.sub(r',\s*$', '', v)

RUN_COLS = ("run_accession experiment_accession biosample sample_alias bioproject study_accession_ena class lab study_group paper_doi "
            "country site lat_lon lat_lon_src lat_lon_note collection_date sample_type assay target_region region_std marker platform bases "
            "process process_family process_raw process_src process_conf "
            "variety variety_raw variety_src variety_conf altitude_m altitude_src altitude_conf "
            "farm farm_kind farm_src farm_conf ferm_time_h ferm_time_src ferm_time_conf ferm_total_h sampling_time_h "
            "oxygen oxygen_class oxygen_src oxygen_conf temperature_c temperature_src temperature_conf "
            "additive additive_src additive_conf starter compare_class compare_conf "
            "unit_time_h unit_time_note_ja layer rep_kind pairing same_batch unit_conf rep_kind_note_ja unit_arm_ja tank_id_ja lot_id_ja batch_date_ja unit_source_ja unit_key_ja "
            "linked_material_ja second_check").split()
wr(os.path.join(HF, 'runs.tsv'), RUN_COLS, out)
wr(os.path.join(HF, 'curation_notes_ja.tsv'), ['run_accession', 'bioproject', 'notes_ja'], notes)

# ---------- 2. papers ----------
def fix_note(v):
    for a_, b_ in PAPER_NOTE_FIX:
        v = v.replace(a_, b_)
    return v


FT = {'OA本文': 'open_access_full_text', '取得できない': 'not_retrieved', '要旨のみ': 'abstract_only'}
# paper_names_project (added 2026-12-20, re-review 3, point 1): does the text of this paper that we could read
# (full text, data-availability statement or abstract) name this accession?  yes / no / '' (no paper linked).
# Checked by searching the saved copies of each paper for the accession (internal script x60, not included).
# 'no' = the abstract only, or a text that names other accessions; every other linked paper names the project.
PAPER_DOES_NOT_NAME = {
    ('PRJNA1089065', '10.1016/j.lwt.2024.117298'), ('PRJNA1088924', '10.1016/j.lwt.2024.117298'),
    ('PRJNA666881', '10.1111/1758-2229.12921'), ('PRJNA1379250', '10.1007/s10658-026-03213-6'),
    ('PRJEB94051', '10.1016/j.foodchem.2026.147895'), ('PRJNA1089976', '10.3390/fermentation10080435'),
    ('PRJNA1089988', '10.3390/fermentation10080435'), ('PRJNA706460', '10.1016/j.foodres.2022.111605'),
    ('PRJNA1578607', '10.1002/fsn3.72145'), ('PRJEB38035', '10.1111/1750-3841.17583'),
}
pp = []
for p in rd(os.path.join(CAT, 'paper_map_v1.tsv')):
    pp.append({'bioproject': p['bioproject'], 'class': CLASS.get(p['class'], p['class']), 'study_group': study(p['study_group']),
               'n_runs': p['n_runs'], 'doi': p['doi'], 'pmid': p['pmid'],
               'paper_names_project': ('' if not p['doi'] else 'no' if (p['bioproject'], p['doi']) in PAPER_DOES_NOT_NAME else 'yes'),
               'title': p['title'].replace('（論文が見つからない）', '(no paper found)').replace('(同上)', '(same as above)').replace(' ほか ', ' et al. ').replace('（', ' (').replace('）', ')').replace('・', '; '),
               'year': p['year'],
               'fulltext_access': FT.get(p['fulltext'], p['fulltext']), 'sample_alias_pattern': p['sample_alias_pattern'],
               'mapping_note_ja': fix_note(p['mapping_note'])})
wr(os.path.join(HF, 'papers.tsv'), list(pp[0].keys()), pp)

# ---------- 5. 品種の対応表（WCR の説明文の写しは入力の表の時点で外してあり、URL だけが残る） ----------
vm = rd(os.path.join(PLAN, '01_variety_map_v1.tsv'))
for v in vm:
    v['conf'] = CONF.get(v['conf'], v['conf'])
    for col in ('canonical_name', 'variety_value'):
        for a_, b_ in VARNOTE: v[col] = v[col].replace(a_, b_)
        v[col] = v[col].strip()
    v['note_ja'] = v.pop('note')
wr(os.path.join(HF, 'variety_map.tsv'), ['term_raw', 'species', 'canonical_name', 'variety_value', 'wcr_url', 'match_type', 'where_seen', 'note_ja', 'conf'], vm)

# ---------- check against the released dataset ----------
bad = 0
for name, want in DATASET_SHA.items():
    got = hashlib.sha256(open(os.path.join(HF, name), 'rb').read()).hexdigest()
    ok = got == want
    bad += not ok
    print(f"{name:<24} {got[:16]}  {'matches the released dataset' if ok else 'DIFFERS from the released dataset'}")
if A.farm_mode == 'asis' and bad:
    sys.exit(1)
