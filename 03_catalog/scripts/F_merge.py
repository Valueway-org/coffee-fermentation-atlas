#!/usr/bin/env python3
"""parts/D1〜D6（＋アーカイブの取得の GSA の周辺）を 1 本の目録にまとめ、第 2 段の判定の集計を出す。

使い方：  python3 scripts/F_merge.py   （03_catalog/ で流す。外へは何も送らない・読むのは手元のファイルだけ）

入力：
  parts/D<n>_catalog.tsv・parts/D<n>_paper_map.tsv（n=1..6）
  parts/A_*_catalog.tsv・parts/A_*_paper_map.tsv（GSA と MG-RAST の分）
  10_target_projects_v1.tsv（区分＝コア／周辺）
  raw/A_runs_all.tsv（run の総数の照合）
  parts/E_work/judged_v1.tsv（監査の当否。読む列＝run・sid・col・verdict・time_sem）
  ../02_plan/01_variety_map_v1.tsv（品種の正の名前）
  ../05_reanalysis/04_mixed_run_split_v1.tsv・02_region_calls_all_runs_v1.tsv（読みで見た領域）・10_unit_table_v1.3.tsv（単位）
出力：
  public_data_catalog_v1.tsv（1 行＝1 run・型の 43 列＋F が足した列）
  paper_map_v1.tsv
  F_work/F_summary.md（判定の表）・F_work/F_summary.json（重複・直しの記録は F_summary.md の頭）
"""
import csv, collections, glob, json, os, re, sys

csv.field_size_limit(10**9)
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
os.makedirs('F_work', exist_ok=True)

TYPE_COLS = ("run_accession experiment_accession biosample sample_alias bioproject study_accession_ena country site "
             "lat_lon collection_date sample_type assay target_region platform bases process process_raw process_src "
             "process_conf variety variety_src variety_conf altitude_m altitude_src altitude_conf farm farm_src farm_conf "
             "ferm_time_h ferm_time_src ferm_time_conf ferm_total_h sampling_time_h oxygen oxygen_src oxygen_conf "
             "temperature_c temperature_src temperature_conf additive additive_src additive_conf notes").split()
F_COLS = ['part', 'class', 'lab', 'study_group', 'paper_doi','region_std', 'marker', 'process_family', 'oxygen_class',
          'compare_class', 'compare_conf', 'starter', 'linked_material', 'dedup', 'e_check']

# 同じ研究（同じ試料・同じ槽を別の BioProject に分けて登録した物）＝独立の研究として数えない。
# 根拠＝各 D のメモ（parts/D*_メモ.md）・D3_雲南の重複_v1.md（internal record, not included）。
STUDY = {
    'PRJEB30537': 'S-Zhang2019-雲南', 'PRJEB30538': 'S-Zhang2019-雲南', 'PRJEB31746': 'S-Zhang2019-雲南',
    'PRJEB29145': 'S-Nanegal2015', 'PRJEB24129': 'S-Nanegal2015',
    'PRJNA977378': 'S-Cenicafe-Cesar20農園', 'PRJNA977712': 'S-Cenicafe-Cesar20農園',
    'PRJNA940080': 'S-Cenicafe-Quindio20農園', 'PRJNA1305218': 'S-Cenicafe-Quindio20農園',
    'PRJNA992233': 'S-Shen2023-雲南ウォッシュド', 'PRJNA992238': 'S-Shen2023-雲南ウォッシュド',
    'PRJNA1088924': 'S-雲南-強化発酵', 'PRJNA1089065': 'S-雲南-強化発酵',
    'PRJNA1089976': 'S-雲南-ドライ・セミドライ', 'PRJNA1089988': 'S-雲南-ドライ・セミドライ',
    'PRJNA1251849': 'S-雲南-標高の果実', 'PRJNA1251855': 'S-雲南-標高の果実',
    'PRJNA1251858': 'S-雲南-GB/RB', 'PRJNA1251860': 'S-雲南-GB/RB',
    'PRJNA1247230': 'S-雲南-CF/NF', 'PRJNA1247244': 'S-雲南-CF/NF',
    'PRJNA1578607': 'S-雲南-7-1系', 'PRJNA1578613': 'S-雲南-7-1系',
}
# 研究室（独立さの単位・v1.1 で追加）。出どころ＝審査の R_審査/R_数え直し_v1.md §1-4（著者の所属を本文 XML から引いた＝scripts/R_affil.py。R_審査/ と R_affil.py は internal record, not included）。
# 載っていない BioProject は単独（'単独:<BioProject>'）。雲南農業大学の論文の無い 4 つと PRJNA1012468 は R の推測。
LAB = {}
for _lab, _ps in {
    'YAU-昆明（雲南農業大学）': ['PRJNA1088924', 'PRJNA1089065', 'PRJNA1089976', 'PRJNA1089988', 'PRJNA1247230', 'PRJNA1247244',
                         'PRJNA1251849', 'PRJNA1251855', 'PRJNA1251858', 'PRJNA1251860', 'PRJNA1578607', 'PRJNA1578613',
                         'PRJNA992233', 'PRJNA992238'],
    'VUB+Nestlé': ['PRJEB14106', 'PRJEB24129', 'PRJEB29145', 'PRJEB30537', 'PRJEB30538', 'PRJEB31746'],
    'Cenicafé': ['PRJNA1254155', 'PRJNA1305218', 'PRJNA940080', 'PRJNA977378', 'PRJNA977712'],
    # M-8（S0 §8・作成者の決め 2026-12-19）：PRJEB67468 は本文の所属 1〜3 と BioProject の登録機関が Universidad de los Andes。Cenicafé は共著（所属 4）だけ。
    'Universidad de los Andes': ['PRJEB67468'],
    'UFV/IFES-Venda Nova': ['PRJNA1012468', 'PRJNA1031157', 'PRJNA1479068', 'PRJNA626678'],
    # M-7（S0 §8）：PRJNA666881 は BioProject の登録機関が Federal University of Parana（raw/bioproject_xml/e0022ba5672cb2b1.xml＝s06 が取った XML の控え・internal record, not included）。v1.1 までは単独。
    'UFPR': ['PRJNA1302651', 'PRJNA913882', 'PRJNA666881'],
}.items():
    for _p in _ps:
        LAB[_p] = _lab

# BioSample が発酵の単位（槽・ロット・農園）の数を表さない物（審査の B-2）。試料の数を読む時の注記。
UNIT_NOTE = {
    'PRJNA1267765': '55 run／1 BioSample（反復は run）',
    'PRJNA913882': '30 run／1 BioSample＝1 つの槽の層×時点',
    'PRJNA1120893': '36 run／6 BioSample＝区ごとに 1 つ・反復は run',
    'PRJNA666881': '36 run／5 BioSample',
}

LINKED = {
    'PRJEB30537': '同じ研究の ITS1＝PRJEB30538・ショットガン＝PRJEB31746（10.3389/fmicb.2019.02621）',
    'PRJEB30538': '同じ研究の 16S-V4＝PRJEB30537・ショットガン＝PRJEB31746',
    'PRJEB31746': '同じ研究のアンプリコン＝PRJEB30537（16S）・PRJEB30538（ITS1）',
    'PRJEB29145': '同じ槽のショットガン＝PRJEB24129（D4 メモ）',
    'PRJEB24129': '同じ槽のアンプリコン＝PRJEB29145（D4 メモ）',
    'PRJNA977378': '同じ試料の ITS2＝PRJNA977712',
    'PRJNA977712': '同じ試料の 16S-V3V4＝PRJNA977378',
    'PRJNA940080': '同じバッチのショットガン＝PRJNA1305218（D5 メモ・S1 Table が一致）',
    'PRJNA1305218': '同じバッチのアンプリコン＝PRJNA940080（D5 メモ）',
    'PRJNA992233': '同じ試料の ITS1＝PRJNA992238', 'PRJNA992238': '同じ試料の 16S＝PRJNA992233',
    'PRJNA1088924': '同じ試料の ITS1＝PRJNA1089065', 'PRJNA1089065': '同じ試料の 16S＝PRJNA1088924',
    'PRJNA1089976': '同じ試料の ITS1＝PRJNA1089988', 'PRJNA1089988': '同じ試料の 16S＝PRJNA1089976',
    'PRJNA1251849': '同じ試料の ITS＝PRJNA1251855', 'PRJNA1251855': '同じ試料の 16S＝PRJNA1251849',
    'PRJNA1251858': '対の ITS＝PRJNA1251860', 'PRJNA1251860': '対の 16S＝PRJNA1251858',
    'PRJNA1247230': '対の ITS＝PRJNA1247244', 'PRJNA1247244': '対の 16S＝PRJNA1247230',
    'PRJNA1578607': '対の ITS＝PRJNA1578613（推測）', 'PRJNA1578613': '対の 16S＝PRJNA1578607（推測）',
    'PRJNA1031157': '同じ設計・同じ町の別の試料＝PRJNA1012468（D6 メモ・重複ではない）',
    'PRJNA1012468': '同じ設計・同じ町の別の試料＝PRJNA1031157（D6 メモ・重複ではない）',
}

REGION_STD = {
    '16S-V4': ('16S-V4', '16S'), '16S-V3V4': ('16S-V3V4', '16S'), '16S-V5V7': ('16S-V5V7', '16S'),
    '16S-V1V2': ('16S-V1V2', '16S'), '16S-領域不明': ('16S-不明', '16S'), '16S-不明': ('16S-不明', '16S'),
    'ITS1': ('ITS1', 'ITS'), 'ITS2': ('ITS2', 'ITS'), 'ITS-領域不明': ('ITS-不明', 'ITS'), 'ITS-不明': ('ITS-不明', 'ITS'),
    '18S-領域不明': ('18S-不明', '18S'),
    '16S-V4+ITS1': ('混在:16S-V4+ITS1', '16S+ITS'), '16S-V3V4+ITS2': ('混在:16S-V3V4+ITS2', '16S+ITS'),
    'shotgun': ('shotgun', 'shotgun'),
}


# S4 の点検（2026-12-19・作成者経由）：PRJEB29145 の 16S-V4 の 7 run は、t2（読みの頭のプライマーで領域を照らす）で一致にならず止めた。
# 読みの頭に 16S（515F/806R）と ITS（ITS1F 側/ITS2 側）の両方がある＝1 run に 16S-V4 と ITS1 が混在（PRJEB14106 と同じ形）。
# 根拠（logs/ と out/ は internal record, not included）＝05_reanalysis/logs/S4_S03_PRJEB29145_16S-V4.log・05_reanalysis/out/PRJEB29145/t2v2_region_16S-V4.tsv（verdict=止める）・
# 05_reanalysis/02_region_calls_all_runs_v1.tsv（読みの頭の数：16S と ITS の両方）。
S4_MIXED = {'ERR2836168', 'ERR2836169', 'ERR2836171', 'ERR2836172', 'ERR2836173', 'ERR2836174', 'ERR2836175'}


# 作成者の決め（2026-12-19 の後）：PRJEB29145 の 16S-V4 の 28 run を、DL のプライマーの分け
# （05_reanalysis/04_mixed_run_split_v1.tsv）で揃える。しきい値は分けの結果を見る前に固定した（この時、表に PRJEB29145 の行は 0）：
#   run ごとに表の全部の行（pair と single）の n_16S・n_ITS を足し、ITS の割合＝n_ITS／(n_16S＋n_ITS)。
#   割合 ≥ 0.05 → 混在:16S-V4+ITS1。割合 < 0.05 → 16S-V4 のまま。
#   n_16S＋n_ITS が 1,000 未満、または表に行が無い run → 分けでは決めず、S4 の t2 の結果（S4_MIXED）のままにする。
SPLIT_PATH = '../05_reanalysis/04_mixed_run_split_v1.tsv'
SPLIT_ITS_MIN = 0.05
SPLIT_READS_MIN = 1000


def load_split_29145():
    if not os.path.exists(SPLIT_PATH):
        return {}
    s = collections.defaultdict(lambda: [0, 0])
    for x in csv.DictReader(open(SPLIT_PATH), delimiter='\t'):
        if x['bioproject'] == 'PRJEB29145':
            s[x['run_accession']][0] += int(x['n_16S'] or 0)
            s[x['run_accession']][1] += int(x['n_ITS'] or 0)
    return {k: (a, b) for k, (a, b) in s.items() if a + b >= SPLIT_READS_MIN}


SPLIT29145 = load_split_29145()


def split_verdict(r):
    """PRJEB29145 の 16S-V4 の run：分けがあれば (混在か, ITS の割合, n_16S, n_ITS)、無ければ None。"""
    if r['bioproject'] != 'PRJEB29145' or r['target_region'].strip() != '16S-V4' or r['run_accession'] not in SPLIT29145:
        return None
    a, b = SPLIT29145[r['run_accession']]
    f = b / (a + b)
    return f >= SPLIT_ITS_MIN, f, a, b


# ── 読みの頭で領域を揃える規則（作成者の決め・2026-12-19）。
# 結果（02_領域の決め の行・04_混在の分け の PRJEB29145 以外の行）を当てる前に、ここに書いて固定した。読むのは手元の表だけ。
#   入力 A＝05_reanalysis/04_mixed_run_split_v1.tsv（DL がリードをプライマーで分けた数・あれば A を先に使う）
#   入力 B＝05_reanalysis/02_region_calls_all_runs_v1.tsv（DL_03：各ファイルから約 2,000 本のリードにプライマーを当てた結果）
#   R0（A がある run）：run の全部の行の n_16S・n_ITS を足し、少ない側の割合＝min／(n_16S＋n_ITS)。
#       ≥ 0.05 → 混在、< 0.05 → 多い側の 1 つの領域。n_16S＋n_ITS が 1,000 未満なら A では決めず B へ。
#   R1（B）：どのプライマーにも当たらない読み（detail の「-=」の割合・ファイルの平均）が 0.5 を超える run、
#       またはマーカーに当たった数（marker_hits の合計）が 100 未満の run は、読みでは決められない。
#       その run は region_std と marker を「不明」にし、再解析の対象から外す（もとから「不明」の run も含む。下の apply_reads）。
#   R2（B）：marker_hits の 16S と ITS の少ない側の割合が 0.05 以上（両方 > 0）→ 混在。
#   R3（B）：それ以外は多いマーカーの 1 つの領域（18S・26S も同じ扱い）。
#   領域の名前：DL_03 の region_det が「<マーカー>-<区間>」（側のみ・不明 でない）でそのマーカーの物ならそれ。
#       （「混在?:…」は _part が中の「ITS」だけを拾い得る。今の公開の表に「混在?」は 1 つも無い。）
#       無ければ目録の今の値の同じマーカーの部分。それも無ければ「<マーカー>-不明」。
#       混在は「混在:<16S の名前>+<ITS の名前>」。
#   当てない run：shotgun の run と、PRJEB29145 の 16S-V4（上の SPLIT29145 で同じ規則で決めた物）。
READS_PATH = '../05_reanalysis/02_region_calls_all_runs_v1.tsv'
READS_MINOR_MIN = 0.05
READS_UNASSIGNED_MAX = 0.5
READS_HITS_MIN = 100


def _load_reads():
    if not os.path.exists(READS_PATH):
        return {}
    return {x['run_accession']: x for x in csv.DictReader(open(READS_PATH), delimiter='\t')}


def _load_split_all():
    s = collections.defaultdict(lambda: [0, 0])
    if os.path.exists(SPLIT_PATH):
        for x in csv.DictReader(open(SPLIT_PATH), delimiter='\t'):
            s[x['run_accession']][0] += int(x['n_16S'] or 0)
            s[x['run_accession']][1] += int(x['n_ITS'] or 0)
    return {k: tuple(v) for k, v in s.items()}


READS = _load_reads()
SPLIT_ALL = _load_split_all()
MARKERS = ('16S', 'ITS', '18S', '26S')


def _part(name, mk):
    """領域の名前（混在を含む）から、マーカー mk の部分を返す。"""
    if not name:
        return ''
    body = name.split(':', 1)[1] if name.startswith('混在') else name
    for x in body.split('+'):
        x = x.strip()
        if x.startswith(mk) and not x.endswith('側のみ') and not x.endswith('不明'):
            return x if x.startswith(mk + '-') or mk == 'ITS' else ''
    return ''


def _name(mk, det, cur):
    n = _part(det, mk) or _part(cur, mk)
    if mk == 'ITS' and n and not n.startswith('ITS'):
        n = ''
    return n or f'{mk}-不明'


def reads_region(r):
    """読みから決めた (region_std, marker, 根拠の文) を返す。決めない時は None。"""
    run, cur = r['run_accession'], r['region_std']
    x = READS.get(run)
    det = x['region_det'] if x else ''
    a = SPLIT_ALL.get(run)
    if a and sum(a) >= SPLIT_READS_MIN:
        n16, nits = a
        minor = min(n16, nits) / (n16 + nits)
        why = f'R0：DL の分け（05_reanalysis/04_mixed_run_split_v1.tsv）n_16S={n16}・n_ITS={nits}・少ない側 {minor:.3f}'
        if minor >= READS_MINOR_MIN:
            return f'混在:{_name("16S", det, cur)}+{_name("ITS", det, cur)}', '16S+ITS', why
        mk = '16S' if n16 >= nits else 'ITS'
        return _name(mk, det, cur), mk, why
    if not x:
        return None
    hits = {}
    for kv in x['marker_hits'].split(','):
        if '=' in kv:
            k, v = kv.split('=', 1)
            hits[k] = hits.get(k, 0) + int(v)
    fr = [float(m.group(1)) for m in re.finditer(r'(?:^|,|:)-=([0-9.]+)', x['detail'])]
    un = sum(fr) / len(fr) if fr else 0.0
    tot = sum(hits.get(m, 0) for m in MARKERS)
    base = f'B：05_reanalysis/02_region_calls_all_runs_v1.tsv の region_det={det or "空"}・marker_hits={x["marker_hits"] or "空"}・当たらない読み {un:.2f}'
    if un > READS_UNASSIGNED_MAX or tot < READS_HITS_MIN:
        return None
    s16, sits = hits.get('16S', 0), hits.get('ITS', 0)
    if s16 > 0 and sits > 0 and min(s16, sits) / (s16 + sits) >= READS_MINOR_MIN:
        return f'混在:{_name("16S", det, cur)}+{_name("ITS", det, cur)}', '16S+ITS', 'R2：' + base
    mk = max(MARKERS, key=lambda m: hits.get(m, 0))
    return _name(mk, det, cur), mk, 'R3：' + base


def apply_reads(r, log):
    if r['assay'] == 'shotgun' or (r['bioproject'] == 'PRJEB29145' and r['target_region'].strip() == '16S-V4'):
        return
    v = reads_region(r)
    if v is None:
        if r['run_accession'] in READS or r['run_accession'] in SPLIT_ALL:
            log['読み：決めない（当たらない読みが多い・当たりが少ない）'] += 1
            # 旗（値は変えない・結果を見た後に足した注記だけ＝規則は変えていない）：当たった読みのマーカーが目録のマーカーと違う時
            x = READS.get(r['run_accession'])
            if x and x['marker_hits']:
                top = x['marker_hits'].split(',')[0].split('=')[0]
                if top in MARKERS and top not in r['marker'] and '読みの旗：' not in r['notes']:
                    r['notes'] += (f' ／ 読みの旗：当たった読みは {x["marker_hits"]}（region_det={x["region_det"]}）で目録の {r["region_std"]} と違うが、'
                                   f'当たらない読みが {READS_UNASSIGNED_MAX} を超える（または当たり {READS_HITS_MIN} 未満）ので規則 R1 で読みからは決めない')
                    log['読み：旗（R1 で決めないが当たりのマーカーが目録と違う）'] += 1
            # 作成者の決め（2026-12-19）：R1 で決めない run は全部 region_std を「不明」にし、解析の対象から外す。
            if r['region_std'] != '不明':
                old = r['region_std']
                r['region_std'], r['marker'] = '不明', '不明'
                r['notes'] += (f' ／ 解析の対象外（作成者の決め）：region_std「{old}」→「不明」。読みの頭で領域を確かめられない'
                               f'（当たらない読みが {READS_UNASSIGNED_MAX} 超、または当たり {READS_HITS_MIN} 未満＝規則 R1）。target_region は D の値のまま')
                log['読み：R1 の run を不明にして解析の対象外に'] += 1
            else:
                # 再レビュー4 の 6・10（2026-12-20）：もとから「不明」の run にも同じ注を書く（公開の表だけで R1 の 38 run を数えられるように。値は変えない）
                r['notes'] += (f' ／ 解析の対象外（作成者の決め）：region_std はもとから「不明」。読みの頭でも領域を確かめられない'
                               f'（当たらない読みが {READS_UNASSIGNED_MAX} 超、または当たり {READS_HITS_MIN} 未満＝規則 R1）')
                log['読み：R1 の run でもとから不明（注だけ）'] += 1
        return
    new, mk, why = v
    old = r['region_std']
    if new == old:
        log['読み：目録と同じ'] += 1
        return
    r['region_std'], r['marker'] = new, mk
    r['notes'] += (f' ／ 読みの領域：region_std「{old}」→「{new}」（{why}。しきい値は結果を当てる前に F_merge.py に固定＝少ない側 {READS_MINOR_MIN}・'
                   f'当たらない読み {READS_UNASSIGNED_MAX} 超と当たり {READS_HITS_MIN} 未満は決めない。target_region は D の値のまま）')
    log['読み：region_std を直した'] += 1


def region_of(r):
    t = r['target_region'].strip()
    if r['assay'] == 'shotgun':
        return 'shotgun', 'shotgun'
    v = split_verdict(r)
    if v is not None:
        return ('混在:16S-V4+ITS1', '16S+ITS') if v[0] else ('16S-V4', '16S')
    if r['run_accession'] in S4_MIXED:
        return '混在:16S-V4+ITS1', '16S+ITS'
    if r['bioproject'] == 'PRJNA940080' and r['assay'] != 'shotgun':
        # D5（2026-12-19 作成者経由）：read_count が補足 S3+S4 の半分と 39/40 run で一致＝1 run に 16S-V3V4 と ITS2 が入る（メタデータで確定）
        return '混在:16S-V3V4+ITS2', '16S+ITS'
    if t in REGION_STD:
        return REGION_STD[t]
    return '不明', '不明'


def fam(p):
    return p.split(':')[0] if p else ''


def oxy_class(o):
    if o.startswith('sealed'):
        return '密閉'
    if o in ('open', 'open_submerged'):
        return '開放'
    if o == 'closed_unsealed':
        return '半密閉'
    if o == 'not_applicable':
        return 'not_applicable'
    return '不明'


CONF_RANK = {'本文': 0, 'メタデータ': 1, '要旨のみ': 2, '推測': 3, '未確認': 4, '': 5}


def compare(r):
    """比べる区：嫌気（密閉）を先に取り、それ以外は果実の扱いの系統。
    確かさ＝区を決めた欄の確かさ（嫌気は oxygen_conf だけ。v1 では process_conf との弱い方だった＝審査の B-5 を受けて v1.1 で直した）。"""
    pf, oc = fam(r['process']), oxy_class(r['oxygen'])
    if pf == 'not_applicable' or (not pf and oc == 'not_applicable'):
        return 'not_applicable', ''
    if oc == '密閉':
        return '嫌気', r['oxygen_conf']
    if not pf:
        return '不明', ''
    return {'washed': 'ウォッシュド', 'natural': 'ナチュラル', 'pulped_natural': 'パルプドナチュラル',
            'wet_hulled': 'ウェットハル', 'other': 'その他'}[pf], r['process_conf']


NUM = re.compile(r'^-?\d+(\.\d+)?$')


def fix_time(r, log):
    """追記 5（2026-12-19）の意味に直す。D の多くは旧定義（ferm_time_h＝採った時点・ferm_total_h＝発酵の長さ）で書いた。"""
    ft, st, tt = r['ferm_time_h'].strip(), r['sampling_time_h'].strip(), r['ferm_total_h'].strip()
    if 'not_applicable' in (ft, st, tt):
        new = ('not_applicable', 'not_applicable', 'not_applicable') if ft == 'not_applicable' or st == 'not_applicable' else (ft, st, tt)
    elif ft and st and ft != st:
        # 既に ferm_time_h＝発酵の長さ・sampling_time_h＝採った時点で書いた行（D1 の PRJEB14106・D4 の浸漬など）。
        # ferm_total_h に入っているのは発酵の長さ（旧定義）なので、全体の長さとしては空にする。
        new = (ft, st, '')
    elif ft or st:
        samp = st or ft
        new = (tt, samp, '')
    else:
        new = (tt, '', '')
    if new != (ft, st, tt):
        r['ferm_time_h'], r['sampling_time_h'], r['ferm_total_h'] = new
        note = (f'F統合：時間の 3 欄を型の追記 5 の意味に直した（旧 ferm_time_h={ft or "空"}・sampling_time_h={st or "空"}'
                f'・ferm_total_h={tt or "空"} → 発酵の長さ={new[0] or "空"}・採った時点={new[1] or "空"}・収穫から乾燥の終わり={new[2] or "空"}）')
        r['notes'] = (r['notes'] + ' ／ ' if r['notes'] else '') + note
        log[r['bioproject']] += 1


def main():
    proj = {p['bioproject']: p for p in csv.DictReader(open('10_target_projects_v1.tsv'), delimiter='\t')}
    A = {a['run_accession']: a for a in csv.DictReader(open('raw/A_runs_all.tsv'), delimiter='\t')}
    papers = collections.defaultdict(list)
    prows = []
    for f in sorted(glob.glob('parts/D[1-6]_paper_map.tsv')) + sorted(glob.glob('parts/A_*_paper_map.tsv')):
        part = os.path.basename(f).split('_')[0]
        for p in csv.DictReader(open(f), delimiter='\t'):
            p = {k: (v or '') for k, v in p.items() if k}
            p['part'] = part
            prows.append(p)
            if p.get('doi'):
                papers[p['bioproject']].append(p['doi'])

    rows, seen, dups = [], {}, []
    files = sorted(glob.glob('parts/D[1-6]_catalog.tsv')) + sorted(glob.glob('parts/A_*_catalog.tsv'))
    for f in files:
        part = '_'.join(os.path.basename(f).split('_')[:2]) if os.path.basename(f).startswith('A_') else os.path.basename(f).split('_')[0]
        for r in csv.DictReader(open(f), delimiter='\t'):
            r = {k: (r.get(k) or '') for k in TYPE_COLS}
            r['part'] = part
            key = r['run_accession']
            if key in seen:
                dups.append((key, seen[key], part))
                continue
            seen[key] = part
            rows.append(r)

    # 中身の重複（別の run 番号で同じ試料・同じ読み）を BioSample と塩基数で照らす
    by_bs, by_bases = collections.defaultdict(set), collections.defaultdict(set)
    for r in rows:
        if r['biosample']:
            by_bs[r['biosample']].add(r['bioproject'])
        if r['bases'] and r['bases'] != '0':
            by_bases[r['bases']].add(r['run_accession'])
    bs_cross = {k: v for k, v in by_bs.items() if len(v) > 1}
    bases_dup = {k: v for k, v in by_bases.items() if len(v) > 1}

    E = {}
    if os.path.exists('parts/E_work/judged_v1.tsv'):
        for e in csv.DictReader(open('parts/E_work/judged_v1.tsv'), delimiter='\t'):
            v = e['verdict'] + ('・欄の意味ずれ' if e.get('time_sem') == 'ずれ' else '')
            E.setdefault(e['run'], []).append(f"{e['sid']}:{e['col']}={v}")

    tlog, elog = collections.Counter(), collections.Counter()
    for r in rows:
        r['variety_raw'] = r['variety']
        fix_time(r, tlog)
    apply_E(rows, elog)
    apply_table6(rows, elog)
    apply_G(rows, elog)
    apply_M(rows, elog)
    apply_units(rows, elog)
    vmap = load_variety_map()
    for r in rows:
        norm_variety(r, vmap, elog)
    apply_marks(rows, elog)
    for r in rows:
        p = r['bioproject']
        r['class'] = proj.get(p, {}).get('区分', '未登録')
        r['study_group'] = STUDY.get(p, 'S-' + p)
        r['lab'] = LAB.get(p, '単独:' + p)
        r['paper_doi'] = ';'.join(dict.fromkeys(papers.get(p, [])))
        r['region_std'], r['marker'] = region_of(r)
        v = split_verdict(r)
        if v is not None:
            r['notes'] += (f' ／ 分けの判定：DL のプライマーの分け（05_reanalysis/04_mixed_run_split_v1.tsv）で n_16S={v[2]}・n_ITS={v[3]}・ITS の割合 {v[1]:.3f}'
                           f'（しきい値 {SPLIT_ITS_MIN} 以上で混在・分けを見る前に固定）→ region_std＝{r["region_std"]}')
            elog['分け PRJEB29145 の 16S-V4：' + ('混在' if v[0] else '16S-V4 のまま')] += 1
        elif r['run_accession'] in S4_MIXED and 'S4混在：' not in r['notes']:
            r['notes'] += (' ／ S4混在：region_std を「16S-V4」から「混在:16S-V4+ITS1」に（target_region は D の値のまま）。'
                           'S4 の t2 で読みの頭のプライマーが 16S-V4 と一致せず止めた（読みの頭の照合の記録・内部・公開に含まない'
                           '）。読みの頭に 16S と ITS の両方がある（05_reanalysis/02_region_calls_all_runs_v1.tsv）。'
                           'リードをプライマーで振り分けるまで領域の比べに使わない')
            elog['S4 PRJEB29145 の 7 run を混在 16S-V4+ITS1 に'] += 1
        apply_reads(r, elog)
        r['process_family'] = fam(r['process'])
        r['oxygen_class'] = oxy_class(r['oxygen'])
        r['compare_class'], r['compare_conf'] = compare(r)
        r['linked_material'] = LINKED.get(p, '')
        a = r['additive']
        r['starter'] = ('あり' if a.startswith(('starter', 'backslop')) else 'not_applicable' if a == 'not_applicable'
                        else 'なし' if a else '不明（空欄）')
        flags = []
        if r['biosample'] in bs_cross:
            flags.append('BioSample が別プロジェクトにも=' + ','.join(sorted(bs_cross[r['biosample']])))
        if r['bases'] in bases_dup:
            flags.append('塩基数が同じ run あり=' + ','.join(sorted(bases_dup[r['bases']] - {r['run_accession']})))
        r['dedup'] = '；'.join(flags) if flags else '一意（run 番号・BioSample・塩基数）'
        r['e_check'] = '；'.join(E.get(r['run_accession'], []))

    with open('public_data_catalog_v1.tsv', 'w', newline='') as fo:
        w = csv.DictWriter(fo, TYPE_COLS + F_COLS + ['variety_raw'] + [c for _, c in UNIT_COLS], delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

    nruns = collections.Counter(r['bioproject'] for r in rows)
    pc = ['bioproject', 'doi', 'pmid', 'title', 'year', 'fulltext', 'sample_alias_pattern', 'mapping_note']
    with open('paper_map_v1.tsv', 'w', newline='') as fo:
        w = csv.DictWriter(fo, ['part', 'class', 'study_group', 'n_runs'] + pc, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        for p in prows:
            p.update({'class': proj.get(p['bioproject'], {}).get('区分', ''), 'study_group': STUDY.get(p['bioproject'], 'S-' + p['bioproject']),
                      'n_runs': nruns.get(p['bioproject'], 0)})
            w.writerow({k: p.get(k, '') for k in ['part', 'class', 'study_group', 'n_runs'] + pc})

    summarize(rows, A, dups, bs_cross, bases_dup, tlog, prows, elog)


def add_note(r, msg):
    r['notes'] = (r['notes'] + ' ／ ' if r['notes'] else '') + 'E反映：' + msg


def apply_E(rows, log):
    """監査の検め（parts/E_検め_v1.md＝internal record, not included・parts/E_work/judged_v1.tsv）の直す案を、抜いた行だけでなく同じ型の行全部に当てる。
    規則ごとの直したマス数は log（F_work/F_summary.md の頭）に出る。"""
    def setv(r, col, val, rule, msg):
        if r[col] != val:
            old = r[col]
            r[col] = val
            add_note(r, f'{col}「{old or "空"}」→「{val or "空"}」（{msg}）')
            log[rule] += 1

    # 審査の B-3（v1.1）：PRJEB30537 の DM は「機械で除粘した後、清水に沈めて発酵」（process_raw・本文）。
    # 定義 2-1 の mechanical は「発酵させず機械で取る」なので、同じ試料の ITS1 側（PRJEB30538）と同じ underwater_ferm にそろえる。
    for r in rows:
        if r['bioproject'] in ('PRJEB30537', 'PRJEB31746') and r['process'] == 'washed:mechanical' and 'submerged in clean water to ferment' in r['process_raw']:
            r['process'] = 'washed:underwater_ferm'
            add_note(r, 'process「washed:mechanical」→「washed:underwater_ferm」（R の B-3：機械で除粘の後に水中で発酵＝定義 2-1 の mechanical に当たらない。ITS1 側 PRJEB30538 にそろえた）')
            log['R-B3 PRJEB30537 の DM を水中発酵に'] += 1
    zhang_ft = {r['sample_alias']: r['ferm_time_h'] for r in rows if r['bioproject'] == 'PRJEB30537'}
    for r in rows:
        p, a = r['bioproject'], r['sample_alias']
        # 規則 1：加工の前の試料の添加物は not_applicable（E0015・定義 2 の共通の約束）
        if r['process'] == 'not_applicable' and r['additive'] == 'none@-':
            setv(r, 'additive', 'not_applicable', 'E1 加工前の試料の additive', 'E0015 の型')
        # 規則 2：分ける前の共通の時点は両方の区の長さを書く（E 直す案 1・D1 の 12|72 の書き方にそろえる）
        if p in ('PRJEB30538', 'PRJEB31746') and a.replace('_ITS', '') in zhang_ft and zhang_ft[a.replace('_ITS', '')]:
            setv(r, 'ferm_time_h', zhang_ft[a.replace('_ITS', '')], 'E2 雲南 Zhang の時間を PRJEB30537 にそろえる', 'E0167〜E0204・同じ試料の 16S 側の値')
        if p == 'PRJEB29145' and re.match(r'^F(0|4|8|12|16)_', a) and not r['ferm_time_h']:
            setv(r, 'ferm_time_h', '16|64', 'E2 Nanegal の分ける前の時点', '標準 16 h と延長 64 h に共通の槽')
        # 規則 3：工程の長さを最後の採取点から推した値・要旨だけの値の印（E 直す案 1・2）
        if p in ('PRJNA1089065', 'PRJNA1088924', 'PRJNA666881', 'PRJNA992238', 'PRJNA992233', 'PRJNA913882',
                 'PRJNA1578607', 'PRJNA1578613', 'PRJEB38035', 'PRJEB30538', 'PRJEB30537', 'PRJEB31746') \
                and r['ferm_time_h'] not in ('', 'not_applicable') and r['ferm_time_conf'] != '推測':
            setv(r, 'ferm_time_conf', '推測', 'E3 工程の長さの印を推測に', '工程の長さは最後の採取点・区の設計からの推し（E0074・E0145・E0160・E0167 ほか）')
        if p in ('PRJNA1031157', 'PRJNA1120893') and r['ferm_time_h'] not in ('', 'not_applicable') and r['ferm_time_conf'] in ('メタデータ', '本文'):
            setv(r, 'ferm_time_conf', '要旨のみ', 'E3 工程の長さの印を要旨のみに', 'E0331・E0519：長さは要旨の設計で BioSample ではない')
        if r['ferm_time_h'] not in ('', 'not_applicable') and not r['ferm_time_conf']:
            setv(r, 'ferm_time_conf', '推測', 'E3 印が空の工程の長さ', 'E0544・E0921・E0822：src と印が空だった')
        # 規則 4：読めた範囲（要旨）でアクセッションの名指しを確かめられない論文に結び付けた値は 推測（E 直す案 2）
        weak = ((p == 'PRJNA706460' and r['process'] == 'pulped_natural') or p == 'PRJEB38035'
                or (p in ('PRJNA1088924', 'PRJNA1089065') and re.match(r'^F?L', a)))
        if weak:
            for c in [k for k in TYPE_COLS if k.endswith('_conf')]:
                if r[c] == '要旨のみ':
                    setv(r, c, '推測', 'E4 名指しを確かめられない要旨の印を推測に', 'E0824・E0934〜E0951・E0486')
        # 規則 5：温度（E0025・E0032・E0097・E0101）
        if p in ('PRJEB30537', 'PRJEB30538', 'PRJEB31746') and a.startswith('DM') and r['temperature_c'] == '11-15':
            setv(r, 'temperature_c', '13-15', 'E5 雲南 Zhang の DM の温度', 'DM は始め約 15℃・終わり約 13℃。11℃ は DP の終わり')
        if p == 'PRJNA1254155' and r['temperature_c'] == '20':
            if r['oxygen'] == 'open':
                setv(r, 'temperature_c', '25.2-37.7', 'E5 PRJNA1254155 の塊の温度', '室温 20.1＋ΔT 5.1–17.6・temp_kind=mass_measured・SA の記号の対応は推測')
                setv(r, 'temperature_conf', '推測', 'E5 PRJNA1254155 の塊の温度', '記号 A＝SA が推測のため')
            elif r['oxygen'] == 'sealed_self':
                setv(r, 'temperature_c', '20.6-23.8', 'E5 PRJNA1254155 の塊の温度', '室温 20.1＋ΔT 0.5–3.7・temp_kind=mass_measured・SIAF の記号の対応は推測')
                setv(r, 'temperature_conf', '推測', 'E5 PRJNA1254155 の塊の温度', '記号 C＝SIAF が推測のため')
            else:
                add_note(r, 'temp_kind=ambient（室温・対照）'); log['E5 PRJNA1254155 の塊の温度'] += 0
        # 再レビュー3 の 5（2026-12-20）：上の範囲は §3.1 の室温の平均と Figure 1 の塊と部屋の差から計算した処理ごとの範囲。
        # 出どころの欄が §2.1 の室温の設定を指したままだったので §3.1 に直す（試料ごとに測った温度ではない）
        if p == 'PRJNA1254155' and r['temperature_c'] in ('25.2-37.7', '20.6-23.8'):
            setv(r, 'temperature_src', '10.3390/foods14173001|3.1; Figure 1（室温の平均に処理ごとの塊と部屋の差を足した範囲。試料ごとに測った温度ではない）',
                 'E5 PRJNA1254155 の塊の温度の出どころ', '再レビュー3 の 5：範囲は §3.1 から計算')
        # 規則 6：添加物（E0089）
        if p == 'PRJNA1207777' and r['additive'].startswith('water:sterile water'):
            setv(r, 'additive', r['additive'].replace('sterile water', 'water'), 'E6 sterile の掛かり', 'E0089：sterile は flasks に掛かる')
        # 規則 7：農園の欄に地域・村だけ（E0394・E0827・定義 2-4）
        if r['farm'] and re.search(r'village|town|Timbuyacu|Laurel|Palma', r['farm'].split(':', 1)[-1]) and p in ('PRJNA1251849', 'PRJNA1251855', 'PRJEB38035'):
            add_note(r, f'farm の原文＝{r["farm"]}（地域・地名で農園と言えない）')
            setv(r, 'farm', '', 'E7 地域だけの農園を空欄に', 'E0394・E0827')
            r['farm_conf'] = ''
        # 規則 8：品種の種の根拠（E0832）
        if p == 'PRJNA1012468' and r['variety_conf'] == '未確認':
            setv(r, 'variety_conf', '推測', 'E8 PRJNA1012468 の種', '同じ町・同じ設計の 10.1007/s13205-024-04099-z が C. arabica と書く')
        # 規則 9：印が強すぎる個別（E0294・E0469・E0470・E0799・E0657・E0674・E0062）
        if p == 'PRJNA1479068' and re.match(r'^IT(17|18|19|20)_', a):
            for c in ('process_conf', 'ferm_time_conf', 'oxygen_conf', 'temperature_conf', 'additive_conf'):
                if r[c] == '本文':
                    setv(r, c, 'メタデータ', 'E9 本文に無い土の試料の印', 'E0294・E0298：IT17–20 は本文に無い')
        if p == 'PRJEB29145' and a.startswith('PFW'):
            for c in ('process_conf', 'variety_conf'):
                if r[c] == '本文':
                    setv(r, c, '推測', 'E9 PRJEB29145 PFW の印', 'E0469・E0470')
        if p in ('PRJNA977378', 'PRJNA977712') and r['oxygen'] == 'closed_unsealed' and r['oxygen_conf'] == '本文':
            setv(r, 'oxygen_conf', '推測', 'E9 蓋ありの印', 'E0799：unsealed の明記なし')
        if p == 'PRJNA1267765' and r['process'] == 'not_applicable':
            setv(r, 'process_conf', '推測', 'E9 PRJNA1267765 の対照', 'E0657：対照 T25 も乾燥の加工を受ける')
            for c in ('ferm_total_h',):
                if r[c] == 'not_applicable':
                    setv(r, c, '', 'E9 PRJNA1267765 の対照', 'E0674')
        # 作成者の決め（型の追記 6・2026-12-19）は SA を closed_unsealed にしていた。再レビュー2 の 4（2026-12-20）で戻した：
        # この欄は容器の扱いで分ける（field_definitions §7）。原論文 10.3390/foods14173001 §2.1 は SA を「open tank」と書き、
        # 序論も semi-anaerobic を開いた容器の発酵と定める＝open のまま。呼び名（半嫌気）は process_raw と oxygen_src に残る。
        if p == 'PRJNA1254155' and r['oxygen'] == 'open':
            add_note(r, '再レビュー2：oxygen は open（論文 §2.1 が SA を open tank と書く・著者の呼び名は semi-anaerobic）。前の版の closed_unsealed は呼び名から当てた誤り')
            log['R6 PRJNA1254155 の SA を開放の槽に'] += 1
        if p == 'PRJNA1120893' and r['process'] == 'pulped_natural':
            setv(r, 'process', 'washed', '用語対応表 PRJNA1120893 の Pulped を washed に',
                 '追記 6：用語対応表 21〜23 行どおり。pulped_natural（cereja descascado）の可能性あり・本文未確認')
            r['process_conf'] = '推測'
        if p in ('PRJEB30537', 'PRJEB30538') and re.search(r'CB', a) and r['sampling_time_h'] == '0':
            setv(r, 'sampling_time_h', '', 'E9 収穫したての果実の時点', 'E0062：0 h の試料は別に F0 がある')
        # 再レビュー4 の 2（2026-12-20）：監査 E0155・E0478 の指摘の残り。sampling_time_h は ferm_time_h と出どころ・確かさの欄を共にするので、
        # 論文に数の書かれていない（推した・足した）採取時刻は欄から外し、注に移す（値は下の注に残る）
        if p == 'PRJNA666881' and a == 'Coffee fruits' and r['sampling_time_h'] == '0':
            setv(r, 'sampling_time_h', '', 'E10 推した採取時刻を注へ',
                 'E0155：果肉除去の後に採った試料。発酵の 0 h とは書かれていない（発酵の 0 h の試料は別に在る）＝0 は推測')
        if p == 'PRJEB29145' and re.match(r'^S[SE]24_', a) and r['sampling_time_h'] in ('40', '88'):
            setv(r, 'sampling_time_h', '', 'E10 推した採取時刻を注へ',
                 'E0478：発酵（標準 16 h・延長 64 h）＋浸漬 24 h の足し算。論文に採った時刻の数は無く、洗いの時間も書かれていない＝推測')


def apply_table6(rows, log):
    """監査の parts/E_表6の確かめ_v1.md（internal record, not included）の直す案＋作成者の決め（2026-12-19）。16S と ITS の対の食い違いを本文に合わせて揃える。"""
    def setv(r, col, val, rule, msg):
        if r[col] != val:
            old = r[col]
            r[col] = val
            r['notes'] = (r['notes'] + ' ／ ' if r['notes'] else '') + f'表6の直し：{col}「{old or "空"}」→「{val or "空"}」（{msg}）'
            log[rule] += 1

    # Cesar：PRJNA977378（D4）を PRJNA977712（D5）の値に揃える（E §1・§2：D5 が本文に合う）
    its = {pair_key(r['sample_alias']): r for r in rows if r['bioproject'] == 'PRJNA977712'}
    for r in rows:
        if r['bioproject'] != 'PRJNA977378':
            continue
        m = its.get(pair_key(r['sample_alias']))
        if not m:
            continue
        for base in ('additive', 'temperature'):
            col = base if base == 'additive' else 'temperature_c'
            if r[col] != m[col]:
                setv(r, col, m[col], f'T6 Cesar の {base} を PRJNA977712 に', 'E 表6 §1・§2：10.3390/foods13060839 の 2.2・3.2.1・Table S1')
                r[base + '_src'], r[base + '_conf'] = m[base + '_src'], m[base + '_conf']

    # Zhang 2019：DX1CB・DX2CB は加工の前の果実＝not_applicable（E §3-1）。sample_type は空欄＋理由（E §3-2）
    for r in rows:
        if r['bioproject'] not in ('PRJEB30537', 'PRJEB30538'):
            continue
        if re.match(r'^DX\dCB', r['sample_alias']):
            for col in ('additive', 'ferm_time_h', 'sampling_time_h', 'temperature_c'):
                setv(r, col, 'not_applicable', 'T6 Zhang の DXCB を not_applicable に', 'E 表6 §3-1・定義 §2：加工の前の果実')
        elif r['sample_type'] in ('不明', ''):
            # 作成者の決めの更新（E 表6 §5）：参照先の手順からの類推で「豆」。sample_type に確かさの欄が無いので印は notes に書く
            setv(r, 'sample_type', '豆', 'T6 Zhang の sample_type を豆に（推測）',
                 '確かさ＝推測。src=10.3389/fmicb.2019.02621|Metagenetics（as described previously）＋10.1128/AEM.02635-18|DNA extraction and metagenetic analysis。'
                 '雲南の論文は物を書かない。参照先の手順で DNA は fermenting/soaking beans から（発酵水は DNA の対象に無い）')

    # 雲南ドライ：本文の語どおり「豆」（E §4・作成者の決め）
    for r in rows:
        if r['bioproject'] in ('PRJNA1089976', 'PRJNA1089988') and r['sample_type'] != '豆':
            setv(r, 'sample_type', '豆', 'T6 雲南ドライの sample_type を豆に', 'sample_type_raw=coffee bean samples（10.1002/fsn3.70178・Sample Preparation）。果実のままか豆を外したかは本文に無い')


def apply_G(rows, log):
    """2 人目の読み（G_本番/REPORT.md「目録を直す案」＝internal record, not included）を F が本文で確かめてから当てる（2026-12-19・作成者の決め）。
    本文の控え＝G_本番/fulltext/（internal record, not included）。確かめられなかった案（2：PRJNA626678 の標高）は当てない。"""
    def setv(r, col, val, rule, msg):
        if r[col] != val:
            old = r[col]
            r[col] = val
            r['notes'] = (r['notes'] + ' ／ ' if r['notes'] else '') + f'G案の直し：{col}「{old or "空"}」→「{val or "空"}」（{msg}）'
            log[rule] += 1

    d1031 = '10.1007/s13205-024-04099-z'
    for r in rows:
        p = r['bioproject']
        # 案 1：PRJNA1031157 の ITS 44 run（PMC11490598 の本文：Raw material／Carbonic maceration and fermentation／DNA extraction）
        if p == 'PRJNA1031157' and r['process'] == 'natural':
            sec = f'{d1031}|Raw material（PMC11490598）'
            setv(r, 'variety', 'Coffea arabica|Catuai Vermelho', 'G1 PRJNA1031157 を本文に', '本文の Raw material が品種を Catuaí Vermelho と書く')
            r['variety_src'], r['variety_conf'] = sec, '本文'
            setv(r, 'altitude_m', '1040', 'G1 PRJNA1031157 を本文に', '本文の Raw material が農園の町 Venda Nova do Imigrante と標高 1040 m を書く')
            r['altitude_src'], r['altitude_conf'] = sec, '本文'
            r['process_src'], r['process_conf'] = sec, '本文'
            if r['oxygen'] == 'sealed_co2_flushed':
                r['oxygen_src'] = f'{d1031}|Carbonic maceration and fermentation（真空で空気を抜き CO2 99.9% を注入）'
                setv(r, 'oxygen_conf', '本文', 'G1 PRJNA1031157 を本文に', '本文で CO2 の注入を確かめた')
            if r['temperature_conf'] == '要旨のみ':
                r['temperature_src'] = f'{d1031}|Carbonic maceration and fermentation（18・28・38 ℃ の恒温器）'
                setv(r, 'temperature_conf', '本文', 'G1 PRJNA1031157 を本文に', '本文で設定温度を確かめた')
            if r['ferm_time_conf'] == '要旨のみ':
                setv(r, 'ferm_time_conf', '本文', 'G1 PRJNA1031157 を本文に', '本文が発酵の時間を 24・48・72・96・120 h の 5 つと書く')
            if r['target_region'] in ('ITS-領域不明', 'ITS-不明', ''):
                setv(r, 'target_region', 'ITS1', 'G1 PRJNA1031157 を本文に', '本文 DNA extraction：プライマー ITS1F/ITS2＝ITS1 領域')
        # 案 3：PRJNA1207777 の標高（PMC11854473 の考察「altitude (1400 m above sea level) of the coffee plantation」。1900 は序論の谷の平均）
        if p == 'PRJNA1207777' and r['altitude_m'] == '1900':
            setv(r, 'altitude_m', '1400', 'G3 PRJNA1207777 の標高', '1900 は序論の Intag Valley の平均。考察が農園の値を 1400 m と書く')
            r['altitude_src'], r['altitude_conf'] = '10.3390/foods14040614|Discussion（the coffee plantation 1400 m）', '本文'
        # 案 5・4：PRJNA1251849／1251855 の 24 run は全部 AT1–AT4×3（2025-03-12）＝果実の標高の論文（PMC13180847・March 2025・4 標高×3 反復）。
        # ウェットの加工の論文（PMC13425609）の A11〜A42 はこの 2 つに無い＝4（none@-）は当てない。候補の PRJNA1578607 だけに当てる。
        if p in ('PRJNA1251849', 'PRJNA1251855') and 'G案5' not in r['notes']:
            r['notes'] += ' ／ G案5：run は全部 AT1–AT4×3・採取日 2025-03-12＝10.3389/fnut.2026.1817512（果実の標高・2025 年 3 月・4 標高×3 反復）の試料。10.1002/fsn3.72145（A11〜A42・ウェットの加工）もこの番号を書くが、その試料はここに無い'
            log['G5 PRJNA1251849/1251855 の割り当てを確かめた（値は変えない）'] += 1
        if p == 'PRJNA1578607' and not r['additive']:
            setv(r, 'additive', 'none@-', 'G4 PRJNA1578607 の添加物', '候補の論文 10.1002/fsn3.72145 の 2.1「natural fermentation … in an open environment」。この番号との結び付けは推測')
            r['additive_src'], r['additive_conf'] = '10.1002/fsn3.72145|Sample Preparation', '推測'
        # 案 6：PRJNA940996 の品種の候補（値は不明のまま）
        if p == 'PRJNA940996' and '品種の候補＝' not in r['notes']:
            r['notes'] += ' ／ 品種の候補＝Tabi・Castillo General・Colombia（10.3390/agriculture13101980|Abstract・2.1。run との対応は論文に無い）'
            log['G6 PRJNA940996 に品種の候補を notes'] += 1


def apply_M(rows, log):
    """第 2 段の計画 v5 §6 の目録の直す案 M-1・M-2（作成者の決め・2026-12-19・再解析の作業で当てた）は、値の欄を変えず notes に足す。
    下の M-6・M-9〜M-11 と S4 の直しは値の欄も変える（process_conf・sample_type・sampling_time_h・target_region・ferm_time_h）。
    本文の控え＝G_本番/fulltext/PMC12817937.txt（10.1128/msystems.01364-25・internal record, not included）。
    M-1：Fig 1 の説明「SW2 and SW3 … at 50 h … from the top and middle of the barrel, respectively. SW4 and SW5 … at 100 h … top and middle」（IW も同じ）。
    M-2：Methods「collected in triplicate from independent tanks so that an early sampling does not disturb the fermentation process of later samples」。
    SC1〜3（スターターそのもの・発酵の前）は槽から採っていないので M-1・M-2 を当てない。
    層と槽を欄にするのは M-3（S0 の 05_reanalysis/10_unit_table_v1.tsv＝旧い版・internal record, not included。公開は v1.3 の layer・tank_id を写す）でやる。"""
    d = '10.1128/msystems.01364-25'
    layer = {'1': '層＝not_applicable（0 h・槽の上と中を分けていない）', '2': '層＝上（50 h・top of the barrel）', '3': '層＝中（50 h・middle of the barrel）',
             '4': '層＝上（100 h・top of the barrel）', '5': '層＝中（100 h・middle of the barrel）'}
    for r in rows:
        if r['bioproject'] != 'PRJEB67468':
            continue
        m = re.match(r'^(SW|IW)([1-5])\.([1-3])$', r['sample_alias'])
        if not m or 'M1：' in r['notes']:
            continue
        r['notes'] += (f' ／ M1：{layer[m.group(2)]}（記号の時点 2・4＝上、3・5＝中。src={d}|Fig 1 の説明・確かさ＝本文）'
                       f' ／ M2：時点ごとに独立の槽（3 槽ずつ）。記号の反復番号 .{m.group(3)} は時点をまたいで同じ槽ではない'
                       f'（src={d}|Methods: Fermentation sampling「triplicate from independent tanks so that an early sampling does not disturb … later samples」・確かさ＝本文）。'
                       f'同じ時点の上と中（2.x と 3.x、4.x と 5.x）が同じ番号で同じ槽かは本文に書かれていない（推測で同じ槽と読める＝「the top and the middle of the barrel」）')
        log['M1/M2 PRJEB67468 の層と槽を notes に（値は変えない）'] += 1

    # M-6〜M-11（05_reanalysis/11_S0_候補数_v1.md §8＝internal record, not included・作成者の決め 2026-12-19・再解析の作業で本文を確かめて当てた）。M-7・M-8 は LAB の表で当てる。
    def setv(r, col, val, rule, msg):
        if r[col] != val:
            old = r[col]
            r[col] = val
            r['notes'] = (r['notes'] + ' ／ ' if r['notes'] else '') + f'M案の直し：{col}「{old or "空"}」→「{val or "空"}」（{msg}）'
            log[rule] += 1
    for r in rows:
        p, a = r['bioproject'], r['sample_alias']
        # M-6：本文 Methods「155 kg of freshly harvested coffee fruits … were placed in 200 L plastic tanks. Fifty-five liters of water were added」
        # 「coffee fruits was submerged」。除肉の語は方法に無い。一方で著者は wet／washed と呼び、序論で wet を「fermented without the fruit」と書く。
        if p == 'PRJEB67468' and r['process'] == 'washed:underwater_ferm':
            setv(r, 'process_conf', '推測', 'M6 PRJEB67468 の加工の型を推測に',
                 f'{d}|Methods: Fermentation sampling は果実（coffee fruits）を槽に入れ水を足したと書き、除肉の記述が無い。著者は wet／washed と呼び序論で wet を「fermented without the fruit」とする'
                 '＝果実ごとの水中発酵か除肉の後かは本文で決まらない（S0 §5）')
        # M-9：10.1002/fsn3.70512|2.2 Sample Preparation「each of the three coffee samples … PB1, PE1 … PB3, PE3」＝16S と ITS は同じ記号の同じ試料。
        # 種子（除肉の後・洗う前）なので ITS 側（PRJNA1089065）と同じ「豆」。LB・LE は別の論文（LWT 2025・本文の控え無し）で、ITS 側にそろえるだけ＝より弱い。
        if p == 'PRJNA1088924' and r['sample_type'] in ('不明', ''):
            if a.startswith('P'):
                msg = ('推測。10.1002/fsn3.70512|2.2 Sample Preparation：16S（PRJNA1088924）と ITS（PRJNA1089065）は同じ記号 PB/PE の同じ「coffee samples」。'
                       '除肉の後・洗う前の種子＝ITS 側と同じ豆と推す')
            else:
                msg = ('推測（弱い）。LB・LE は別の論文（LWT 2025）の試料で本文の控えが無い。ITS 側（PRJNA1089065 の FLB・FLE＝豆）と同じ記号なので、それにそろえた')
            setv(r, 'sample_type', '豆', 'M9 PRJNA1088924 の sample_type を ITS 側にそろえる', msg)
        # M-10：10.1016/j.fochms.2025.100344|2.1「collected at 0, 24, 36, 48, 62, and 72 h」。記号 T60 は 62 h と読む。
        # ただし同じ論文の Results の PCA は「48, 60, and 72 h」と書く＝本文の中で食い違う（印は notes に）。
        if p == 'PRJNA1302651' and '_T60_' in a + '_':
            setv(r, 'sampling_time_h', '62', 'M10 PRJNA1302651 の T60 を 62 h に',
                 '10.1016/j.fochms.2025.100344|2.1 の採取時点は 0・24・36・48・62・72 h。記号 T60 を 62 h と読んだ（記号からの推し）。Results の PCA は 60 h と書く＝本文の中で食い違う')
        # S4 の t2（2026-12-19・作成者経由）：PRJNA1302651 の ITS の 6 run は、読みの頭が全部 ITS3/ITS4（ITS2 の領域）で割合 0.965〜0.980。
        # D は本文のプライマー 1737F/2043R（ITS1 の領域）から ITS1 とした＝本文と配列が食い違う。配列を正にする。
        if p == 'PRJNA1302651' and r['target_region'] == 'ITS1':
            setv(r, 'target_region', 'ITS2', 'S4 PRJNA1302651 の ITS を ITS2 に',
                 'S4 の t2：読みの頭が ITS3/ITS4＝ITS2 の領域（割合 0.965〜0.980・6 run 全部）。読みの頭の照合の記録（verdict=止める・内部・公開に含まない）'
                 '。本文（10.1016/j.fochms.2025.100344）が書くプライマー 1737F/2043R は ITS1 の領域＝本文と配列が食い違い、配列を正にした')        # M-11：PMC11490598（10.1007/s13205-024-04099-z・CC BY 4.0 と確かめられていないので文を写さない）|Raw material・Carbonic maceration and fermentation：
        # 袋 1 つが実験の単位、発酵の時間は 24〜120 h の 5 つ、各袋は決めた時間の終わりに乾燥へ移した（要約）。
        # ＝袋ごとに 1 つの発酵の長さで、採取は終わりに 1 回。発酵の長さ＝採った時点。
        if p == 'PRJNA1031157' and a.startswith('DE') and r['sampling_time_h'] not in ('', 'not_applicable') \
                and r['ferm_time_h'] != r['sampling_time_h']:
            setv(r, 'ferm_time_h', r['sampling_time_h'], 'M11 PRJNA1031157 の発酵の長さを袋の時間に',
                 '10.1007/s13205-024-04099-z|Raw material・Carbonic maceration and fermentation：袋 1 つが実験の単位で、各袋は決めた時間で発酵を終え乾燥へ＝発酵の長さ＝採った時点')


UNIT_PATH = next(p for p in ('../05_reanalysis/10_unit_table_v1.3.tsv', '../05_reanalysis/10_unit_table_v1.2.tsv', '../05_reanalysis/10_unit_table_v1.1.tsv', '../05_reanalysis/10_unit_table_v1.tsv') if os.path.exists(p))  # v1.1＝再解析の作業で PRJNA1302651 の ITS を ITS2 に（region は目録に写さない）
UNIT_COLS = [('arm', 'unit_arm'), ('time_h', 'unit_time_h'), ('tank_id', 'tank_id'), ('lot_id', 'lot_id'), ('batch_date', 'batch_date'),
             ('layer', 'layer'), ('rep_kind', 'rep_kind'), ('pairing', 'pairing'), ('same_batch', 'same_batch'),
             ('unit_conf', 'unit_conf'), ('source', 'unit_source'), ('unit_key', 'unit_key')]


def apply_units(rows, log):
    """M-3（計画 v5 §2-1・§6）：S0 の単位の表（05_reanalysis/10_unit_table_v1.tsv・S0 の係。旧い版は internal record, not included。読むのは UNIT_PATH）の単位の欄を run で結んで写す。
    表に無い run（S0 の対象外）は空欄。値は S0 の表のまま写す。写した後、乾燥の途中の run の sampling_time_h を空にし、
    PRJNA1031157 の rep_kind・unit_conf に留保を足す（下の R4・R6）。"""
    if not os.path.exists(UNIT_PATH):
        return
    U = {u['run']: u for u in csv.DictReader(open(UNIT_PATH), delimiter='\t')}
    for r in rows:
        u = U.get(r['run_accession'])
        for src, col in UNIT_COLS:
            r[col] = u[src] if u else ''
        if u:
            log['M3 単位の表を写した run'] += 1
        # 再レビュー 4（2026-12-20）：単位の表で「乾燥の途中」に採った run は、採った時刻が本文に無い。
        # fix_time が旧い ferm_time_h（発酵の長さ）を採った時点に写していた（PRJEB14106 の EW4・EW6・SW4・SW6）＝空に戻す。
        if u and u['time_h'] == '乾燥の途中' and NUM.match(r['sampling_time_h'].strip()):
            old = r['sampling_time_h']
            r['sampling_time_h'] = ''
            r['notes'] = (r['notes'] + ' ／ ' if r['notes'] else '') + \
                f'再レビュー4：sampling_time_h「{old}」→「空」（乾燥の途中に採った試料。採った時刻は本文に無い。{old} h は発酵の長さで ferm_time_h に残す）'
            log['R4 乾燥の途中の採った時点を空に'] += 1
        # 再レビュー2 の 6（2026-12-20）：PRJNA1031157 の袋。論文は各条件 4 反復、登録は 14 条件が 3 run・1 条件が 2 run で、
        # 各 run が論文のどの袋かは確かめられない＝単位の表の値は変えず、目録の写しにだけ留保を足す（研究内の比較 Q3-4 も同じ留保）。
        if u and r['bioproject'] == 'PRJNA1031157' and r['rep_kind'].startswith('別の槽'):
            r['rep_kind'] = r['rep_kind'] + '。各 run が論文の 4 反復のどの袋かは未確認（登録は条件ごとに 3 run・38 ℃／72 h は 2 run）'
            r['unit_conf'] = r['unit_conf'] + '／run と袋の対応は未確認'
            log['R6 PRJNA1031157 の run と袋の対応の留保'] += 1
    log['M3 単位の表にあって目録に無い run'] += len(set(U) - {r['run_accession'] for r in rows})


def load_variety_map():
    path = '../02_plan/01_variety_map_v1.tsv'
    if not os.path.exists(path):
        return {}
    return {m['term_raw']: m for m in csv.DictReader(open(path), delimiter='\t')}


def _strip(s):
    import unicodedata
    return ''.join(c for c in unicodedata.normalize('NFD', s) if unicodedata.category(c) != 'Mn')


def norm_variety(r, vmap, log):
    """品種の対応表（WCR に当てた正の名前）にそろえる。原文は variety_raw に残す。"""
    v = r['variety']
    if not v or v in ('not_applicable',) or not vmap:
        return
    tail = v.split('|', 1)[-1]
    m = vmap.get(v) or vmap.get(tail)
    if not m:
        sp = v.split('|', 1)[0]
        cand = [x for x in vmap.values() if x['species'] == sp and _strip(x['variety_value']) == _strip(v)]
        m = cand[0] if cand else None
    if not m:
        log['V 品種：対応表に無い（原文のまま）'] += 1
        return
    if m['variety_value'] != v:
        r['variety'] = m['variety_value']
        add_note(r, f'variety を品種の対応表（variety_map.tsv）で正の名前に（原文 {v}・当て方 {m["match_type"]}・表の確かさ {m["conf"]}）')
        log['V 品種：正の名前に直した'] += 1
    else:
        log['V 品種：原文が既に正の名前'] += 1


def apply_marks(rows, log):
    """出どころと確かさの印の見直し（2026-12-24・印と注・出どころの突き合わせの結果）。値は変えない。印か出どころだけを直し、迷う物は弱い方の印にする。
    印の意味は、データセットの field_definitions.md §0（Confidence）。"""

    def put(r, no, col, val, why):
        if r[col] != val:
            r['notes'] = (r['notes'] + ' ／ ' if r['notes'] else '') + f'印の見直し：{col}「{r[col] or "空"}」→「{val or "空"}」（{why}）'
            r[col] = val
            log[f'印の見直し {no}'] += 1
            r.setdefault('_marks', set()).add(no)

    for r in rows:
        p, a, run, n = r['bioproject'], r['sample_alias'], r['run_accession'], r['notes']
        if p == 'PRJNA666881':
            for no, c in (('P2', 'process_conf'), ('O3', 'oxygen_conf'), ('A2', 'additive_conf')):
                if r[c] == '要旨のみ':
                    put(r, no, c, '推測', '読めた範囲では、論文によるプロジェクトの名指しを確かめられない＝規則 4 と同じ')
        if p == 'PRJNA1379250' and r['variety_conf'] == '要旨のみ':
            put(r, 'V2', 'variety_conf', '推測', '読めた範囲では、論文によるプロジェクトの名指しを確かめられない＝規則 4 と同じ')
        if r['process_src'] and not r['process'] and not r['process_conf']:
            put(r, 'P4', 'process_src', '', '精製法の値が空なので出どころも空にする。登録の文の精製に関わる部分は process_raw に残る')
        m = re.search(r'表の確かさ (推測|メタデータ)）', n)
        if m and r['variety_conf'] == '本文':
            put(r, 'V1', 'variety_conf', m.group(1), '品種の対応表の確かさの方が弱い')
        if p == 'PRJNA977378' and r['farm_conf'] == '本文':
            put(r, 'F1', 'farm_conf', '推測', '同じ試料の ITS 側 PRJNA977712 の印（弱い方）にそろえる')
        if r['farm_src'] and not r['farm'] and not r['farm_conf']:
            put(r, 'F2', 'farm_src', '', '農園の値が空なので出どころも空にする')
        if p == 'PRJNA1031157' and r['ferm_time_conf'] == '本文' and r['ferm_time_src'].startswith('BioSample'):
            put(r, 'T1', 'ferm_time_src', '10.1007/s13205-024-04099-z|Carbonic maceration and fermentation|' + r['ferm_time_src'], '本文で確かめた値なので論文の節も書く')
        if p == 'PRJNA1120893' and r['ferm_time_conf'] == '要旨のみ' and r['ferm_time_src'].startswith('BioSample'):
            put(r, 'T2', 'ferm_time_src', '10.1007/s11274-025-04340-8|Abstract|' + r['ferm_time_src'], '長さは要旨の設計から')
        if p == 'PRJNA1479068':
            for no, c in (('T3', 'ferm_time'), ('O2', 'oxygen'), ('C1', 'temperature'), ('A1', 'additive')):
                if r[c + '_conf'] == 'メタデータ' and r[c + '_src'].startswith('10.'):
                    put(r, no, c + '_src', 'BioSample:treatment', '論文の本文に無い土の試料。process と同じ出どころ')
        if p in ('PRJNA1439413', 'PRJNA940996') and r['ferm_time_h'] and r['ferm_time_conf'] == 'メタデータ' and re.search(r'ferm_total_h[^;／/]*推測', n):
            put(r, 'T4', 'ferm_time_conf', '推測', '発酵の長さは最後の試料の時点からの推測')
        if p == 'PRJNA1302651' and '_T60_' in a + '_':
            put(r, 'T5', 'ferm_time_src', '10.1016/j.fochms.2025.100344|2.1|BioSample:sample_name', '長さは論文、採った時点は記号')
            put(r, 'T5', 'ferm_time_conf', '推測', '採った時点の 62 h は記号からの推し（印は長さと共用）')
        if p == 'PRJEB94051' and r['sampling_time_h'].startswith('-') and r['ferm_time_conf'] == 'メタデータ':
            put(r, 'T7', 'ferm_time_conf', '推測', '負の時点は、収穫後に置いた時間と推測した')
        if r['temperature_conf'] == '未確認' and not r['temperature_c']:
            put(r, 'C2', 'temperature_conf', '', '値が空なので印も空にする')
        if p == 'PRJNA1267765' and re.search(r'temp_kind=mass_measured（推測', n) and r['temperature_conf'] == '本文':
            put(r, 'C3', 'temperature_conf', '推測', '論文が別の論文を引いて書いた平均で、測り方も推測')
        if re.search(r'時点 pre_ferm は手順の文脈|発酵の始め（推測', n) and r['additive_conf'] == '本文':
            put(r, 'A3', 'additive_conf', '推測', '入れた時点 pre_ferm は手順の文脈からの推測')
        if p == 'PRJEB30538' and r['unit_conf'].startswith('記号からの推し') and r['process_conf'] == '本文':
            put(r, 'P1', 'process_conf', '推測', '同じ試料の 16S 側 PRJEB30537 の印（弱い方）にそろえる')
        if p == 'PRJEB30537' and r['oxygen'] == 'open_submerged' and r['oxygen_conf'] == '本文':
            put(r, 'O1', 'oxygen_conf', '推測', '同じ論文の PRJEB30538 の印（弱い方）にそろえる。蓋の記載なし')
        if run == 'SRR33250544':
            for no, c in (('P3', 'process_conf'), ('T6', 'ferm_time_conf'), ('C4', 'temperature_conf')):
                if r[c] == '本文':
                    put(r, no, c, '推測', '記号 TEST＝対照区は推測')
        if p == 'PRJNA1302651' and '_T60_' in a + '_' and r['unit_conf'] == '本文':
            put(r, 'U1', 'unit_conf', '本文（設計）／記号からの推し（T60 を 62 h と読んだ）', '採った時点の 62 h は記号からの推し')
    n_run = sum(1 for r in rows if r.pop('_marks', None))
    log['印の見直しの run の数'] += n_run


def cnt(rs):
    """（研究室, 研究, BioProject, 試料, run）。v1.1 で研究室を先頭に足した。"""
    return (len({r['lab'] for r in rs}), len({r['study_group'] for r in rs}), len({r['bioproject'] for r in rs}),
            len({r['biosample'] or r['run_accession'] for r in rs}), len(rs))


def fmt(c):
    return '／'.join(str(x) for x in c) if c[-1] else '—'


PAIR_COLS = ['process', 'oxygen', 'variety', 'altitude_m', 'farm', 'ferm_time_h', 'sampling_time_h', 'temperature_c', 'additive', 'sample_type']


def pair_key(a):
    return re.sub(r'(_ITS|_V4|_16S|F)$', '', a)


def pair_check(rows):
    """審査の §4-4（v1.1）：同じ研究の、アンプリコンの BioProject どうし（多くは 16S と ITS の対。マーカーは見ない）で、記号ごとに 7 項目ほかが揃うかを照らす。"""
    res = []
    for sg, rs in groupby(rows, lambda r: r['study_group']).items():
        bps = sorted({r['bioproject'] for r in rs if r['assay'] != 'shotgun'})
        if len(bps) < 2:
            continue
        by = collections.defaultdict(dict)
        for r in rs:
            if r['assay'] != 'shotgun':
                by[pair_key(r['sample_alias'])][r['bioproject']] = r
        for col in PAIR_COLS:
            n_pairs = n_diff = 0
            ex = ''
            for k, d in by.items():
                if len(d) < 2:
                    continue
                n_pairs += 1
                vals = {bp: re.sub(r'^(PRJ[A-Z]+\d+|mgp\d+):', '', d[bp][col]) for bp in d}  # farm の頭のプロジェクト名は比べない
                if len(set(vals.values())) > 1:
                    n_diff += 1
                    ex = ex or f'{k}: ' + ' vs '.join(f'{bp}={v or "空"}' for bp, v in sorted(vals.items()))
            if n_diff:
                res.append((sg, col, n_pairs, n_diff, ex))
    return res


def summarize(rows, A, dups, bs_cross, bases_dup, tlog, prows, elog):
    out, J = [], {}
    core = [r for r in rows if r['class'] == 'コア']
    peri = [r for r in rows if r['class'] != 'コア']
    out.append('# F の集計（scripts/F_merge.py が出す・手で書き換えない）\n')
    out.append(f'- run：目録 {len(rows)}（コア {len(core)}・周辺 {len(peri)}）／置き場の検索の raw/A_runs_all.tsv {len(A)}'
               f'／A にあって目録に無い {len(set(A) - {r["run_accession"] for r in rows})}・目録にあって A に無い {len({r["run_accession"] for r in rows} - set(A))}'
               f'（うち parts/A_*_目録.tsv（GSA・MG-RAST）由来 {sum(1 for r in rows if r["part"].startswith("A_"))}）')
    out.append(f'- run 番号の重複（parts をまたいで同じ run）：{len(dups)} 件 {dups[:5]}')
    out.append(f'- BioSample が 2 つ以上のプロジェクトにまたがる：{len(bs_cross)} 件・塩基数が同じ run の組：{len(bases_dup)} 件 {list(bases_dup.items())[:5]}')
    out.append(f'- 時間の 3 欄を直した run：{sum(tlog.values())}（プロジェクト別 {dict(tlog)}）')
    out.append('- 監査の検めの反映・品種の正の名前（規則ごとの直したマス数）：')
    for k, v in sorted(elog.items()):
        out.append(f'  - {k}：{v}')
    out.append('')
    out.append('数の書き方＝研究室／研究／BioProject／試料（BioSample）／run。研究＝同じ試料・同じ槽を別の BioProject に分けた物を 1 つに数えた（STUDY）。研究室＝著者の所属で束ねた単位（LAB）。\n')
    out.append(f'- コアの研究室 {len({r["lab"] for r in core})}・研究 {len({r["study_group"] for r in core})}。'
               f'研究室ごとの run：' + '・'.join(f'{k} {v}' for k, v in collections.Counter(r['lab'] for r in core).most_common(5)))
    out.append('- BioSample が発酵の単位の数を表さない物：' + '・'.join(f'{k}（{v}）' for k, v in UNIT_NOTE.items()) + '\n')

    for label, rs in (('コア', core), ('周辺', peri)):
        J[label] = {}
        regions = sorted({r['region_std'] for r in rs})
        classes = ['ウォッシュド', 'ナチュラル', 'パルプドナチュラル', '嫌気', 'その他', '不明', 'not_applicable']
        out.append(f'\n## 表 1（{label}）領域 × 比べる区（全部の確かさ）\n')
        out.append('| 領域 | ' + ' | '.join(classes) + ' | 計 |')
        out.append('|---' * (len(classes) + 2) + '|')
        for g in regions:
            rg = [r for r in rs if r['region_std'] == g]
            cells = [fmt(cnt([r for r in rg if r['compare_class'] == c])) for c in classes]
            out.append(f'| {g} | ' + ' | '.join(cells) + f' | {fmt(cnt(rg))} |')
            J[label][g] = {c: cnt([r for r in rg if r['compare_class'] == c]) for c in classes}
        if label == 'コア':
            for conf in ['本文', '要旨のみ', 'メタデータ', '推測']:
                out.append(f'\n### 表 2（コア）確かさ＝{conf or "空欄"} の run だけ\n')
                out.append('| 領域 | ' + ' | '.join(classes[:5]) + ' |')
                out.append('|---' * 6 + '|')
                if not any(r['compare_conf'] == conf for r in rs):
                    out.append('（該当なし）')
                for g in regions:
                    rg = [r for r in rs if r['region_std'] == g and r['compare_conf'] == conf]
                    if not rg:
                        continue
                    out.append(f'| {g} | ' + ' | '.join(fmt(cnt([r for r in rg if r['compare_class'] == c])) for c in classes[:5]) + ' |')
            out.append('\n### 表 3（コア）加工法（process の値そのまま）× 酸素 × 領域（run 数）\n')
            c3 = collections.Counter((r['region_std'], r['process'] or '空', r['oxygen'] or '空') for r in rs)
            out.append('| 領域 | process | oxygen | run |')
            out.append('|---|---|---|---|')
            for (g, p, o), n in sorted(c3.items()):
                out.append(f'| {g} | {p} | {o} | {n} |')

    # 同じ研究の中で 2 区以上を同じ領域で持つ物（研究の差に紛れない比べ）
    out.append('\n## 表 4（コア）同じ研究の中で、同じ領域で 2 つ以上の区を持つ物\n')
    out.append('| 研究 | 領域 | 区ごとの試料／run（確かさ） |')
    out.append('|---|---|---|')
    within = []
    for (sg, g), rs in sorted(groupby(core, lambda r: (r['study_group'], r['region_std'])).items()):
        cls = groupby([r for r in rs if r['compare_class'] not in ('not_applicable', '不明')], lambda r: r['compare_class'])
        if len(cls) >= 2:
            desc = '・'.join(f"{c} {cnt(v)[3]}／{cnt(v)[4]}（{'/'.join(sorted(set(x['compare_conf'] or '空' for x in v)))}）" for c, v in sorted(cls.items()))
            out.append(f'| {sg} | {g} | {desc} |')
            within.append((sg, g, {c: cnt(v) for c, v in cls.items()}))
    J['within'] = within

    # 軸ごとに、同じ研究・同じ領域の中で比べられる物（果実の扱い・酸素・水の有無・スターター）
    out.append('\n## 表 4b（コア）同じ研究・同じ領域の中の対比を、軸ごとに（発酵の試料だけ・not_applicable を除く）\n')
    out.append('| 軸 | 研究 | 領域 | 水準ごとの試料／run |')
    out.append('|---|---|---|---|')
    axes = {
        '果実の扱い（washed/natural/pulped_natural）': lambda r: r['process_family'] if r['process_family'] in ('washed', 'natural', 'pulped_natural') else None,
        '酸素（開放/半密閉/密閉）': lambda r: r['oxygen_class'] if r['oxygen_class'] in ('開放', '半密閉', '密閉') else None,
        'ウォッシュドの水（dry_ferm/underwater_ferm）': lambda r: r['process'].split(':')[1] if r['process'] in ('washed:dry_ferm', 'washed:underwater_ferm') else None,
        'スターター（あり/なし）': lambda r: r['starter'] if r['starter'] in ('あり', 'なし') else None,
    }
    J['axes'] = {}
    ferm = [r for r in core if r['compare_class'] not in ('not_applicable',)]
    for an, fn in axes.items():
        J['axes'][an] = []
        for (sg, g), rs in sorted(groupby(ferm, lambda r: (r['study_group'], r['region_std'])).items()):
            lv = groupby([r for r in rs if fn(r)], fn)
            if len(lv) >= 2:
                out.append(f"| {an} | {sg} | {g} | " + '・'.join(f'{k} {cnt(v)[3]}／{cnt(v)[4]}' for k, v in sorted(lv.items())) + ' |')
                J['axes'][an].append((sg, g, {k: cnt(v) for k, v in lv.items()}))

    # 研究をまたぐ比べ：領域ごとに、区ごとの研究の数
    out.append('\n## 表 5（コア）領域ごとに、各区を持つ研究室／研究の数（推測を除いた数を括弧に）\n')
    out.append('| 領域 | ウォッシュド | ナチュラル | パルプドナチュラル | 嫌気 | 嫌気の内訳（果実の扱い・run） |')
    out.append('|---|---|---|---|---|---|')
    for g in sorted({r['region_std'] for r in core}):
        rg = [r for r in core if r['region_std'] == g]
        def sgs(c, key, conf=None):
            return sorted({r[key] for r in rg if r['compare_class'] == c and (conf is None or r['compare_conf'] in conf)})
        an = collections.Counter(r['process_family'] or '空' for r in rg if r['compare_class'] == '嫌気')
        cells = []
        for c in ['ウォッシュド', 'ナチュラル', 'パルプドナチュラル', '嫌気']:
            ok = ('本文', '要旨のみ', 'メタデータ')
            la, sa, lb, sb = sgs(c, 'lab'), sgs(c, 'study_group'), sgs(c, 'lab', ok), sgs(c, 'study_group', ok)
            cells.append(f'{len(la)}／{len(sa)}（{len(lb)}／{len(sb)}）' if sa else '0')
        out.append(f'| {g} | ' + ' | '.join(cells) + f' | {dict(an)} |')

    out.append('\n## 表 6 同じ研究の 16S と ITS の対で、同じ記号の値が食い違う欄（§4-4 の点検・v1.1）\n')
    out.append('| 研究 | 欄 | 照らした記号の対 | 食い違い | 例 |')
    out.append('|---|---|---|---|---|')
    pc = pair_check(rows)
    for sg, col, n, d, ex in sorted(pc):
        out.append(f'| {sg} | {col} | {n} | {d} | {ex[:160]} |')
    if not pc:
        out.append('| （食い違いなし） | | | | |')
    J['pair_check'] = pc

    with open('F_work/F_summary.md', 'w') as fo:
        fo.write('\n'.join(out) + '\n')
    json.dump(J, open('F_work/F_summary.json', 'w'), ensure_ascii=False, indent=1)
    print('\n'.join(out))


def groupby(rs, key):
    d = collections.defaultdict(list)
    for r in rs:
        d[key(r)].append(r)
    return d


if __name__ == '__main__':
    main()
