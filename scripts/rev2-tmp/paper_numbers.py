#!/usr/bin/env python3
"""Every data-derived number in the manuscript text, from the data tables.

Prints one 'key<TAB>value<TAB>where' line per number, formatted as in the tex.
Run on two data dirs and diff the outputs to see which numbers change.

Usage: paper_numbers.py <data dir>
"""
import math, csv, sys, collections as C
D = sys.argv[1]
G = 2**30
out = []
def put(k, v, where): out.append((k, v, where))
def num(s): return 0.0 if s in ('', 'NA') else float(s)
def rng(a, b, f): return f'{f.format(a)}-{f.format(b)}'

# ---- Simulated data ----
import os
SIM_T = os.environ.get('TRACEPOINTS_SIM_TABLE', 'benchmark.results.gap-affine2p.tsv'); SIM_M = os.environ.get('TRACEPOINTS_SIM_MODE', 'high')
sim = list(csv.DictReader(open(f'{D}/simulated-data/{SIM_T}'), delimiter='\t'))
def srow(l, e, tp, cm, mc, T=None, mode=None):
    r = [x for x in (sim if T is None else T) if int(float(x['l'])) == l and abs(float(x['e']) - e) < 1e-9 and x['tp_type'] == tp and x['cm'] == cm and int(float(x['mc'])) == mc and x['memory_mode'] == (mode or SIM_M)]
    if len(r) != 1: sys.exit(f'[numbers] expected 1 sim row for {l} {e} {tp} {cm} {mc}, got {len(r)}')
    return r[0]
E = (0.001, 0.01, 0.05, 0.1, 0.2)
M = {'FL': ('fastga', 'none', 100), 'FLnd': ('fastga-no-diff', 'none', 100), 'EB': ('standard', 'edit-distance', 32), 'DB': ('standard', 'diagonal-distance', 32)}
size = lambda r: float(r['size_tpa_bytes']) / float(r['size_cigar_bytes'])
rec = lambda r: float(r['decompress_runtime_sec']) + float(r['decode_runtime_sec'])
mem = lambda r: max(float(r['decompress_memory_kb']), float(r['decode_memory_kb']))
r100 = [srow(100, e, *M['EB']) for e in E]
bg = [float(r['size_cigar_bgzip_bytes']) / float(r['size_cigar_bytes']) for r in r100]
put('sim_bgzip_100bp_ratio', rng(min(bg), max(bg), '{:.2f}'), 'Results 4.1')
K = {m: [srow(100000, e, *M[m]) for e in E] for m in M}
db_fln = [size(f) / size(d) for f, d in zip(K['FLnd'], K['DB'])]
db_bgz = [float(d['size_cigar_bgzip_bytes']) / float(d['size_cigar_bytes']) / size(d) for d in K['DB']]
eb_fln = [size(f) / size(b) for f, b in zip(K['FLnd'], K['EB'])]
put('sim_100k_DB32_vs_FLnd100', rng(min(db_fln), max(db_fln), '{:.1f}'), 'Results 4.1, Discussion')
put('sim_100k_DB32_vs_BGZIP', rng(min(db_bgz), max(db_bgz), '{:.0f}'), 'Results 4.1 (twice)')
put('sim_100k_EB32_vs_FLnd100_max', f'{max(eb_fln):.1f}', 'Results 4.1')
put('sim_100k_EB32_larger_than_FLnd_at', ','.join(f'{e*100:g}%' for e, x in zip(E, eb_fln) if x < 1), 'Results 4.1 (10-20%)')
t = [rec(r) for m in M for r in K[m]]
put('sim_100k_recon_s', rng(min(t), max(t), '{:.1f}'), 'Results 4.1 (0.2 to 1.2 s)')
sp = [float(r['align_runtime_sec']) / rec(r) for m in M for r in K[m] if r['align_runtime_sec'] != 'NA']   # 100 Kbp 20% baseline: out of memory
put('sim_100k_speedup_max', f'{max(sp):.0f}', 'Results 4.1 (up to 78x)')
tpa = lambda r: float(r['num_tracepoints']) / float(r['num_input_alignments'])
fl, db10, db1, eb10 = tpa(K['FL'][3]), tpa(K['DB'][3]), tpa(K['DB'][1]), tpa(K['EB'][3])
put('sim_100k_tp_FL', f'{fl:,.0f}', 'Results 4.1'); put('sim_100k_tp_DB_10', f'{db10:.2f}', 'Results 4.1')
put('sim_100k_tp_FL_over_DB_10', f'{fl/db10:.0f}', 'Results 4.1'); put('sim_100k_tp_DB_1', f'{db1:.2f}', 'Results 4.1')
put('sim_100k_tp_FL_over_DB_1', f'{fl/db1:.0f}', 'Results 4.1'); put('sim_100k_tp_EB_10', f'{eb10:.2f}', 'Results 4.1')
ft = {int(float(r['num_tracepoints'])) for r in K['FL']}
put('sim_100k_FL_total_tp', f'{min(ft):,}' if len(ft) == 1 else f'{min(ft):,}-{max(ft):,}', 'Results 4.1')
fr = [tpa(srow(L, e, *M['FL'])) / tpa(srow(L, e, *M[m])) for L in (100, 1000, 10000, 100000) for e in E for m in ('EB', 'DB')]
put('S3_FL_over_adaptive_max', f'{max(fr):,.0f}', 'Fig S8 caption')
share = lambda r: float(r['decompress_runtime_sec']) / rec(r)
for m in ('FL', 'EB', 'DB'):
    rows = K[m] + (K['FLnd'] if m == 'FL' else [])
    put(f'sim_100k_decomp_share_max_{m}', f'{100*max(share(r) for r in rows):.0f}%', 'Results 4.1')
ebdb = [x for x in sim if x['tp_type'] == 'standard' and int(float(x['mc'])) >= 32]
put('sim_scores_identical_rows', f'{sum(x["score_identical"] == x["num_input_alignments"] for x in ebdb)} of {len(ebdb)}', 'Results 4.1 (all identical)')
for L in (100, 1000, 10000, 100000):
    for m in ('FL', 'EB', 'DB'):
        put(f'S3_{L}_{m}', ' & '.join(f'{tpa(srow(L, e, *M[m])):,.2f}' for e in E), 'Table S3')
# Supp Section 8: I/D sweep (10 Kbp, 20%)
sw = list(csv.DictReader(open(f'{D}/simulated-data/indel-skew.sweep.tsv'), delimiter='\t'))
for m, lab in (('diagonal-distance', 'DB'), ('edit-distance', 'EB')):
    x = sorted((r for r in sw if r['metric'] == m and float(r['IoverD']) <= 56.28), key=lambda r: float(r['IoverD']))
    put(f'S8_{lab}_fold', f'{int(x[-1]["tps"]) / int(x[0]["tps"]):.{0 if lab == "DB" else 1}f}', 'Supp Section 8')
    put(f'S8_{lab}_tps', f'{int(x[0]["tps"]):,}, {int(x[-1]["tps"]):,}', 'Supp Section 8')
    put(f'S8_{lab}_ratio', f'{float(x[0]["ratio"]):.3f}, {float(x[-1]["ratio"]):.3f}', 'Supp Section 8')
    put('S8_iod_range', f'{float(x[0]["IoverD"]):.0f} to {float(x[-1]["IoverD"]):.0f}', 'Supp Section 8 (I/D <= 56.28 by hand)')
bi = {}
for r in sw: bi.setdefault(float(r['IoverD']), {})[r['metric']] = float(r['ratio'])
iod = sorted(bi); smaller = [k for k in iod if bi[k]['diagonal-distance'] < bi[k]['edit-distance']]
put('S8_cross', f'{max(smaller):.2f}, {min(k for k in iod if k > max(smaller)):.2f}', 'Supp Section 8 (DB smaller up to, larger from)')
# Section 7, simulated: 1aln vs TPA (+idx), l=100, edit (ALNtoPAF is unit-cost only)
sim_e = list(csv.DictReader(open(f'{D}/simulated-data/benchmark.results.edit.tsv'), delimiter='\t'))
idx = {(int(float(x['l'])), float(x['e']), x['tp_type']): float(x['tpa_bytes']) + float(x['idx_bytes'])
       for x in csv.DictReader(open(f'{D}/simulated-data/fltp-tpa-index-sizes.tsv'), delimiter='\t')}
st, tt, mm = [], [], []
for L in (100, 1000, 10000, 100000):
    for e in E:
        for tp, na in (('fastga', 'fastga-native'), ('fastga-no-diff', 'fastga-native-nodiff')):
            a, n = srow(L, e, tp, 'none', 100, sim_e, 'high'), srow(L, e, na, 'none', 100, sim_e, 'high')
            st.append(float(n['size_tpa_bytes']) / idx[(L, e, tp)]); tt.append(rec(a) / rec(n)); mm.append(mem(a) / mem(n))
put('S7_sim_1aln_over_TPAidx_size', rng(min(st), max(st), '{:.2f}'), 'Supp Section 7')
put('S7_sim_TPA_over_1aln_time', rng(min(tt), max(tt), '{:.1f}'), 'Supp Section 7 (1aln faster)')
put('S7_sim_TPA_over_1aln_mem', rng(min(mm), max(mm), '{:.0f}'), 'Supp Section 7 (1aln lower memory)')

# ---- Real data ----
PAF = {'hprcv2-25k': 940.11, 't2t-ape-pangenome': 78.92}   # Table 2 constants (uncompressed PAF, GiB)
NF = {'hprcv2-25k': 466, 't2t-ape-pangenome': 16}
R, BG, TOT = {}, {}, {}
for ds in PAF:
    A = C.defaultdict(lambda: C.Counter())
    for x in csv.DictReader(open(f'{D}/real-data/{ds}.benchmark.results.tsv'), delimiter='\t'):
        a = A[(x['cm'], int(x['mc']), x['distance'])]
        a['n'] += 1; a['tpa'] += int(x['size_tpa_bytes']); a['tp'] += int(x['num_tracepoints'])
        a['dc'] += num(x['decompress_runtime_sec']); a['de'] += num(x['decode_runtime_sec'])
        a['mem'] = max(a['mem'], num(x['decompress_memory_kb']), num(x['decode_memory_kb']))
        a['ide'] += num(x['score_identical']); a['imp'] += num(x['score_improved']); a['deg'] += num(x['score_degraded']); a['inp'] += num(x['num_input_alignments'])
    R[ds] = A
    b = list(csv.DictReader(open(f'{D}/real-data/{ds}.bgzip-decompression.benchmark.tsv'), delimiter='\t'))
    BG[ds] = (sum(float(x['size_gz_bytes']) for x in b) / G, sum(float(x['decompress_runtime_sec']) for x in b) / 3600, max(float(x['decompress_memory_kb']) for x in b) / 2**20)
    TOT[ds] = next(float(l.split('\t')[2]) for l in open(f'{D}/real-data/{ds}.aln-stats.tsv') if l.startswith('TOTAL')) * 1e9
TH = (16, 32, 48, 64, 80, 96, 112, 128, 256, 512, 1024)   # every tested EB/DB threshold (Table 2: 16, 1024)
g = lambda ds, cm, mc, d='gap-affine2p': R[ds][(cm, mc, d)]
hrs = lambda a: (a['dc'] + a['de']) / 3600
gib = lambda a: a['mem'] / 2**20
for ds in PAF:
    if any(g(ds, cm, mc)['n'] != NF[ds] for cm in ('edit-distance', 'diagonal-distance') for mc in TH):
        sys.exit(f'[numbers] {ds}: missing files for a Table 2 setting')
H, P = 'hprcv2-25k', 't2t-ape-pangenome'
ad = lambda ds: [g(ds, cm, mc) for cm in ('edit-distance', 'diagonal-distance') for mc in TH]
for ds, lab in ((H, 'human'), (P, 'primate')):
    for cm, m in (('diagonal-distance', 'DB'), ('edit-distance', 'EB')):
        r = [g(ds, cm, mc)['tpa'] / G / PAF[ds] for mc in (16, 1024)]
        put(f'real_{lab}_{m}_ratio_16_1024', f'{r[0]:.3f}x to {r[1]:.3f}x', 'Results 4.2')
    for cm, m in (('diagonal-distance', 'DB'), ('edit-distance', 'EB')):
        s = [TOT[ds] / g(ds, cm, mc)['tp'] for mc in (16, 1024)]
        put(f'real_{lab}_{m}_seglen_16_1024_bp', f'{s[0]:,.0f} to {s[1]:,.0f}', 'Results 4.2')
put('real_human_tp_DB16_EB16_billion', f'{g(H,"diagonal-distance",16)["tp"]/1e9:.2f} vs {g(H,"edit-distance",16)["tp"]/1e9:.2f}', 'Results 4.2')
idn = [100 * a['ide'] / a['inp'] for a in ad(H)]
put('real_human_identical_pct', rng(min(idn), max(idn), '{:.1f}'), 'Results 4.2')
put('real_degraded_total', f'{sum(a["deg"] for ds in PAF for a in ad(ds)):.0f}', 'Results 4.2, Discussion (no degradations)')
for cm, m in (('edit-distance', 'EB'), ('diagonal-distance', 'DB')):
    v = [100 * g(P, cm, mc)['imp'] / g(P, cm, mc)['inp'] for mc in TH]
    put(f'real_primate_improved_pct_{m}', rng(min(v), max(v), '{:.1f}'), 'Results 4.2')
for ds, lab in ((H, 'human'), (P, 'primate')):
    eb = [g(ds, 'edit-distance', mc) for mc in TH]
    put(f'real_{lab}_EB_all_h', rng(min(map(hrs, eb)), max(map(hrs, eb)), '{:.1f}'), 'Results 4.2')
    put(f'real_{lab}_EB_all_GiB', rng(min(map(gib, eb)), max(map(gib, eb)), '{:.0f}'), 'Results 4.2')
tr = [hrs(g(ds, 'diagonal-distance', mc)) / hrs(g(ds, 'edit-distance', mc)) for ds in PAF for mc in TH]
mr = [gib(g(ds, 'diagonal-distance', mc)) / gib(g(ds, 'edit-distance', mc)) for ds in PAF for mc in TH]
put('real_DB_over_EB_time', rng(min(tr), max(tr), '{:.1f}'), 'Results 4.2'); put('real_DB_over_EB_mem', rng(min(mr), max(mr), '{:.1f}'), 'Results 4.2')
# 2026-11-30: EB-TP over DB-TP at equal file size, log-log interpolation between the two settings of the other method whose files bracket it
def at_size(pts, s, i):
    pts = sorted(pts); br = [(a, b) for a, b in zip(pts, pts[1:]) if a[0] <= s <= b[0]]
    if not br: return None
    a, b = br[0]
    if a[0] == b[0]: return min(a[i], b[i])
    f = (math.log(s) - math.log(a[0])) / (math.log(b[0]) - math.log(a[0])); return math.exp(math.log(a[i]) + f * (math.log(b[i]) - math.log(a[i])))
q = []
for L in (10000, 100000):
    for e in (0.05, 0.1, 0.2):
        gs = [r for r in sim if int(float(r['l'])) == L and abs(float(r['e']) - e) < 1e-9 and r['memory_mode'] == SIM_M and r['tp_type'] == 'standard']
        db = [(float(r['size_tpa_bytes']), rec(r)) for r in gs if r['cm'] == 'diagonal-distance']
        for r in gs:
            if r['cm'] == 'edit-distance' and (tt := at_size(db, float(r['size_tpa_bytes']), 1)): q.append(rec(r) / tt)
if len(q) < 10 or min(q) <= 1: sys.exit(f'[numbers] EB/DB time at equal size, 10-100 Kbp 5-20%: {len(q)} points, min {min(q):.2f} (text: DB-TP faster)')
put('simG_EB_over_DB_time_at_size_hidiv', f'{min(q):.1f}-{max(q):.1f}', 'Results 4.1 (EB-TP time over DB-TP time at equal file size, 10-100 Kbp, 5-20%)')
qt, qm, smaller = [], [], set()
for ds in PAF:
    eb = [(a['tpa'], hrs(a), gib(a)) for a in (g(ds, 'edit-distance', mc) for mc in TH)]
    for mc in TH:
        d = g(ds, 'diagonal-distance', mc); t_ = at_size(eb, d['tpa'], 1)
        if t_ is None:
            if d['tpa'] >= min(x[0] for x in eb): sys.exit(f'[numbers] {ds} DB {mc}: file larger than every EB-TP file')
            smaller.add((ds, mc)); continue
        qt.append(t_ / hrs(d)); qm.append(gib(d) / at_size(eb, d['tpa'], 2))
sb = sorted({mc for _, mc in smaller})
if {(ds, mc) for ds in PAF for mc in sb} != smaller or sb != [mc for mc in TH if mc >= sb[0]]: sys.exit(f'[numbers] DB-TP files smaller than every EB-TP file: {sorted(smaller)}')
put('real_EB_over_DB_at_size', f'{min(qm):.1f}-{max(qm):.0f}; {min(qt):.1f}-{max(qt):.1f}; ' + ' and '.join(f'{mc:,}'.replace(',', '{,}') for mc in sb), 'Results 4.2 (DB/EB memory, EB/DB time at equal file size; DB thresholds with files smaller than every EB-TP file)')
for ds, lab in ((H, 'human'), (P, 'primate')):
    for mc in (16, 1024):
        a = g(ds, 'diagonal-distance', mc); put(f'real_{lab}_DB{mc}_h_GiB', f'{hrs(a):.1f} h, {gib(a):.0f} GiB', 'Results 4.2')
for ds, lab in ((H, 'human'), (P, 'primate')):
    put(f'real_{lab}_alignments_per_file', f'{g(ds,"edit-distance",32)["inp"]/NF[ds]:,.0f}', 'Results 4.2 (roughly)')
put('real_human_FL100_tp', f'{g(H,"fastga",100)["tp"]/1e9:.1f} B', 'Results 4.2')
put('real_human_FL100_FLnd100_h', f'{hrs(g(H,"fastga",100)):.1f}, {hrs(g(H,"fastga-no-diff",100)):.1f}', 'Results 4.2')
put('real_human_EB32_DB32_h', f'{hrs(g(H,"edit-distance",32)):.1f}-{hrs(g(H,"diagonal-distance",32)):.1f}', 'Results 4.2 (at delta=b=32)')
put('real_human_FL500_FLnd500_h', f'{hrs(g(H,"fastga",500)):.1f}-{hrs(g(H,"fastga-no-diff",500)):.1f}', 'Results 4.2')
tab = [hrs(g(ds, cm, mc)) for ds in (H,) for cm, mcs in (('fastga', (100, 500)), ('fastga-no-diff', (100, 500)), ('edit-distance', TH), ('diagonal-distance', TH)) for mc in mcs]
put('real_human_FL100_slowest_in_table', str(hrs(g(H, 'fastga', 100)) >= max(t for t in tab if t != hrs(g(H, 'fastga', 500)) and t != hrs(g(H, 'fastga-no-diff', 500)))), 'Results 4.2 (FL-TP most expensive)')
put('real_human_max_time_setting', max(((hrs(g(H, cm, mc)), f'{cm}:{mc}') for cm, mcs in (('fastga', (100, 500)), ('fastga-no-diff', (100, 500)), ('edit-distance', TH), ('diagonal-distance', TH)) for mc in mcs))[1], 'Results 4.2')
put('real_BGZIP_h', f'{BG[H][1]:.2f} (human), {BG[P][1]:.2f} (primate), max {max(BG[H][2], BG[P][2]):.2f} GiB', 'Results 4.2')
bs = [BG[ds][0] / (a['tpa'] / G) for ds in PAF for a in ad(ds)]
put('real_BGZIP_over_adaptive', rng(min(bs), max(bs), '{:.1f}').replace('.0', ''), 'Results 4.2, Abstract, Discussion (7.6-110)')
dsh = lambda a: 100 * a['dc'] / (a['dc'] + a['de'])
put('real_DB_decomp_share_max', f'{max(dsh(g(ds,"diagonal-distance",mc)) for ds in PAF for mc in TH):.2f}%', 'Results 4.2 (under 1%)')
for ds, lab in ((H, 'human'), (P, 'primate')):
    v = [dsh(g(ds, 'edit-distance', mc)) for mc in TH]; put(f'real_{lab}_EB_decomp_share', rng(min(v), max(v), '{:.1f}'), 'Results 4.2')
e128, d32 = g(H, 'edit-distance', 128), g(H, 'diagonal-distance', 32)
put('real_human_EB128_ratio_DB32_ratio', f'{e128["tpa"]/G/PAF[H]:.3f} vs {d32["tpa"]/G/PAF[H]:.3f}', 'Results 4.2')
put('real_human_EB128_over_DB32_time_mem', f'{hrs(e128)/hrs(d32):.2f}, {gib(e128)/gib(d32):.2f}', 'Results 4.2 (about half the time and memory)')
put('real_human_EB128_DB32_h', f'{hrs(e128):.1f} vs {hrs(d32):.1f}', 'Results 4.2')
# Dataset description, Table 2 BGZIP row
def bp3(v):
    for u, f in (('Tbp', 1e12), ('Gbp', 1e9), ('Mbp', 1e6), ('Kbp', 1e3)):
        if v >= f: x = v / f; return f"{x:.{max(0, 2 - int(math.log10(x)))}f} {u}"
    return f'{v:.0f} bp'
for ds, lab in ((H, 'human'), (P, 'primate')):
    t = next(l.rstrip('\n').split('\t') for l in open(f'{D}/real-data/{ds}.aln-stats.tsv') if l.startswith('TOTAL'))
    put(f'real_{lab}_n_aln', f'{int(t[1]):,}', 'Results 4.2, Fig S12'); put(f'real_{lab}_n_files', str(NF[ds]), 'Results 4.2')
    score_file = f'{D}/real-data/{ds}.input-score-frequency' + ('.tsv' if lab == 'human' else '.by-target.tsv')
    with open(score_file, newline='') as f:
        zero_scores = sum(int(row['frequency']) for row in csv.DictReader(f, delimiter='\t') if float(row['score']) == 0)
    put(f'S4_{lab}_zero_scores', f'{zero_scores:,}', 'Fig S12 caption')
    put(f'real_{lab}_len_total_mean_max', f'{bp3(float(t[2]) * 1e9)}; {bp3(float(t[4]))}; {bp3(float(t[6]))}', 'Results 4.2')
    put(f'real_{lab}_identity_pct', f'{100 * float(t[9]):.1f}', 'Results 4.2')
    put(f'real_{lab}_BGZIP_row', f'{BG[ds][0]:.2f} & {BG[ds][0] / PAF[ds]:.3f} & {BG[ds][1]:.2f} & {BG[ds][2]:.2f}', 'Table 2')
put('real_primate_FL100_tp', f'{g(P,"fastga",100)["tp"]/1e9:.2f} B', 'Supp Section 7')
fa = [(g(ds, 'fastga', 100)['tpa'] / a['tpa']) for ds in PAF for a in ad(ds)]
put('abs_FL100_over_adaptive', rng(min(fa), max(fa), '{:.1f}'), 'Abstract (2.7-27)')
# Abstract: FL setting vs smallest adaptive file reconstructing in equal or less time
fq, nofast = [], []
for ds in PAF:
    for cm in ('fastga', 'fastga-no-diff'):
        for (c, mc, dd), f in R[ds].items():
            if c != cm or dd != 'gap-affine2p' or f['n'] != NF[ds]: continue
            ok = [a['tpa'] for a in ad(ds) if hrs(a) <= hrs(f)]
            if ok: fq.append(f['tpa'] / min(ok))
            else: nofast.append(f'{ds}:{cm}:{mc}')
print(f'[numbers] abstract FL vs adaptive at <= time: {len(fq)} FL settings, none faster for {nofast}', file=sys.stderr)
put('abs_FL_over_adaptive_at_time', f'{min(fq):.2f}-{max(fq):.1f}', 'Abstract (option b)')
if sorted(nofast) != ['t2t-ape-pangenome:fastga-no-diff:100', 't2t-ape-pangenome:fastga:100']: sys.exit(f'[numbers] abstract exception (shortest primate spacing) no longer holds: {nofast}')
put('abs_FL_over_adaptive_at_time_max', f'{max(fq):.1f}', 'Abstract (up to, except shortest primate spacing)')
put('real_FL_faster_than_all', ','.join(nofast), 'Results 4.2 (only the shortest spacing on primates)')
pa = [PAF[ds] / (a['tpa'] / G) for ds in PAF for a in ad(ds)]
put('abs_PAF_over_adaptive', rng(min(pa), max(pa), '{:.0f}'), 'Abstract, Discussion (24-395)')
put('disc_primate_DB_peak_GiB', f'{max(gib(g(P,"diagonal-distance",mc)) for mc in TH):.0f}', 'Discussion (113 GiB)')
# Section 7, real: 1aln vs TPA (+idx), l=100, edit
ix = C.Counter()
for x in csv.DictReader(open(f'{D}/real-data/fltp-tpa-index-sizes.tsv'), delimiter='\t'):
    if x['distance'] == 'edit' and x['mc'] == '100': ix[(x['dataset'], x['method'])] += int(x['tpa_bytes']) + int(x['idx_bytes'])
s7s, s7t, s7m, nd = [], [], [], []
for ds, lab in ((H, 'human'), (P, 'primate')):
    for tp, na, nm in (('fastga', 'fastga-native', 'FL'), ('fastga-no-diff', 'fastga-native-nodiff', 'FLnd')):
        a, n = g(ds, tp, 100, 'edit'), g(ds, na, 100, 'edit')
        ti = ix[(ds, tp)] / G; tn = n['tpa'] / G
        d = 3 if ds == P else 2
        put(f'S2_{lab}_{nm}_1aln', f'{tn:.2f} & {tn/PAF[ds]:.3f}x & {hrs(n):.{d}f} & {gib(n):.2f}', 'Table S2')
        put(f'S2_{lab}_{nm}_TPA', f'{ti:.2f} & {ti/PAF[ds]:.3f}x & {hrs(a):.{d}f} & {gib(a):.2f}', 'Table S2')
        s7s.append(tn / ti); s7t.append(hrs(n) / hrs(a)); s7m.append(gib(n) / gib(a))
    for fmt in ('TPA', '1aln'):
        w, o = (ix[(ds, 'fastga-no-diff')], ix[(ds, 'fastga')]) if fmt == 'TPA' else (g(ds, 'fastga-native-nodiff', 100, 'edit')['tpa'], g(ds, 'fastga-native', 100, 'edit')['tpa'])
        nd.append(100 * w / o)
put('S7_real_1aln_over_TPAidx_size', rng(min(s7s), max(s7s), '{:.2f}'), 'Supp Section 7')
put('S7_real_1aln_over_TPA_time', rng(min(s7t), max(s7t), '{:.2f}'), 'Supp Section 7 (1aln slower if > 1)')
put('S7_real_1aln_over_TPA_mem', rng(min(s7m), max(s7m), '{:.2f}'), 'Supp Section 7')
put('S7_real_nd_over_diff_storage_pct', rng(min(nd), max(nd), '{:.0f}'), 'Supp Section 7 (50-55%)')
# Supp Section 6: ES-2bit bench (es2bit_bench all.tsv)
es = {x['file'].rsplit('/', 1)[-1].removesuffix('.paf'): {k: float(v) for k, v in x.items() if k != 'file' and not k.endswith('_cigar_identical')}
      for x in csv.DictReader(open(f'{D}/simulated-data/es2bit-bench.tsv'), delimiter='\t')}
col = lambda c, keys=es: [es[k][c] for k in keys]
k100 = [k for k in es if k.startswith('set_100000_')]; w = es['set_100000_020']
put('S6_es2bit_dec_ns', rng(min(col('es2bit_dec_ns_per_e')), max(col('es2bit_dec_ns_per_e')), '{:.0f}'), 'Supp Section 6')
put('S6_DB_dec_ns_100k', rng(min(col('dbtp_dec_ns_per_e', k100)), max(col('dbtp_dec_ns_per_e', k100)), '{:,.0f}'), 'Supp Section 6 (n=100 Kbp)')
put('S6_es2bit_fastest', f"{sum(x['es2bit_dec_ns_per_e'] < min(x[f'{m}_dec_ns_per_e'] for m in ('fltp', 'fltp_nd', 'ebtp', 'dbtp')) for x in es.values())} of {len(es)}", 'Supp Section 6 (fastest in most conditions)')
put('S6_es2bit_bits_100bp_0001', f"{es['set_100_0001']['es2bit_tpa_bits_per_e']:.0f}", 'Supp Section 6 (up to 8)')
put('S6_100k_20_FL_EB_DB_bits', ', '.join(f"{w[f'{m}_tpa_bits_per_e']:.2f}" for m in ('fltp', 'ebtp', 'dbtp')), 'Supp Section 6')
put('S6_100k_20_ES_over_DB', f"{w['es2bit_tpa_bits_per_e'] / w['dbtp_tpa_bits_per_e']:.0f}", 'Supp Section 6 (54x)')
put('S6_100k_20_ESgz_over_DB', f"{w['es2bit_tpa_gz_bits_per_e'] / w['dbtp_tpa_bits_per_e']:.0f}", 'Supp Section 6 (43x)')
put('S6_cigar_bits', rng(min(col('cigar_tpa_bits_per_e')), max(col('cigar_tpa_bits_per_e')), '{:.0f}'), 'Supp Section 6')
# ---- R2.1: FL vs adaptive trade-off ----
fls = lambda ds: [(cm, mc, f) for (cm, mc, d), f in R[ds].items() if cm in ('fastga', 'fastga-no-diff') and d == 'gap-affine2p' and f['n'] == NF[ds]]
for ds, lab in ((H, 'human'), (P, 'primate')):
    F = fls(ds); qt, nm, fast = [], 0, []
    for cm, mc, f in F:
        ok = [a['tpa'] for a in ad(ds) if hrs(a) <= hrs(f)]
        if ok: qt.append(f['tpa'] / min(ok))
        else: fast.append(f)
        nm += any(a['tpa'] <= f['tpa'] and gib(a) <= gib(f) for a in ad(ds))
    put(f'real_{lab}_FL_dominated_time', f'{len(qt)} of {len(F)}', 'Results 4.2 (R2.1)')
    put(f'real_{lab}_FL_over_adaptive_at_time', f'{min(qt):.2f}-{max(qt):.2f}', 'Results 4.2 (R2.1)')
    put(f'real_{lab}_FL_dominated_mem', f'{nm} of {len(F)}', 'Results 4.2 (R2.1)')
    if lab == 'primate':
        put('real_primate_FL_fastest_h', f"{max(hrs(f) for f in fast):.2f} vs {min(hrs(a) for a in ad(ds)):.2f}", 'Results 4.2 (R2.1, l=100 vs fastest adaptive)')
        print(f'[numbers] primate FL settings faster than every adaptive: {[(c, m) for c, m, f in F if f in fast]}', file=sys.stderr)
# Sims 100 Kbp: FL time / fastest adaptive at <= size
def sweep(rows, mode):
    S = C.defaultdict(dict)
    for r in rows:
        if int(float(r['l'])) != 100000 or 'native' in r['tp_type'] or r['memory_mode'] != mode: continue
        if r['tp_type'] != 'standard' and int(r['mc']) > 3000: continue
        m = r['tp_type'] if r['tp_type'] != 'standard' else r['cm']
        if (m, int(r['mc'])) in S[r['e']]: sys.exit(f"[numbers] duplicate sim row {r['e']} {m} {r['mc']}")
        S[r['e']][(m, int(r['mc']))] = (float(r['size_tpa_bytes']), rec(r))
    return S
def fl_vs_ad(S):
    q = C.defaultdict(list)
    for e, d in S.items():
        if len(d) != 42: sys.exit(f'[numbers] sim {e}: {len(d)} settings, expected 42')
        for (m, mc), (sz, t) in d.items():
            if m.startswith('fastga'):
                ok = [tt for (mm, _), (ss, tt) in d.items() if not mm.startswith('fastga') and ss <= sz]
                if ok: q[e].append(t / min(ok))
    return q
q = fl_vs_ad(sweep(sim, SIM_M)); allq = [x for v in q.values() for x in v]
put('sim_100k_FL_over_fastest_adaptive', rng(min(allq), max(allq), '{:.2f}'), 'Results 4.1 (R2.1)')
put('sim_100k_FL_faster_count', f'{sum(x < 1 for x in allq)} of {len(allq)}', 'Results 4.1 (R2.1)')
qa = q   # gap-affine2p 100 Kbp sweep
for e in sorted(qa): print(f'[numbers] gap-affine2p 100 Kbp e={e}: FL/fastest adaptive {min(qa[e]):.2f}-{max(qa[e]):.2f}, FL slower in {sum(x > 1 for x in qa[e])} of {len(qa[e])}', file=sys.stderr)
if {len(v) for v in qa.values()} != {20}: sys.exit('[numbers] gap-affine2p sims: expected 20 FL settings per rate')
put('simG_FL_slower', ', '.join(f'{sum(x > 1 for x in qa[e])}' for e in ('0.001', '0.01', '0.05', '0.10', '0.20')), 'not in the current text (of 20 FL settings at 0.1-20%)')
put('simG_FL_over_adaptive_max_10_20', f'{max(qa["0.10"] + qa["0.20"]):.1f}', 'not in the current text')
dv = dict((k, v) for k, v, w in out); ft = [[int(x) for x in dv[f'real_{lab}_FL_dominated_time'].split(' of ')] for lab in ('human', 'primate')]
put('real_FL_dominated_time_total', f'{ft[0][0] + ft[1][0]} of {ft[0][1] + ft[1][1]}', 'Results 4.2 (R2.1)')
mm = [[int(v) for v in dv[f'real_{lab}_FL_dominated_mem'].split(' of ')] for lab in ('human', 'primate')]
put('real_FL_dominated_mem_total', f'{mm[0][0] + mm[1][0]} of {mm[0][1] + mm[1][1]}', 'Results 4.2 (R2.1)')
# Results 4.1 (R2.1): FL-TP settings beaten by an adaptive setting (equal or smaller file, faster), 10 and 100 Kbp
FB = {}
for L in (10000, 100000):
    for e in E:
        g = [r for r in sim if int(float(r['l'])) == L and abs(float(r['e']) - e) < 1e-9 and r['memory_mode'] == SIM_M and 'native' not in r['tp_type']]
        fl = [r for r in g if r['tp_type'] in ('fastga', 'fastga-no-diff') and int(r['mc']) <= 3000]; ad = [r for r in g if r['tp_type'] == 'standard']
        if len(fl) != 20 or not ad: sys.exit(f'[numbers] {L} {e}: {len(fl)} FL, {len(ad)} adaptive settings')
        FB[(L, e)] = sum(any(float(a['size_tpa_bytes']) <= float(f['size_tpa_bytes']) and rec(a) < rec(f) for a in ad) for f in fl)
put('simG_FL_beaten_10k_100k', '; '.join(f"{L // 1000}K: " + ', '.join(str(FB[(L, e)]) for e in E) for L in (10000, 100000)), 'Results 4.1 (of 20 FL settings at 0.1-20%; low vs high divergence wording)')
# Results 4.1 (2026-11-30): every EB-TP and DB-TP setting at 100 Kbp against BGZIP
ab = [float(r['size_cigar_bgzip_bytes']) / float(r['size_tpa_bytes']) for r in sim if int(float(r['l'])) == 100000 and r['tp_type'] == 'standard' and r['memory_mode'] == SIM_M]
if len(ab) != 110: sys.exit(f'[numbers] 100 Kbp adaptive settings: {len(ab)}, expected 110')
put('sim_100k_adaptive_vs_BGZIP', f'{min(ab):.1f}-{max(ab):.0f}', 'Results 4.1 (every EB-TP and DB-TP setting, 100 Kbp, all error rates)')
# Results 4.1 (2026-11-30): 100 Kbp, every setting (FL-TP and FL-TP nd l <= 3,000, EB-TP and DB-TP 16-1,024) instead of the defaults
A100 = [r for r in sim if int(float(r['l'])) == 100000 and r['memory_mode'] == SIM_M and 'native' not in r['tp_type'] and (r['tp_type'] == 'standard' or int(r['mc']) <= 3000)]
meth = lambda r: {'fastga': 'FL', 'fastga-no-diff': 'FL'}.get(r['tp_type'], 'EB' if r['cm'] == 'edit-distance' else 'DB')
if C.Counter(map(meth, A100)) != {'FL': 100, 'EB': 55, 'DB': 55}: sys.exit(f'[numbers] 100 Kbp settings: {C.Counter(map(meth, A100))}')
g1 = lambda v: f'{v:.2f}'.rstrip('0').rstrip('.') if v < 10 else f'{v:,.0f}'.replace(',', '{,}')
t = [rec(r) for r in A100]; put('sim_100k_recon_s_all', f'{g1(min(t))} to {g1(max(t))}', 'Results 4.1 (seconds, every setting)')
sp = [float(r['align_runtime_sec']) / rec(r) for r in A100 if r['align_runtime_sec'] != 'NA']
put('sim_100k_speedup_all', f'{min(sp):.0f}-{max(sp):.0f}', 'Results 4.1 (x faster than aligning from scratch, every setting with a baseline)')
for m in ('FL', 'EB', 'DB'):
    put(f'sim_100k_decomp_share_max_all_{m}', f"{100 * max(share(r) for r in A100 if meth(r) == m):.0f}", 'Results 4.1 (% of reconstruction time, every setting)')
FE = {}
for L in (10000, 100000):
    for e in E:
        g = [r for r in sim_e if int(float(r['l'])) == L and abs(float(r['e']) - e) < 1e-9 and r['memory_mode'] == SIM_M and 'native' not in r['tp_type']]
        fl = [r for r in g if r['tp_type'] in ('fastga', 'fastga-no-diff') and int(r['mc']) <= 3000]; ad = [r for r in g if r['tp_type'] == 'standard']
        if len(fl) != 20 or not ad: sys.exit(f'[numbers] edit {L} {e}: {len(fl)} FL, {len(ad)} adaptive settings')
        FE[(L, e)] = sum(any(float(a['size_tpa_bytes']) <= float(f['size_tpa_bytes']) and rec(a) < rec(f) for a in ad) for f in fl)
put('simE_FL_beaten_10k_100k', '; '.join(f"{L // 1000}K: " + ', '.join(str(FE[(L, e)]) for e in E) for L in (10000, 100000)), 'Results 4.1 (edit sims, of 20 FL settings at 0.1-20%; "FL-TP faster in most settings" wording)')
# Edit bases in indels >= 50 bp, per PAF file (data/edit-density.tsv from scripts/rev2-tmp/density_table.py)
ED = {}
for r in csv.DictReader(open(f'{D}/edit-density.tsv'), delimiter='\t'):
    if r['class'] == 'all': ED[r['input']] = 100 * int(r['indel_ge50']) / (int(r['mismatch']) + int(r['ins']) + int(r['del']))
for g, n in (('hum', 466), ('pri', 16)):
    v = [x for k, x in ED.items() if k.startswith(g + '_')]
    if len(v) != n: sys.exit(f'[numbers] edit-density {g}: {len(v)} files, expected {n}')
    put(f'real_indel50_share_{g}', f'{math.floor(min(v))}-{math.ceil(max(v))}', 'Results 4.2 (% of edit bases in indels >= 50 bp, min-max over files)')
sm = max(x for k, x in ED.items() if k.startswith('sim_'))
if sm >= 0.01: sys.exit(f'[numbers] simulations with {sm:.3f}% of edit bases in indels >= 50 bp (text says under 0.01%)')
put('sim_indel50_share_max', f'{sm:.4f}', 'Results 4.2 (max over the 10 100 Kbp sims, text: under 0.01%)')
# Pooled over all PAF files of each pangenome: edited bases in indels >= 50 bp (data/edit-density.tsv) and edited bases per 100 bp window,
# mean and SD (data/edit-window-stats.tsv from scripts/rev2-tmp/indel_window_stats.py and plot_indel_window.R)
EDA = [r for r in csv.DictReader(open(f'{D}/edit-density.tsv'), delimiter='\t') if r['class'] == 'all']
for g in ('hum', 'pri'):
    R = [r for r in EDA if r['input'].startswith(g + '_')]
    put(f'real_indel50_pooled_{g}', f"{100 * sum(int(r['indel_ge50']) for r in R) / sum(int(r['mismatch']) + int(r['ins']) + int(r['del']) for r in R):.0f}", 'Results 4.2 (% of edited bases in indels >= 50 bp, all files)')
EWS = list(csv.DictReader(open(f'{D}/edit-window-stats.tsv'), delimiter='\t'))
def pooled(rows):
    W = sum(float(r['windows']) for r in rows); M = sum(float(r['windows']) * float(r['mean']) for r in rows) / W
    return M, math.sqrt(sum(float(r['windows']) * (float(r['sd']) ** 2 + float(r['mean']) ** 2) for r in rows) / W - M * M)
for g, n, fm in (('hum', 466, '.1f'), ('pri', 16, '.0f')):
    R = [r for r in EWS if r['input'].startswith(g + '_')]
    if len(R) != n: sys.exit(f'[numbers] edit-window-stats {g}: {len(R)} files, expected {n}')
    m, s = pooled(R); put(f'real_win_mean_sd_{g}', f'{m:{fm}}, {s:.0f}', 'Results 4.2 (edited bases per 100 bp window, mean and SD, all files)')
for e in ('001', '010'):
    m, s = pooled([r for r in EWS if r['input'] == 'sim_gap_' + e]); put(f'sim_win_mean_sd_{e}', f'{m:.1f}, {s:.1f}', f'Results 4.2 (gap sim {e}: mean and SD per 100 bp window)')
for k, v, w in out: print(f'{k}\t{v}\t{w}')
print(f'[numbers] {len(out)} values from {D}', file=sys.stderr)
