#!/usr/bin/env python3
"""Put the new data-derived numbers into the tex.

Each edit renders the sentence with the old values (must be in the tex
exactly once) and with the new values (changed numbers in \\revtwo{}).
Usage: apply_paper_numbers.py <old numbers.tsv> <new numbers.tsv> <paper dir> [regex: only templates matching it]
"""
import re, sys, math
O = {l.split('\t')[0]: l.split('\t')[1] for l in open(sys.argv[1])}
N = {l.split('\t')[0]: l.split('\t')[1] for l in open(sys.argv[2])}
P = sys.argv[3]
def rv(o, n): return o if o == n else r'\revtwo{' + n + '}'
def part(k, i, sep=', '): return lambda d: d[k].split(sep)[i]
def lo(k): return lambda d: d[k].split('-')[0]
def hi(k): return lambda d: d[k].split('-')[1]
def pct(k): return lambda d: d[k].rstrip('%')
# (file, template, {slot: getter}, fixed old values, [new-wording template])
E = [
 ('sections/04.results.tex', r'BGZIP achieves the best compression (\mbox{{{r}}} ratio across error rates)', {'r': lambda d: d['sim_bgzip_100bp_ratio']}, {}),
 ('sections/04.results.tex', r'\mbox{{{h}}}\,h ($\delta{{=}}32$-128) at \mbox{{{m}}}\,GiB', {'h': lambda d: d['real_human_EB_all_h'], 'm': lambda d: d['real_human_EB_all_GiB']}, {'h': '2.6-3.7', 'm': '32-36'},
  r'\mbox{{{h}}}\,h \revtwo{{($\delta{{=}}16$-1{{,}}024)}} at \mbox{{{m}}}\,GiB'),
 ('sections/04.results.tex', r'\mbox{{{h}}}\,h at \mbox{{{m}}}\,GiB on the primate pangenome', {'h': lambda d: d['real_primate_EB_all_h'], 'm': lambda d: d['real_primate_EB_all_GiB']}, {'h': '0.1-0.2', 'm': '24-28'}),
 ('sections/04.results.tex', r'taking \mbox{{{hh}}}\,h at \mbox{{{hg}}}\,GiB on the human pangenome and \mbox{{{ph}}}\,h at \mbox{{{pg}}}\,GiB on the primate pangenome',   # DB-TP b=16 to b=1,024 (user 2026-11-27)
  {'hh': lambda d: d['real_human_DB16_h_GiB'].split(' h')[0] + '-' + d['real_human_DB1024_h_GiB'].split(' h')[0], 'hg': lambda d: d['real_human_DB16_h_GiB'].split(', ')[1].split(' ')[0] + '-' + d['real_human_DB1024_h_GiB'].split(', ')[1].split(' ')[0],
   'ph': lambda d: d['real_primate_DB16_h_GiB'].split(' h')[0] + '-' + d['real_primate_DB1024_h_GiB'].split(' h')[0], 'pg': lambda d: d['real_primate_DB16_h_GiB'].split(', ')[1].split(' ')[0] + '-' + d['real_primate_DB1024_h_GiB'].split(', ')[1].split(' ')[0]}, {}),
 ('sections/04.results.tex', r'({r}$\times$) \revtwo{{{p} at about a third of the memory}}',   # high data (2026-11-26): EB128/DB32 memory 0.32
  {'r': lambda d: d['real_human_EB128_ratio_DB32_ratio'].split(' vs ')[0], 'p': lambda d: 'in ' + d['real_human_EB128_DB32_h'].replace(' vs ', ' versus ') + r'\,h and'}, {}),
 ('sections/04.results.tex', r'under {db}\% for DB-TP and \mbox{{{h}}}\% (human) or \mbox{{{p}}}\% (primate) for EB-TP',
  {'db': lambda d: f"{int(2 * float(pct('real_DB_decomp_share_max')(d))) / 2 + 0.5:g}", 'h': lambda d: d['real_human_EB_decomp_share'], 'p': lambda d: d['real_primate_EB_decomp_share']}, {}),
 ('paper-supplementary.tex', r'but reconstructs ${a}$--${b}\times$ faster and at ${c}$--${e}\times$ lower memory',
  {'a': lo('S7_sim_TPA_over_1aln_time'), 'b': hi('S7_sim_TPA_over_1aln_time'), 'c': lo('S7_sim_TPA_over_1aln_mem'), 'e': hi('S7_sim_TPA_over_1aln_mem')}, {}),
 ('paper-supplementary.tex', r'but the reconstruction is ${a}$--${b}\times$ slower than TPA and uses ${c}$--${e}\times$ more memory',
  {'a': lo('S7_real_1aln_over_TPA_time'), 'b': hi('S7_real_1aln_over_TPA_time'), 'c': lo('S7_real_1aln_over_TPA_mem'), 'e': hi('S7_real_1aln_over_TPA_mem')}, {}),
]
for lab, nm in (('FL-TP (1aln)    ', 'S2_{}_FL_1aln'), ('FL-TP (TPA)     ', 'S2_{}_FL_TPA'), ('FL-TP nd (1aln) ', 'S2_{}_FLnd_1aln'), ('FL-TP nd (TPA)  ', 'S2_{}_FLnd_TPA')):
    slots = {}
    for ds in ('human', 'primate'):
        for i, c in enumerate(('s', 'r', 't', 'm')):
            slots[f'{ds[0]}{c}'] = (lambda k, i: lambda d: d[k].replace('x', r'$\times$').split(' & ')[i])(nm.format(ds), i)
    E.append(('paper-supplementary.tex', lab + r' & {hs} & {hr} & {ht} & {hm} & {ps} & {pr} & {pt} & {pm} \\', slots, {}))
E.append(('paper-supplementary.tex', r'The decompression part tracks the number of tracepoints, so it is largest for FL-TP, and shrinks as divergence rises',   # reworded by the user
          {}, {}, r'The decompression part is largest for FL-TP, and shrinks as divergence rises'))
# Supp Section 8: old values fixed (sweep file not in git HEAD)
s8 = lambda k, i, th=False: (lambda d: (lambda v: v.replace(',', '{,}') if th else v)(d[k].split(', ')[i]))
E.append(('paper-supplementary.tex', r'DB-TP tracepoints grow {dbf}-fold, from {db0} to {db1}, and its compression ratio from {dbr0} to {dbr1}, because a drifting diagonal forces more tracepoints. EB-TP tracepoints grow {ebf}-fold, from {eb0} to {eb1}, and its ratio from {ebr0} to {ebr1}, because it bounds the edit count rather than the drift. DB-TP is smaller than EB-TP up to I/D {c0} and larger from I/D {c1}.',
          {'dbf': lambda d: d['S8_DB_fold'], 'db0': s8('S8_DB_tps', 0, True), 'db1': s8('S8_DB_tps', 1, True), 'dbr0': s8('S8_DB_ratio', 0), 'dbr1': s8('S8_DB_ratio', 1),
           'ebf': lambda d: d['S8_EB_fold'], 'eb0': s8('S8_EB_tps', 0, True), 'eb1': s8('S8_EB_tps', 1, True), 'ebr0': s8('S8_EB_ratio', 0), 'ebr1': s8('S8_EB_ratio', 1),
           'c0': s8('S8_cross', 0), 'c1': s8('S8_cross', 1)},
          {'dbf': '73', 'db0': '3{,}156', 'db1': '230{,}694', 'dbr0': '0.013', 'dbr1': '0.056', 'ebf': '2.8', 'eb0': '53{,}692', 'eb1': '148{,}754',
           'ebr0': '0.027', 'ebr1': '0.040', 'c0': '6.30', 'c1': '7.67'}))
# Numbers that only changed with the 2d-delta-huffman rerun
# Real-data compression: changed with 2d-delta-huffman
rx = lambda k, i: lambda d: d[k].split(' to ')[i].rstrip('x')
r2 = lambda k: lambda d: '-'.join(v if float(v) < 10 else f'{float(v):.0f}' for v in d[k].split('-'))
E.append(('sections/04.results.tex', r'DB-TP achieves {d1}$\times$ ($b{{=}}32$)\revtext{{ to {d2}$\times$ ($b{{=}}256$)}} compression ratio on the human pangenome, and {p1}$\times$\revtext{{ to {p2}$\times$}} on the primate pangenome. EB-TP ranges from {e1}$\times$ ($\delta{{=}}32$) to \revtext{{{e2}$\times$ ($\delta{{=}}256$)}} on human data, and from {q1}$\times$ to \revtext{{{q2}$\times$}} on primate data',
          {'d1': rx('real_human_DB_ratio_16_1024', 0), 'd2': rx('real_human_DB_ratio_16_1024', 1), 'p1': rx('real_primate_DB_ratio_16_1024', 0), 'p2': rx('real_primate_DB_ratio_16_1024', 1),
           'e1': rx('real_human_EB_ratio_16_1024', 0), 'e2': rx('real_human_EB_ratio_16_1024', 1), 'q1': rx('real_primate_EB_ratio_16_1024', 0), 'q2': rx('real_primate_EB_ratio_16_1024', 1)},
          {'d1': '0.024', 'd2': '0.017', 'p1': '0.006', 'p2': '0.003', 'e1': '0.042', 'e2': '0.020', 'q1': '0.025', 'q2': '0.006'},
          r'DB-TP achieves {d1}$\times$ \revtwo{{($b{{=}}16$)}}\revtext{{ to {d2}$\times$ \revtwo{{($b{{=}}1{{,}}024$)}}}} compression ratio on the human pangenome, and {p1}$\times$\revtext{{ to {p2}$\times$}} on the primate pangenome. EB-TP ranges from {e1}$\times$ \revtwo{{($\delta{{=}}16$)}} to \revtext{{{e2}$\times$ \revtwo{{($\delta{{=}}1{{,}}024$)}}}} on human data, and from {q1}$\times$ to \revtext{{{q2}$\times$}} on primate data'))
# Segment lengths, score shares: every tested threshold (16-1024)
sl = lambda k, i: lambda d: (lambda v: f'{v:.0f} bp' if v < 1000 else f'{v / 1000:.1f} Kbp')(float(d[k].split(' to ')[i].replace(',', '')))
num1 = lambda f: lambda d: f(d).split(' ')[0]
E.append(('sections/04.results.tex', r"DB-TP's mean segment length ranges from {d1} ($b{{=}}32$) to {d2} ($b{{=}}256$), versus {e1}--{e2} for EB-TP ($\delta{{=}}32$--$256$). At the tightest thresholds DB-TP ($b{{=}}32$) already emits fewer than half as many tracepoints as EB-TP ($\delta{{=}}32$; {t1} vs {t2} billion), with the full per-parameter counts in \revtwo{{Supplementary Table~S4}}. The primate pangenome shows the same pattern at a finer scale (DB-TP {pd1}--{pd2} segments, EB-TP {pe1}--{pe2})",
          {'d1': sl('real_human_DB_seglen_16_1024_bp', 0), 'd2': sl('real_human_DB_seglen_16_1024_bp', 1), 'e1': num1(sl('real_human_EB_seglen_16_1024_bp', 0)), 'e2': sl('real_human_EB_seglen_16_1024_bp', 1),
           't1': lambda d: d['real_human_tp_DB16_EB16_billion'].split(' vs ')[0], 't2': lambda d: d['real_human_tp_DB16_EB16_billion'].split(' vs ')[1],
           'pd1': num1(sl('real_primate_DB_seglen_16_1024_bp', 0)), 'pd2': sl('real_primate_DB_seglen_16_1024_bp', 1), 'pe1': sl('real_primate_EB_seglen_16_1024_bp', 0), 'pe2': sl('real_primate_EB_seglen_16_1024_bp', 1)},
          {'d1': '16.3 Kbp', 'd2': '43.1 Kbp', 'e1': '7.0', 'e2': '28.7 Kbp', 't1': '4.70', 't2': '11.01', 'pd1': '3.3', 'pd2': '11.4 Kbp', 'pe1': '772 bp', 'pe2': '4.4 Kbp'},
          r"DB-TP's mean segment length ranges from {d1} \revtwo{{($b{{=}}16$)}} to {d2} \revtwo{{($b{{=}}1{{,}}024$)}}, versus {e1}--{e2} for EB-TP \revtwo{{($\delta{{=}}16$--$1{{,}}024$)}}. At the tightest thresholds DB-TP \revtwo{{($b{{=}}16$)}} already emits fewer than half as many tracepoints as EB-TP \revtwo{{($\delta{{=}}16$}}; {t1} vs {t2} billion), with the full per-parameter counts in \revtwo{{Supplementary Table~S4}}. The primate pangenome shows the same pattern at a finer scale (DB-TP {pd1}--{pd2} segments, EB-TP {pe1}--{pe2})"))
E.append(('sections/04.results.tex', r'({a} to {b}\% across all thresholds)', {'a': lo('real_human_identical_pct'), 'b': hi('real_human_identical_pct')}, {'a': '93.9', 'b': '99.8'}))
E.append(('sections/04.results.tex', r'most reconstructions strictly improved on the heuristic input, from {a} to {b}\% for EB-TP and from {c} to {d}\% for DB-TP',
          {'a': lo('real_primate_improved_pct_EB'), 'b': hi('real_primate_improved_pct_EB'), 'c': lo('real_primate_improved_pct_DB'), 'd': hi('real_primate_improved_pct_DB')},
          {'a': '68.4', 'b': '84.7', 'c': '75.7', 'd': '87.1'},
          r'reconstructions strictly improved on the heuristic input \revtwo{{in}} {a} to {b}\% \revtwo{{of cases}} for EB-TP and {c} to {d}\% for DB-TP'))
E.append(('sections/04.results.tex', r'but stores \mbox{{{b}}}$\times$ more', {'b': r2('real_BGZIP_over_adaptive')}, {}))
E.append(('paper-main.tex', r'On real \revtwo{{human and primate}} pangenomes, \revtwo{{the smallest}} adaptive files \revtwo{{were}} \mbox{{{f}}}$\times$ smaller than \revtwo{{the corresponding}} fixed-length \revtwo{{files while requiring equal or shorter}} reconstruction \revtwo{{times}}, \revtwo{{and}} adaptive tracepoints \revtwo{{produced}} files \mbox{{{b}}}$\times$ smaller than BGZIP-compressed PAF and \mbox{{{p}}}$\times$ smaller than uncompressed PAF',
          {'f': lambda d: d['abs_FL_over_adaptive_at_time_max'], 'b': r2('real_BGZIP_over_adaptive'), 'p': r2('abs_PAF_over_adaptive')}, {'f': '2.7-27'},
          r'On real \revtwo{{human and primate}} pangenomes, adaptive files \revtwo{{were up to}} \mbox{{{f}}}$\times$ smaller than fixed-length \revtwo{{files while requiring equal or shorter}} reconstruction \revtwo{{times, except against the shortest trace spacing on the primate pangenome}}, \revtwo{{and}} adaptive tracepoints \revtwo{{produced}} files \mbox{{{b}}}$\times$ smaller than BGZIP-compressed PAF and \mbox{{{p}}}$\times$ smaller than uncompressed PAF'))
# Parity comparisons instead of default settings (2026-11-30)
E.append(('sections/04.results.tex', r'every EB-TP and DB-TP setting produces files \mbox{{{x}}}$\times$ smaller than BGZIP', {'x': lambda d: d['sim_100k_adaptive_vs_BGZIP']}, {}))
E.append(('sections/04.results.tex', r'per condition in}} \revtwo{{{t} seconds at every setting ({sp}$\times$}} faster than aligning from scratch)', {'t': lambda d: d['sim_100k_recon_s_all'], 'sp': lambda d: d['sim_100k_speedup_all']}, {}))
E.append(('sections/04.results.tex', r'up to \revtwo{{{fl}}}\% of total reconstruction time for FL-TP, up to \revtwo{{{eb}}}\% for EB-TP, and up to \revtwo{{{db}}}\% for DB-TP}} \revtwo{{across settings}}',
          {'fl': lambda d: d['sim_100k_decomp_share_max_all_FL'], 'eb': lambda d: d['sim_100k_decomp_share_max_all_EB'], 'db': lambda d: d['sim_100k_decomp_share_max_all_DB']}, {}))
E.append(('sections/04.results.tex', r'reconstructs faster than EB-TP on 10-100~Kbp alignments at 5-20\% divergence (EB-TP takes {x}$\times$ longer)', {'x': lambda d: d['simG_EB_over_DB_time_at_size_hidiv']}, {}))
E.append(('sections/04.results.tex', r'EB-TP reconstructs with {m}$\times$ less memory than DB-TP and in {t}$\times$ its time, and only DB-TP at $b{{=}}{b0}$ and {b1} produces files smaller than any EB-TP file',
          {'m': lambda d: d['real_EB_over_DB_at_size'].split('; ')[0], 't': lambda d: d['real_EB_over_DB_at_size'].split('; ')[1], 'b0': lambda d: d['real_EB_over_DB_at_size'].split('; ')[2].split(' and ')[0], 'b1': lambda d: d['real_EB_over_DB_at_size'].split('; ')[2].split(' and ')[1]}, {}))
# Formerly static numbers (2026-11-08)
cm3 = lambda k: lambda d: d[k].replace(',', '{,}')
dl = lambda k, i: lambda d: d[k].split('; ')[i]
E.append(('sections/04.results.tex', r'\textbf{{Human pangenome:}} {n} alignments in {f} PAF files', {'n': lambda d: d['real_human_n_aln'], 'f': lambda d: d['real_human_n_files']}, {'n': '389,234,668', 'f': '466'}))
E.append(('sections/04.results.tex', r'\textbf{{Primate pangenome:}} {n} alignments in {f} PAF files', {'n': lambda d: d['real_primate_n_aln'], 'f': lambda d: d['real_primate_n_files']}, {'n': '566,038', 'f': '16'}))
for lab, tail, old in (('human', r'.' + '\n' + r'    \item \textbf{{Primate', ('76.7 Tbp', '197 Kbp', '30.1 Mbp', '98.3')), ('primate', r'.' + '\n' + r'\end{{itemize}}', ('683 Gbp', '1.21 Mbp', '170 Mbp', '91.2'))):
    E.append(('sections/04.results.tex', r'length: {t}; mean alignment \revtext{{block}} length: {m} (max: {x}); mean \revtext{{gap-compressed}} identity: {i}\%' + tail,
              {'t': dl(f'real_{lab}_len_total_mean_max', 0), 'm': dl(f'real_{lab}_len_total_mean_max', 1), 'x': dl(f'real_{lab}_len_total_mean_max', 2), 'i': lambda d, lab=lab: d[f'real_{lab}_identity_pct']},
              dict(zip('tmxi', old))))
E.append(('sections/04.results.tex', r'{f} PAF files (one per target haplotype\revtwo{{, $\sim${h} per file}}) from 25', {'f': lambda d: d['real_human_n_files'], 'h': cm3('real_human_alignments_per_file')}, {}))   # dataset description (user 2026-11-27)
E.append(('sections/04.results.tex', r'{f} PAF files (one per target haplotype\revtwo{{, $\sim${p} per file}}) from all-versus-all', {'f': lambda d: d['real_primate_n_files'], 'p': cm3('real_primate_alignments_per_file')}, {}))
bz = lambda i: lambda d: d['real_BGZIP_h'].replace(',', '').split()[i]
E.append(('sections/04.results.tex', r'BGZIP decompresses fastest, in {h}\,h (human) and {p}\,h (primate) at under {m}\,GiB',
          {'h': bz(0), 'p': bz(2), 'm': lambda d: f"{math.ceil(float(d['real_BGZIP_h'].split('max ')[1].split()[0])):d}"}, {'h': '0.14', 'p': '0.01', 'm': '1'}))
br = lambda k, i: lambda d: d[k].split(' & ')[i]
E.append(('sections/04.results.tex', r'BGZIP PAF (level 9) & {hs} & \revtext{{--}} & {hr}$\times$ & {ht} & {hm} & 0.00\% & {ps} & \revtext{{--}} & {pr}$\times$ & {pt} & {pm} & 0.00\%',
          {f'{d[0]}{c}': br(f'real_{d}_BGZIP_row', i) for d in ('human', 'primate') for i, c in enumerate('srtm')},
          {'hs': '296.51', 'hr': '0.315', 'ht': '0.14', 'hm': '0.08', 'ps': '22.01', 'pr': '0.279', 'pt': '0.01', 'pm': '0.04'}))
# Table S3, one block per length
s3 = lambda k, i: lambda d: d[k].split(' & ')[i].replace(',', '{,}')
for L, lab in ((100, '100 bp}} '), (1000, '1 Kbp}}  '), (10000, '10 Kbp}} '), (100000, '100 Kbp}}')):
    tpl = r'\multirow{{3}}{{*}}{{' + lab + ' & FL-TP & {F0} & {F1} & {F2} & {F3} & {F4} \\\\\n                         & EB-TP & {E0} & {E1} & {E2} & {E3} & {E4} \\\\\n                         & DB-TP & {D0} & {D1} & {D2} & {D3} & {D4} \\\\'
    E.append(('paper-supplementary.tex', tpl, {f'{m[0]}{i}': s3(f'S3_{L}_{m}', i) for m in ('FL', 'EB', 'DB') for i in range(5)}, {}))
E.append(('paper-supplementary.tex', r'\texttt{{1aln}} stores ${a}$--${b}\times$ more than TPA', {'a': lo('S7_sim_1aln_over_TPAidx_size'), 'b': hi('S7_sim_1aln_over_TPAidx_size')}, {'a': '1.17', 'b': '1.92'}))
E.append(('paper-supplementary.tex', r'again stores more, by ${a}$--${b}\times$', {'a': lo('S7_real_1aln_over_TPAidx_size'), 'b': hi('S7_real_1aln_over_TPAidx_size')}, {'a': '1.15', 'b': '1.29'}))
E.append(('paper-supplementary.tex', r'same tracepoint count (${h}$\,B human, ${p}$\,B primate)', {'h': lambda d: d['real_human_FL100_tp'].split()[0], 'p': lambda d: d['real_primate_FL100_tp'].split()[0]}, {'h': '764.4', 'p': '6.56'}))
E.append(('paper-supplementary.tex', r'\revtwo{{reduces storage to {r}\%}} for both formats', {'r': lambda d: d['S7_real_nd_over_diff_storage_pct']}, {}))
E.append(('paper-supplementary.tex', r'insertion-to-deletion base ratio (I/D) from {r}', {'r': lambda d: d['S8_iod_range']}, {'r': '1 to 56'}))
E.append(('paper-supplementary.tex', r'up to $\sim${x}$\times$ fewer tracepoints', {'x': lambda d: d['S3_FL_over_adaptive_max'].replace(',', '')}, {'x': '1000'}))
E.append(('paper-supplementary.tex', r'(HPRCv2, {h} alignments, 466 haplotypes).' + '\n' + r'    Bottom: primate pangenome (T2T ape genomes, {p} alignments,',
          {'h': lambda d: f'{int(d["real_human_n_aln"].replace(",", ""))/1e6:.0f}M', 'p': lambda d: f'{int(d["real_primate_n_aln"].replace(",", ""))/1e3:.0f}K'}, {'h': '389M', 'p': '566K'}))
E.append(('paper-supplementary.tex', r'\revtwo{{Zero scores (for {hz} human alignments and {pz}) are omitted.}}',
          {'hz': lambda d: d['S4_human_zero_scores'], 'pz': lambda d: d['S4_primate_zero_scores'] + ' primate alignment' + ('' if d['S4_primate_zero_scores'] == '1' else 's')},
          {'hz': '5,653', 'pz': '1 primate alignment'}))
# Supp Section 6: ES-2bit bench rerun (2d-delta-huffman)
es3 = lambda k, i: lambda d: d[k].split(', ')[i]
E.append(('paper-supplementary.tex', r'averaging \mbox{{{es}}} ns/edit, whereas DB-TP reconstruction cost grows with segment size, averaging \mbox{{{db}}} ns/edit',
          {'es': lambda d: d['S6_es2bit_dec_ns'], 'db': lambda d: d['S6_DB_dec_ns_100k']}, {}))
E.append(('paper-supplementary.tex', r'(up to {u} at $n{{=}}100$~bp and 0.1\% divergence)', {'u': lambda d: d['S6_es2bit_bits_100bp_0001']}, {}))
E.append(('paper-supplementary.tex', r'FL-TP averages {fl}~bits/edit, EB-TP {eb}~bits/edit, and DB-TP only {db}~bits/edit, roughly {r}$\times$ less than ES-2bit. Even after gzip, ES-2bit remains ${{\sim}}${g}$\times$ larger than DB-TP as stored. The raw CIGAR string, shown for reference, averages {c}~bits/edit',
          {'fl': es3('S6_100k_20_FL_EB_DB_bits', 0), 'eb': es3('S6_100k_20_FL_EB_DB_bits', 1), 'db': es3('S6_100k_20_FL_EB_DB_bits', 2),
           'r': lambda d: d['S6_100k_20_ES_over_DB'], 'g': lambda d: d['S6_100k_20_ESgz_over_DB'], 'c': lambda d: d['S6_cigar_bits']}, {}))
E.append(('paper-supplementary.tex', r'ES-2bit decodes fastest in most conditions',   # reworded (user): fastest in all
          {'n': lambda d: (lambda a, b: b if a == b else sys.exit(f'[apply] ES-2bit fastest in {a} of {b} only'))(*d['S6_es2bit_fastest'].split(' of '))}, {'n': '20'},
          r'ES-2bit decodes fastest \revtwo{{in all {n} conditions}}'))
# R2.1 Results text and Supplementary Figure S14 (edit clustering) caption (r21_results_insert.py, user 2026-11-26)
R21 = ('\\revtwo{{On the real pangenomes, an adaptive setting gives a smaller file in equal or less time for {rt} FL-TP and FL-TP nd settings. Unlike our simulations, real alignments have long indels and unevenly distributed edits. In the human and primate pangenomes, {ih}\\% and {ip}\\% of the edited bases lie in indels of at least 50~bp (under 0.01\\% in the simulations), and a 100~bp window has on average {mh} and {mp} edited bases, close to the simulations at 1\\% and 10\\% divergence ({m1} and {m10}), but with a standard deviation of {sh} and {sp} instead of {s1} and {s10}.{sg}')
R21_SLOTS = {'rt': lambda d: d['real_FL_dominated_time_total'], 'ih': lambda d: d['real_indel50_pooled_hum'], 'ip': lambda d: d['real_indel50_pooled_pri'], 'mh': part('real_win_mean_sd_hum', 0), 'sh': part('real_win_mean_sd_hum', 1), 'mp': part('real_win_mean_sd_pri', 0), 'sp': part('real_win_mean_sd_pri', 1), 'm1': part('sim_win_mean_sd_001', 0), 's1': part('sim_win_mean_sd_001', 1), 'm10': part('sim_win_mean_sd_010', 0), 's10': part('sim_win_mean_sd_010', 1),
             'sg': lambda d: '' if float(d['sim_indel50_share_max']) < 0.01 else sys.exit('[apply] sims have >= 0.01% of edit bases in indels >= 50 bp')}
def fl_edit_most(d):   # wording guard: under edit distance an adaptive setting beats FL in fewer than half of the 200 FL settings (10 and 100 Kbp)
    n = sum(int(x) for part_ in d['simE_FL_beaten_10k_100k'].split('; ') for x in part_.split(': ')[1].split(', '))
    if n >= 100: sys.exit(f"[apply] 'FL-TP is faster in most settings' under edit distance no longer holds: {d['simE_FL_beaten_10k_100k']}")
    return ''
def fl_low_high(d):   # wording guard: FL beaten in <= 2 of 20 at 0.1-1%, >= 11 of 20 at 10-20%, at 10 and 100 Kbp
    for part_ in d['simG_FL_beaten_10k_100k'].split('; '):
        v = [int(x) for x in part_.split(': ')[1].split(', ')]
        if max(v[0], v[1]) > 2 or min(v[3], v[4]) < 11: sys.exit(f"[apply] FL vs adaptive low/high divergence wording no longer holds: {d['simG_FL_beaten_10k_100k']}")
    return ''
E.append(('sections/04.results.tex', '\\revtwo{{On 10-100~Kbp alignments with an equal or smaller file, FL-TP mostly reconstructs faster at low divergence (0.1-1\\%), and the adaptive methods at high divergence (10-20\\%) (Figure~\\ref{{fig:tradeoff}}), whereas under edit distance, where each edit adds less to the segment score, FL-TP is faster in most settings (Supplementary Figure~S5).{g}{h}}}', {'g': fl_low_high, 'h': fl_edit_most}, {}))
E.append(('sections/04.results.tex', R21, R21_SLOTS, {}))

txt = {}
ONLY = re.compile(sys.argv[4]) if len(sys.argv) > 4 else None
for f, tpl, slots, fixed, *nw in E:
    if ONLY and not ONLY.search(tpl): continue
    if f not in txt: txt[f] = open(f'{P}/{f}').read()
    old = {k: fixed[k] if k in fixed else g(O) for k, g in slots.items()}   # fixed slots skip old data
    new = {k: rv(old[k], g(N)) if (k in fixed or g(N) != g(O)) else old[k] for k, g in slots.items()}
    so, sn = tpl.format(**old), (nw[0] if nw else tpl).format(**new)
    n = txt[f].count(so)
    if n != 1: sys.exit(f'[apply] {f}: expected 1 match, got {n}: {so[:120]}')
    txt[f] = txt[f].replace(so, sn)
    print(f'[apply] {f}: {"changed" if so != sn else "same   "} {so[:70]} -> {sn[:90] if so != sn else ""}', file=sys.stderr)
for f, t in txt.items(): open(f'{P}/{f}', 'w').write(t)
