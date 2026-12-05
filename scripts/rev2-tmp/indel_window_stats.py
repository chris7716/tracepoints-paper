#!/usr/bin/env python3
# Indel lengths and edits per 100 bp window, simulations vs real pangenomes (Santiago 2026-11-30: quantify that simulations have no
# long indels and that real edits are uneven along the alignment). From the cg:Z: CIGAR of every alignment of one PAF:
#   len  : exact count of indel runs by length (I and D together);
#   win  : exact count of 100 bp query windows (consecutive windows of 100 query bases from the alignment start, the last partial window
#          dropped) by edit bases in the window (mismatch + inserted + deleted bases; a deletion counts in the window of the query base
#          before it) and by events (mismatch bases + indel runs).
# Output rows: input, kind (len | win_bases | win_events), value, count. Usage: indel_window_stats.py <name=paf[.gz]> > out.tsv
import collections, gzip, re, sys
name, p = sys.argv[1].split('=', 1); L = collections.Counter(); WB = collections.Counter(); WE = collections.Counter(); n = 0
for line in (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)):
    c = [f[5:] for f in line.rstrip('\n').split('\t')[12:] if f.startswith('cg:Z:')]
    if not c: continue
    n += 1; q = 0; b = e = 0
    for k, o in re.findall(r'(\d+)([=XIDM])', c[0]):
        k = int(k)
        if o == 'D': L[k] += 1; b += k; e += 1; continue
        if o == 'I': L[k] += 1
        first = True
        while k > 0:
            s = min(k, 100 - q % 100)
            if o == 'X': b += s; e += s
            elif o == 'I': b += s; e += first
            first = False; q += s; k -= s
            if q % 100 == 0: WB[b] += 1; WE[e] += 1; b = e = 0
for kind, C in (('len', L), ('win_bases', WB), ('win_events', WE)):
    for v in sorted(C): print(f'{name}\t{kind}\t{v}\t{C[v]}')
print(f'[indel_window_stats] {name}: {n} alignments, {sum(L.values())} indels, {sum(WB.values())} windows', file=sys.stderr)
