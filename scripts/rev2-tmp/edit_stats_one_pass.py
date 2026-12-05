#!/usr/bin/env python3
# One pass over the cg:Z: CIGARs of one PAF: the rows of density_table.py (per span class: alignments, query bases, mismatch, inserted and
# deleted bases, indel events, bases in indels >= 10 and >= 50 bp, dual affine-gap score 5,8,2,24,1) and the rows of indel_window_stats.py
# (indel lengths and edit bases / events per 100 bp query window). Usage: edit_stats_one_pass.py <name=paf[.gz]> <density out> <window out>
import collections, gzip, re, sys
name, p = sys.argv[1].split('=', 1); A = collections.defaultdict(lambda: [0] * 9)
L = collections.Counter(); WB = collections.Counter(); WE = collections.Counter(); n = 0
for line in (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)):
    r = line.rstrip('\n').split('\t'); c = [f[5:] for f in r[12:] if f.startswith('cg:Z:')]
    if not c: continue
    n += 1; span = int(r[3]) - int(r[2]); x = i = d = ev = g10 = g50 = m = sc = 0; q = 0; b = e = 0
    for k, o in re.findall(r'(\d+)([=XIDM])', c[0]):
        k = int(k)
        if o in 'ID':
            ev += 1; sc += min(8 + 2 * k, 24 + k); L[k] += 1
            if k >= 10: g10 += k
            if k >= 50: g50 += k
            if o == 'I': i += k
            else: d += k; b += k; e += 1; continue
        elif o == 'X': x += k; sc += 5 * k
        else: m += k
        first = True
        while k > 0:
            s = min(k, 100 - q % 100)
            if o == 'X': b += s; e += s
            elif o == 'I': b += s; e += first
            first = False; q += s; k -= s
            if q % 100 == 0: WB[b] += 1; WE[e] += 1; b = e = 0
    cl = 'lt100k' if span < 100000 else ('100k-1M' if span < 1000000 else 'ge1M')
    for key in ('all', cl):
        a = A[key]; a[0] += 1; a[1] += m + x + i; a[2] += x; a[3] += i; a[4] += d; a[5] += ev; a[6] += g10; a[7] += g50; a[8] += sc
with open(sys.argv[2], 'w') as f:
    f.write('input\tclass\talignments\tquery_bases\tmismatch\tins\tdel\tindel_events\tindel_ge10\tindel_ge50\tscore\n')
    for cl in ('all', 'lt100k', '100k-1M', 'ge1M'):
        if cl in A: f.write('\t'.join(map(str, [name, cl] + A[cl])) + '\n')
with open(sys.argv[3], 'w') as f:
    for kind, C in (('len', L), ('win_bases', WB), ('win_events', WE)):
        for v in sorted(C): f.write(f'{name}\t{kind}\t{v}\t{C[v]}\n')
print(f'[edit_stats] {name}: {n} alignments, {sum(L.values())} indels, {sum(WB.values())} windows', file=sys.stderr)
