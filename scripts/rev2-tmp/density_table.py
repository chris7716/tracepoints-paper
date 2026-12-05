#!/usr/bin/env python3
# Edit density of every simulated set and of every real PAF file, from the CIGARs (user 2026-11-28: to see which simulated error rate each
# real file corresponds to). Per input and span class (all, < 100 Kbp, 100 Kbp - 1 Mbp, >= 1 Mbp): alignments, query bases, mismatch bases,
# inserted bases, deleted bases, indel events, bases in indels >= 10 and >= 50 bp. Edit bases per query kb = 1000 (X + I + D) / (M + X + I);
# events per query kb = 1000 (X + indel events) / (M + X + I); score = dual affine-gap score 5,8,2,24,1 of the alignment (mismatch 5, gap of length L min(8 + 2 L, 24 + L)). Usage: density_table.py <name=paf[.gz]> ... > density.tsv
import gzip, re, sys, collections
print('input\tclass\talignments\tquery_bases\tmismatch\tins\tdel\tindel_events\tindel_ge10\tindel_ge50\tscore')
for spec in sys.argv[1:]:
    name, p = spec.split('=', 1); A = collections.defaultdict(lambda: [0] * 9)
    for line in (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)):
        r = line.rstrip('\n').split('\t'); c = [f[5:] for f in r[12:] if f.startswith('cg:Z:')]
        if not c: continue
        span = int(r[3]) - int(r[2]); x = i = d = ev = g10 = g50 = m = sc = 0
        for k, o in re.findall(r'(\d+)([=XIDM])', c[0]):
            k = int(k)
            if o in '=M': m += k
            elif o == 'X': x += k; ev += k; sc += 5 * k
            else:
                ev += 1; sc += min(8 + 2 * k, 24 + k)
                if o == 'I': i += k
                else: d += k
                if k >= 10: g10 += k
                if k >= 50: g50 += k
        cl = 'lt100k' if span < 100000 else ('100k-1M' if span < 1000000 else 'ge1M')
        for key in ('all', cl):
            a = A[key]; a[0] += 1; a[1] += m + x + i; a[2] += x; a[3] += i; a[4] += d; a[5] += ev - x; a[6] += g10; a[7] += g50; a[8] += sc
    for cl in ('all', 'lt100k', '100k-1M', 'ge1M'):
        if cl in A: print('\t'.join(map(str, [name, cl] + A[cl])))
    print(f'[density] {name}: {A["all"][0]} alignments', file=sys.stderr)
