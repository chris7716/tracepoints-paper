#!/usr/bin/env python3
# Table 2 rows from the final benchmark tables.
# Unchanged cells keep the markup of <tex>.
# Usage: table2_rev2.py <human tsv> <primate tsv> <tex> [supp tex]  (prints the whole tex)
# With [supp tex]: rewrites the Table S4 rows (every setting) in place.
import re, sys, collections as C
HUM, PRI, TEX = sys.argv[1:4]
SUPP = sys.argv[4] if len(sys.argv) > 4 else None
PAF = (940.11, 78.92)
G = 1024**3
M = (('fastga', 'FL-TP', 'l'), ('fastga-no-diff', 'FL-TP nd', 'l'), ('edit-distance', 'EB-TP', r'\delta'), ('diagonal-distance', 'DB-TP', 'b'))
num = lambda s: 0 if s in ('', 'NA') else float(s)
def load(f):
    A = C.defaultdict(lambda: dict(n=0, tpa=0, tp=0, t=0.0, mem=0.0, imp=0, inp=0, deg=0, out=0))
    for i, l in enumerate(open(f)):
        x = l.rstrip('\n').split('\t')
        if i == 0 or x[22] != 'gap-affine2p': continue
        a = A[(x[2], int(x[3]))]
        a['n'] += 1; a['tpa'] += int(x[8]); a['tp'] += int(x[7]); a['t'] += num(x[13]) + num(x[15])
        a['mem'] = max(a['mem'], num(x[14]), num(x[16])); a['imp'] += num(x[19]); a['deg'] += num(x[20]); a['inp'] += num(x[21]); a['out'] += num(x[17])
    return A
def cnt(n):
    if n >= 1e9: return f"{n/1e9:.1f}\\,B" if n >= 1e11 else f"{n/1e9:.2f}\\,B"
    return f"{n/1e6:.1f}\\,M"
def cells(a, paf, fl):
    return [f"{a['tpa']/G:.2f}", cnt(a['tp']), f"{a['tpa']/G/paf:.3f}$\\times$", f"{a['t']/3600:.2f}", f"{a['mem']/2**20:.2f}", '--' if fl else f"{100*a['imp']/a['inp']:.2f}\\%"]
def plain(c):
    c = c.strip()
    m = re.fullmatch(r'\\rev(?:text|two)\{(.*)\}', c)
    return m.group(1) if m else c
H, P = load(HUM), load(PRI)
print('files per key:', sorted({a['n'] for a in H.values()}), sorted({a['n'] for a in P.values()}), file=sys.stderr)
OLD = {}
for l in open(TEX):
    if l.count(' & ') == 12:
        c = l.rstrip().removesuffix(r'\\').rstrip().split(' & ')
        OLD[plain(c[0])] = c
def row(name, sym, cm, mc):
    k = (cm, mc); fl = cm.startswith('fastga'); lab = f"{name} (${sym}$={mc})"
    c = cells(H[k], PAF[0], fl) + cells(P[k], PAF[1], fl); o = OLD.get(lab)
    r = [o[0] if o else rf"\revtwo{{{lab}}}"]
    for i, v in enumerate(c):
        r.append(o[i+1].strip() if o and plain(o[i+1]) == v else rf"\revtwo{{{v}}}")
    return ' & '.join(r) + r' \\'
# Rewrite the tracepoint rows already in <tex>, in place
CM = {name: (cm, sym) for cm, name, sym in M}
n = 0
for line in open(TEX):
    c = line.rstrip('\n').removesuffix(r'\\').rstrip().split(' & ')
    m = re.fullmatch(r'(FL-TP nd|FL-TP|EB-TP|DB-TP) \(\$(?:l|\\delta|b)\$=(\d+)\)', plain(c[0])) if len(c) == 13 else None
    if m:
        cm, sym = CM[m.group(1)]; line = row(m.group(1), sym, cm, int(m.group(2))) + '\n'; n += 1
    sys.stdout.write(line)
print(f'[table2] rewrote {n} rows', file=sys.stderr)
# Table S4: references + every setting, no markup
if SUPP:
    BASE = ('Uncompressed PAF', r'\quad $\hookrightarrow$ Plain CIGAR', 'BGZIP PAF (level 9)')
    rows = []
    for l in open(TEX):
        c = l.rstrip().removesuffix(r'\\').rstrip().split(' & ')
        if len(c) == 13 and plain(c[0]) in BASE: rows.append(' & '.join(plain(x) for x in c) + r' \\')
    if len(rows) != 3: sys.exit(f'[table2] S4: found {len(rows)} reference rows, expected 3')
    for cm, name, sym in M:
        ks = sorted(mc for (c, mc) in H if c == cm)
        if sorted(mc for (c, mc) in P if c == cm) != ks: sys.exit(f'[table2] S4: {cm} settings differ between pangenomes')
        rows.append(r'\midrule[\lightrulewidth]')
        rows += [f"{name} (${sym}$={mc}) & " + ' & '.join(cells(H[(cm, mc)], PAF[0], cm.startswith('fastga')) + cells(P[(cm, mc)], PAF[1], cm.startswith('fastga'))) + r' \\' for mc in ks]
    t = open(SUPP).read(); a = t.index('% S4 rows begin\n') + len('% S4 rows begin\n'); b = t.index('% S4 rows end')
    open(SUPP, 'w').write(t[:a] + '\n'.join(rows) + '\n' + t[b:])
    print(f'[table2] S4: {len(rows) - 4} rows ({len(rows) - 7} settings) into {SUPP}', file=sys.stderr)
