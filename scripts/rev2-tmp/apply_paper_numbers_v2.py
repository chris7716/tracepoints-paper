#!/usr/bin/env python3
"""Put new data-derived numbers into a tex that already carries earlier revision numbers.

Same templates as apply_paper_numbers.py. Old values come from <old numbers.tsv> (the numbers of the
data the tex was written from; for slots with a fixed value, that value is tried too). Each old value
matches with or without a \\revtwo{} wrapper. A changed value is written as \\revtwo{new}; an unchanged
value keeps its markup. Templates not found are reported, not fatal.
Usage: apply_paper_numbers_v2.py <old numbers.tsv> <new numbers.tsv> <paper dir> <report.tsv>
"""
import re, string, sys
O_FILE, N_FILE, P, REP = sys.argv[1:5]
src = open(__file__.replace('apply_paper_numbers_v2.py', 'apply_paper_numbers.py')).read()
src = src[:src.index('\ntxt = {}')]                                   # template definitions only
sys.argv = [sys.argv[0], O_FILE, N_FILE, P]
g = {}; exec(compile(src, 'apply_paper_numbers.py', 'exec'), g)
E, O, N = g['E'], g['O'], g['N']
for D in (O, N):   # v7 sims: FL total tracepoints at 100 Kbp is 10,000,000-10,000,002; the text says ~10M
    if '-' in D.get('sim_100k_FL_total_tp', ''): D['sim_100k_FL_total_tp'] = D['sim_100k_FL_total_tp'].split('-')[0]
def val(get, D):
    try: return get(D)
    except SystemExit as e: return f'<{e}>'
def rx(tpl, vals):
    """Template with known values; each value may sit inside \\revtwo{}. Literal text via string.Formatter
    (handles {{ }} escapes). Also returns, per field, whether the template itself wraps it in \\revtwo{}."""
    parts, names, inside, buf = [], [], [], ''
    for lit, k, _, _ in string.Formatter().parse(tpl):
        parts.append(re.escape(lit)); buf += lit
        if k is None: continue
        i = len(names); names.append(k); inside.append(buf.endswith('\\revtwo{')); buf = ''
        parts.append(rf'(?P<w{i}>\\revtwo\{{)?{re.escape(vals[k])}(?(w{i})\}})')
    return re.compile(''.join(parts)), names, inside
txt, rows = {}, []
for f, tpl, slots, fixed, *nw in E:
    if f not in txt: txt[f] = open(f'{P}/{f}').read()
    hit = None
    for olds in ({k: val(s, O) for k, s in slots.items()}, {k: fixed.get(k, val(s, O)) for k, s in slots.items()}):
        for t in [tpl] + nw:
            r, names, ins = rx(t, olds); ms = list(r.finditer(txt[f]))
            if len(ms) == 1: hit = (t, ms[0], names, olds, ins); break
            if len(ms) > 1: rows.append((f, 'AMBIGUOUS', tpl[:100], '')); hit = 'amb'; break
        if hit: break
    if hit == 'amb': continue
    if not hit: rows.append((f, 'NOT FOUND', tpl[:100], '')); continue
    t, m, names, olds, ins = hit
    new, changed = {}, []
    for i, k in enumerate(names):
        nv, wrapped = val(slots[k], N), m.group(f'w{i}') is not None
        if nv != olds[k]: changed.append(f'{k}: {olds[k]} -> {nv}')
        inside = ins[i]   # template already wraps this slot
        new[k] = r'\revtwo{' + nv + '}' if (wrapped or nv != olds[k]) and not t.startswith('\\revtwo') and not inside else nv
    txt[f] = txt[f][:m.start()] + (nw[0] if nw else t).format(**new) + txt[f][m.end():]
    rows.append((f, 'CHANGED' if changed else 'same', tpl[:100], '; '.join(changed)))
for f, t in txt.items(): open(f'{P}/{f}', 'w').write(t)
open(REP, 'w').write(''.join('\t'.join(r) + '\n' for r in rows))
c = {s: sum(1 for r in rows if r[1] == s) for s in ('CHANGED', 'same', 'NOT FOUND', 'AMBIGUOUS')}
print(f'[apply2] templates {len(E)}: {c}', file=sys.stderr)
