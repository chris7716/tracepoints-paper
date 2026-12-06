#!/usr/bin/env python3
# Gather the r2fix-0269d8f checkpoint rows (*.result.tsv of tux06-09, dumped to <dir>/<node>.tsv) into
# data/real-data/<ds>.benchmark.results.r2fix-0269d8f.tsv (new files; header and key set of the old tables),
# and report differences against the adaptive-nolow tables. Writes only with --write, only when every dataset is
# complete (same keys and row count as the old table, no duplicated key), and never over an existing file.
# Usage: gather_0269d8f.py --dir <dump dir> [--write]
import argparse, os, sys, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument('--dir', required=True); ap.add_argument('--write', action='store_true'); a = ap.parse_args()
R = 'data/real-data'; k = ['dataset', 'paf_file', 'cm', 'mc', 'distance']; ok = True; out = {}
head = open(f'{R}/hprcv2-25k.benchmark.results.tsv').readline().rstrip('\n').split('\t')
rows = []
for n in ['tux06', 'tux07', 'tux08', 'tux09']:
    d = pd.read_csv(f'{a.dir}/{n}.tsv', sep='\t', header=None, names=head, dtype=str, keep_default_na=False)
    if d.shape[1] != 23: print(f'ERROR {n}: {d.shape[1]} columns'); sys.exit(1)
    rows.append(d.assign(_node=n)); print(f'{n}: {len(d)} rows')
allr = pd.concat(rows)
for ds in ['hprcv2-25k', 't2t-ape-pangenome']:
    old = pd.read_csv(f'{R}/{ds}.benchmark.results.tsv', sep='\t', dtype=str, keep_default_na=False)
    ada = pd.read_csv(f'/home/guarracino/Desktop/Dropbox-ASU/Guarracino/tracepoints/data-archive-20261126/data/real-data/{ds}.benchmark.results.adaptive-nolow-wfa2-add8f26.tsv', sep='\t', dtype=str, keep_default_na=False)
    new = allr[allr.dataset == ds]
    dup = new[new.duplicated(k, keep=False)]
    if len(dup): print(f'ERROR {ds}: {len(dup)} rows with a duplicated key, nodes {dup._node.value_counts().to_dict()}'); ok = False
    ko, kn = set(map(tuple, old[k].values)), set(map(tuple, new[k].values))
    miss, extra = ko - kn, kn - ko
    print(f'{ds}: new {len(new)} rows, old {len(old)} rows; missing {len(miss)} keys, extra {len(extra)} keys')
    if miss: print(f'  missing targets: {sorted({m[1] for m in miss})[:20]}'); ok = False
    if extra: print(f'  extra keys: {sorted(extra)[:10]}'); ok = False
    m = new.merge(ada, on=k, suffixes=('', '_a'))
    for c in ['size_cigar_bytes', 'size_tp_bytes', 'num_tracepoints', 'size_tpa_bytes', 'num_output_alignments', 'score_identical', 'score_improved', 'score_degraded', 'num_input_alignments']:
        if c in head:
            x = m[c] != m[c + '_a']; print(f'  vs adaptive-nolow {c}: {int(x.sum())} of {len(m)} rows differ' + (f" (by cm {m[x].groupby('cm').size().to_dict()})" if x.sum() else ''))
    for c in ['decode_runtime_sec', 'decode_memory_kb']:
        v = pd.to_numeric(m[c], errors='coerce') / pd.to_numeric(m[c + '_a'], errors='coerce')
        print(f'  {c} new/adaptive-nolow: median {v.median():.3f}, min {v.min():.3f}, max {v.max():.3f}, NA {int(v.isna().sum())}')
    out[ds] = new.drop(columns='_node')
if not a.write: print('dry run, nothing written' + ('' if ok else ' (incomplete)')); sys.exit(0 if ok else 1)
if not ok: print('ERROR not complete, nothing written'); sys.exit(1)
for ds, d in out.items():
    f = f'{R}/{ds}.benchmark.results.r2fix-0269d8f.tsv'
    if os.path.exists(f): print(f'ERROR {f} exists'); sys.exit(1)
    lines = sorted('\t'.join(r) for r in d[head].values.tolist())
    open(f, 'w').write('\t'.join(head) + '\n' + ''.join(l + '\n' for l in lines))
    print(f'wrote {f}: {len(lines)} rows')
