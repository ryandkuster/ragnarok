#!/usr/bin/env python3

"""
Drop redundant TransDecoder 'internal' ORFs:
    - If a transcript has >1 internal ORF on the same strand, keep the
      longest and remove the rest.

Usage:
    python3 orf_clash.py in.gff3 out.gff3 > removed.tsv
"""

import re, sys
from collections import defaultdict

# def get(attrs, key):
#     m = re.search(rf'(?:^|;){key}=([^;]+)', attrs)
#     return m.group(1) if m else None
# 
# def owner(r):  # the ORF (mRNA) ID each line belongs to
#     if r[2] == 'gene': return r[8].split('~~')[-1].split(';')[0]
#     if r[2] == 'mRNA': return get(r[8], 'ID')
#     return get(r[8], 'Parent')
# 
# src, dst = sys.argv[1:3]
# rows = [l.rstrip('\n').split('\t') for l in open(src)]
# 
# groups, cds_len = defaultdict(list), defaultdict(int)
# for r in rows:
#     if len(r) < 9: continue
#     if r[2] == 'mRNA' and 'ORF type:internal' in r[8]:
#         groups[(r[0], r[6])].append(get(r[8], 'ID'))
#     elif r[2] == 'CDS':
#         cds_len[get(r[8], 'Parent')] += int(r[4]) - int(r[3]) + 1
# 
# drop = {}  # ORF ID -> transcript
# for (tx, _), orfs in groups.items():
#     if len(orfs) > 1:
#         keep = max(orfs, key=lambda o: cds_len[o])  # ties: first listed wins
#         drop.update({o: tx for o in orfs if o != keep})
# 
# with open(dst, 'w') as out:
#     for r in rows:
#         if len(r) >= 9 and owner(r) in drop: continue
#         out.write('\t'.join(r) + '\n')
# 
# txs = sorted(set(drop.values()))
# for tx in txs:
#     print(tx, ','.join(sorted(o for o, t in drop.items() if t == tx)), sep='\t')
# print(f'Removed {len(drop)} ORFs from {len(txs)} transcripts', file=sys.stderr)


SLACK = 2  # bp from either transcript end still counted as "reaching" it

def get(attrs, key):
    m = re.search(rf'(?:^|;){key}=([^;]+)', attrs)
    return m.group(1) if m else None

def owner(r):  # the ORF (mRNA) ID each line belongs to
    if r[2] == 'gene': return r[8].split('~~')[-1].split(';')[0]
    if r[2] == 'mRNA': return get(r[8], 'ID')
    return get(r[8], 'Parent')

src, dst = sys.argv[1:3]
rows = [l.rstrip('\n').split('\t') for l in open(src)]

orf = {}  # ORF ID -> [transcript, strand, transcript length, cds start, cds end]
for r in rows:
    if len(r) < 9: continue
    if r[2] == 'mRNA':  # mRNA spans the whole transcript, so its end = length
        orf[get(r[8], 'ID')] = [r[0], r[6], int(r[4]), None, None]
    elif r[2] == 'CDS':
        o = orf[get(r[8], 'Parent')]
        o[3] = int(r[3]) if o[3] is None else min(o[3], int(r[3]))
        o[4] = int(r[4]) if o[4] is None else max(o[4], int(r[4]))

groups = defaultdict(list)
for oid, (tx, strand, L, s, e) in orf.items():
    if s is not None and s <= 1 + SLACK and e >= L - SLACK:
        groups[(tx, strand)].append(oid)

drop = {}  # ORF ID -> transcript
for (tx, _), oids in groups.items():
    if len(oids) > 1:
        keep = max(oids, key=lambda o: orf[o][4] - orf[o][3])  # ties: first listed wins
        drop.update({o: tx for o in oids if o != keep})

with open(dst, 'w') as out:
    for r in rows:
        if len(r) >= 9 and owner(r) in drop: continue
        out.write('\t'.join(r) + '\n')

txs = sorted(set(drop.values()))
for tx in txs:
    print(tx, ','.join(sorted(o for o, t in drop.items() if t == tx)), sep='\t')
print(f'Removed {len(drop)} ORFs from {len(txs)} transcripts', file=sys.stderr)

