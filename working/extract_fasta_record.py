#!/usr/bin/env python3
"""Extract exactly one FASTA record into a diagnostic working copy."""
import sys

src, wanted, dst = sys.argv[1:4]
header = None
parts = []
records = []
with open(src) as handle:
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if header is not None:
                records.append((header, ''.join(parts)))
            header = line[1:]
            parts = []
        else:
            parts.append(line)
if header is not None:
    records.append((header, ''.join(parts)))
occurrence = None
if wanted.endswith('#1') or wanted.endswith('#2'):
    occurrence = int(wanted[-1])
    wanted = wanted[:-2]
matches = [(h, s) for h, s in records if h == wanted or h.split()[0] == wanted]
if len(matches) > 1 and occurrence == 1:
    matches = matches[:1]
elif len(matches) > 1 and occurrence == 2:
    matches = matches[1:2]
if len(matches) != 1:
    raise SystemExit('Expected exactly one matching record; found %d' % len(matches))
with open(dst, 'w') as out:
    out.write('>%s\n' % matches[0][0])
    seq = matches[0][1]
    for i in range(0, len(seq), 70):
        out.write(seq[i:i+70] + '\n')
print('%s\t%d' % (matches[0][0], len(matches[0][1])))
