"""Referee BS: in BS1a / BS1b, which end classes are reached ONLY from the start groups that BS2a did not run
(mixed, uneq, mixed0, mirror = indices 59-102)?"""
import json, pathlib
from collections import defaultdict
import numpy as np
W = pathlib.Path(__file__).resolve().parent.parent
for tag in ('BS1a', 'BS1b', 'BS2a'):
    rows = {}
    for p in sorted((W / 'out').glob(f'{tag}_order_part*.jsonl')):
        for line in p.read_text(encoding='utf-8').splitlines():
            if line.strip():
                d = json.loads(line); rows[d['i']] = d
    grp = np.load(W / 'out' / f'{tag}_order_in.npz')['groups']
    cls = defaultdict(set)
    for i, d in rows.items():
        key = 'D5/mirror' if d['isD5'] else f'{d["value"]:.4e}'
        cls[key].add(str(grp[i]))
    missing = {'mixed', 'uneq', 'mixed0', 'mirror'}
    print(f'== {tag}')
    for k in sorted(cls, key=lambda s: -1 if s == 'D5/mirror' else float(s)):
        only = cls[k] <= missing
        print(f'   {k:10s} from groups {sorted(cls[k])}{"   <-- ONLY from 59-102" if only else ""}')
