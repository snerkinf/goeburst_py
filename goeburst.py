#!/usr/bin/env python3
import sys
from collections import defaultdict

def parse_alleles(field):
    toks = field.split()
    out = []
    for t in toks:
        a = t[t.index('(') + 1:t.index(')')]
        out.append(a)
    return tuple(out)

def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))

def main(path, exclude=None):
    isolates = []          # (name, ST_label)
    prof_to_st = {}        # profile -> ST label (first seen)
    prof_freq = defaultdict(int)
    profile_label_mismatch = 0
    nloci = None           # expected number of loci (auto-detect)
    bad_loci = 0           # isolates whose profile has wrong number of loci

    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            cols = line.split('\t')
            if len(cols) < 4:
                continue
            name, _, st_label = cols[0], cols[1], cols[2]
            if exclude is not None and name in exclude:
                continue

            prof = parse_alleles(' '.join(cols[3:]))
            if nloci is None:
                nloci = len(prof)
            if len(prof) != nloci:
                bad_loci += 1
                continue
            if prof in prof_to_st:
                if prof_to_st[prof] != st_label:
                    profile_label_mismatch += 1
            else:
                prof_to_st[prof] = st_label
            prof_freq[prof] += 1
            isolates.append((name, prof))

    sts = list(prof_to_st)              # unique profiles (= STs)
    n = len(sts)
    idx = {p: i for i, p in enumerate(sts)}

    lv = [[0, 0, 0] for _ in range(n)]  # [SLV, DLV, TLV] per ST
    parent = list(range(n))
    rank = [0] * n

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        if rank[ra] > rank[rb]:
            parent[rb] = ra
        elif rank[ra] < rank[rb]:
            parent[ra] = rb
        else:
            parent[rb] = ra
            rank[ra] += 1

    for i in range(n):
        for j in range(i + 1, n):
            d = hamming(sts[i], sts[j])
            if d == 1:
                lv[i][0] += 1
                lv[j][0] += 1
                union(i, j)
            elif d == 2:
                lv[i][1] += 1
                lv[j][1] += 1
            elif d == 3:
                lv[i][2] += 1
                lv[j][2] += 1

    cc_members = defaultdict(list)
    for i in range(n):
        cc_members[find(i)].append(i)

    founder = {}   # root -> founder index (None for singleton)
    for root, members in cc_members.items():
        if len(members) == 1:
            founder[root] = None
        else:
            founder[root] = max(members, key=lambda i: tuple(lv[i]))

    cc_root_id = {}
    _ccnum = 0
    for root, members in sorted(cc_members.items(),
                                key=lambda kv: -len(kv[1])):
        if founder[root] is not None:
            fst = prof_to_st[sts[founder[root]]]
            _ccnum += 1
            cc_root_id[root] = ('CC' + fst) if fst != '-' else ('CCnovel' + str(_ccnum))
        else:
            cc_root_id[root] = 'singleton'

    out_path = path + '.cc.tsv'
    with open(out_path, 'w') as out:
        out.write('name\tST\tCC\tfounder\n')
        for name, prof in isolates:
            i = idx[prof]
            root = find(i)
            st_label = prof_to_st[prof]
            cc = cc_root_id[root]
            f = founder[root]
            is_founder = 'yes' if (f is not None and i == f) else ('-' if f is None else 'no')
            out.write(f'{name}\t{st_label}\t{cc}\t{is_founder}\n')

    n_cc = sum(1 for r in cc_members if founder[r] is not None)
    n_singleton = sum(1 for r in cc_members if founder[r] is None)
    print(f'# file          = {path}')
    print(f'# isolates      = {len(isolates)}')
    print(f'# unique STs    = {n}')
    print(f'# CCs           = {n_cc}')
    print(f'# singleton STs = {n_singleton}')
    if bad_loci:
        print(f'# WARNING: {bad_loci} isolate(s) with wrong locus count (expected {nloci}) were SKIPPED')
    if profile_label_mismatch:
        print(f'# WARNING: {profile_label_mismatch} isolate(s) with ST label / profile mismatch')
    print()
    print('CC summary (sorted by size):')
    print('CC\tfounder_ST\tST_count\tisolates\tmembers')
    for root, members in sorted(cc_members.items(), key=lambda kv: -len(kv[1])):
        if founder[root] is None:
            continue
        f = founder[root]
        st_labels = sorted(prof_to_st[sts[i]] for i in members)
        isol = sum(prof_freq[sts[i]] for i in members)
        members_str = ','.join(st_labels) if len(st_labels) <= 40 else \
            ','.join(st_labels[:40]) + f'...(+{len(st_labels)-40})'
        print(f'{cc_root_id[root]}\t{prof_to_st[sts[f]]}\t{len(members)}\t{isol}\t{members_str}')

    return out_path

if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    exclude = None
    args = sys.argv[1:]
    if '--exclude' in args:
        i = args.index('--exclude')
        excl_path = args[i + 1]
        with open(excl_path) as fh:
            exclude = {line.rstrip('\n').split('\t')[0] for line in fh if line.strip()}
        del args[i:i + 2]
    if len(args) != 1:
        sys.exit(__doc__)
    main(args[0], exclude)
