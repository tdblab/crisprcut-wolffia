#!/usr/bin/env python3
"""Independent check: every published guide and primer must match the genome."""
import json, os, random, sys

SITE, WORK = sys.argv[1], sys.argv[2]
COMP = bytes.maketrans(b"ACGTN", b"TGCAN")
rc = lambda b: b.translate(COMP)[::-1]

def load_fa(p):
    seqs, name, parts = {}, None, []
    for line in open(p, "rb"):
        if line[:1] == b">":
            if name: seqs[name] = b"".join(parts).upper()
            name = line[1:].split()[0].decode(); parts = []
        else: parts.append(line.strip())
    if name: seqs[name] = b"".join(parts).upper()
    return seqs

G = load_fa(os.path.join(WORK, "genome.fa"))
meta = json.load(open(os.path.join(SITE, "data", "meta.json")))

def fnv(s):
    h = 0x811C9DC5
    for c in s:
        h ^= ord(c); h = (h * 0x01000193) & 0xFFFFFFFF
    return h

import re
def gpath(gid):
    if meta.get("genepath") != "hash": return f"{gid[:6]}/{gid}"
    h = fnv(gid)
    return f"{h & 255}/{re.sub(r'[^A-Za-z0-9._-]','_',gid)}~{(h >> 16) & 0xFFFF:04x}"

def readjs(p):
    raw = open(p).read()
    return json.loads(raw[raw.index(",") + 1:raw.rindex(");")])

idx = readjs(os.path.join(SITE, "data", "search.js"))["g"]
random.seed(7)
sample = random.sample(idx, min(4000, len(idx)))
bad_g = bad_p = bad_amp = ng = npm = 0
for row in sample:
    gid, chrom = row[0], row[5]
    gd = readjs(os.path.join(SITE, "data", "genes", gpath(gid) + ".js"))
    seq = G[chrom]
    for gu in gd["guides"]:
        ng += 1
        s, e = gu["ps"], gu["ps"] + 19
        obs = seq[s - 1:e]
        want = gu["sp"].encode()
        if gu["st"] == "-": obs = rc(obs)
        if obs != want: bad_g += 1
        pam = seq[e:e + 3] if gu["st"] == "+" else rc(seq[s - 4:s - 1])
        if pam.decode() != gu["pam"]: npm += 1
        am = gu.get("am")
        if am:
            npm_l, npm_r = am["l"].encode(), am["r"].encode()
            a0, a1 = am["s"], am["e"]
            if seq[a0 - 1:a0 - 1 + len(npm_l)] != npm_l: bad_p += 1
            if rc(seq[a1 - len(npm_r):a1]) != npm_r: bad_p += 1
            if am.get("seq") and am["seq"].encode() != seq[a0 - 1:a1]: bad_amp += 1
print(f"genes {len(sample)} guides {ng}")
print(f"guide sequence mismatches  {bad_g}")
print(f"PAM mismatches             {npm}")
print(f"primer mismatches          {bad_p}")
print(f"amplicon mismatches        {bad_amp}")
