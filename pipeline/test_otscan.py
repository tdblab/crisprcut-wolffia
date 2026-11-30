#!/usr/bin/env python3
"""Verify otscan against an independent brute-force scan on a random genome."""
import os
import random
import struct
import subprocess
import sys

random.seed(7)
TMP = "/tmp/ottest"
os.makedirs(TMP, exist_ok=True)
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


# --- random genome with a few planted near-matches -------------------------
# Two real chromosomes plus enough small scaffolds to push the sequence count
# past 256, which is what a single-byte chromosome field could hold. Some
# assemblies have thousands, so the scan must handle them.
chroms = {}
for ci, nm in enumerate(["chrA", "chrB"]):
    L = 60000 if ci == 0 else 25000
    chroms[nm] = [random.choice("ACGT") for _ in range(L)]
for i in range(400):
    chroms["scaf%04d" % i] = [random.choice("ACGT") for _ in range(900)]
# sprinkle some N
for i in range(0, 300):
    chroms["chrA"][random.randrange(50000)] = "N"

names = list(chroms)
# A deliberate near match far down the sequence list. If the chromosome field
# in a hit record were a single byte, this scaffold's index would wrap around
# and the hit would be reported against the wrong sequence.
PLANT_SCAF = "scaf0399"
PLANT_AT = 300

# pick queries from real NGG sites in chrA so on-targets exist
def sites(seq):
    out = []
    s = "".join(seq)
    for i in range(len(s) - 22):
        if s[i + 21] == "G" and s[i + 22] == "G":
            sp = s[i:i + 20]
            if "N" not in sp:
                out.append((sp, 0, i + 1, 0))
    return out


cand = sites(chroms["chrA"])
random.shuffle(cand)
queries = cand[:40]

# plant mutated copies of some queries into chrB so there are known off-targets
for qi in range(8):
    sp = queries[qi][0]
    l = list(sp)
    for _ in range(random.randint(1, 3)):
        p = random.randrange(20)
        l[p] = random.choice([c for c in "ACGT" if c != l[p]])
    mut = "".join(l)
    pos = 1000 + qi * 500
    pam = random.choice(["AGG", "TGG", "CAG", "GGG"])
    if qi % 2 == 0:
        chroms["chrB"][pos:pos + 23] = list(mut + pam)
    else:
        blk = rc(mut + pam)
        chroms["chrB"][pos:pos + 23] = list(blk)

# One more planted near match, this time on a high-numbered scaffold.
_pl = list(queries[0][0])
_pl[7] = random.choice([c for c in "ACGT" if c != _pl[7]])
chroms[PLANT_SCAF][PLANT_AT:PLANT_AT + 23] = list("".join(_pl) + "TGG")

fa = os.path.join(TMP, "g.fa")
with open(fa, "w") as fh:
    for nm in names:
        fh.write(">" + nm + " test\n")
        s = "".join(chroms[nm])
        for i in range(0, len(s), 70):
            fh.write(s[i:i + 70] + "\n")

qf = os.path.join(TMP, "q.txt")
with open(qf, "w") as fh:
    for sp, ci, ps, st in queries:
        fh.write(f"{sp}\t{ci}\t{ps}\t{st}\n")

MAXMM = 3
PLANT_CI = names.index(PLANT_SCAF)
subprocess.run(["/home/claude/scripts/otscan5", fa, qf,
                os.path.join(TMP, "c.bin"), os.path.join(TMP, "h.bin"),
                str(MAXMM), "2"], check=True, cwd=TMP,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

nq, nslot, maxhit, _ = struct.unpack("<4i", open(os.path.join(TMP, "c.bin"), "rb").read(16))
data = open(os.path.join(TMP, "c.bin"), "rb").read()[16:]
got = {}
for i in range(nq):
    got[i] = list(struct.unpack_from("<" + "I" * nslot, data, i * 4 * nslot))

# --- independent brute force ----------------------------------------------
# counts are [NGG 0..MAXMM][NAG 0..MAXMM]
expg = {i: [0] * (MAXMM + 1) for i in range(nq)}
expa = {i: [0] * (MAXMM + 1) for i in range(nq)}
for ci, nm in enumerate(names):
    s = "".join(chroms[nm])
    L = len(s)
    for i in range(L - 22):
        # plus
        if s[i + 22] == "G" and s[i + 21] in "GA":
            t = s[i:i + 20]
            pam = 0 if s[i + 21] == "G" else 1
            if "N" not in t:
                for qi, (sp, qc, qp, qs) in enumerate(queries):
                    mm = sum(1 for a, b in zip(sp, t) if a != b)
                    if mm <= MAXMM:
                        if mm == 0 and pam == 0 and qs == 0 and qc == ci and qp == i + 1:
                            continue
                        (expg if pam == 0 else expa)[qi][mm] += 1
        # minus: need rc(s[i+3:i+23]) as protospacer, PAM rc(s[i:i+3])
        if s[i] == "C" and s[i + 1] in "CT":
            blk = s[i + 3:i + 23]
            pam = 0 if s[i + 1] == "C" else 1
            if "N" not in blk and len(blk) == 20:
                t = rc(blk)
                for qi, (sp, qc, qp, qs) in enumerate(queries):
                    mm = sum(1 for a, b in zip(sp, t) if a != b)
                    if mm <= MAXMM:
                        if mm == 0 and pam == 0 and qs == 1 and qc == ci and qp == i + 4:
                            continue
                        (expg if pam == 0 else expa)[qi][mm] += 1

exp = {i: expg[i] + expa[i] for i in range(nq)}
bad = 0
for i in range(nq):
    if got[i] != exp[i]:
        bad += 1
        if bad <= 6:
            print(f"MISMATCH q{i} {queries[i][0]} got={got[i]} exp={exp[i]}")
print(f"queries={nq}  mismatched={bad}")

# --- check the hit records themselves, including which sequence they name ---
hraw = open(os.path.join(TMP, "h.bin"), "rb").read()
hnq, hnslot, hmaxhit, _ = struct.unpack_from("<4i", hraw, 0)
# one byte per query holds how many hits were kept for it
nh = hraw[16:16 + hnq]
hoff = 16 + hnq
badrec = 0
planted_seen = 0
for qi in range(hnq):
    for j in range(int(nh[qi])):
        off = hoff + (qi * hmaxhit + j) * 12
        pos, ch, st, mm, sd, pam = struct.unpack_from("<iHBBBB", hraw, off)
        if ch >= len(names):
            badrec += 1
            continue
        seq = "".join(chroms[names[ch]])
        if st == 0:
            proto, p3 = seq[pos - 1:pos + 19], seq[pos + 19:pos + 22]
        else:
            proto, p3 = rc(seq[pos - 1:pos + 19]), rc(seq[pos - 4:pos - 1])
        obs = sum(1 for a, b in zip(queries[qi][0], proto) if a != b)
        ok = (obs == mm and p3[1:] == ("GG" if pam == 0 else "AG"))
        if not ok:
            badrec += 1
            if badrec <= 4:
                print(f"BADREC q{qi} seq={names[ch]} pos={pos} st={st} "
                      f"mm={mm} obs={obs} pam3={p3}")
        if ch == PLANT_CI:
            planted_seen += 1
print(f"hit records checked, bad={badrec}, hits on {PLANT_SCAF} "
      f"(sequence {PLANT_CI})={planted_seen}")
tot_exp = sum(sum(v) for v in exp.values())
print(f"total expected hits={tot_exp}")
good = bad == 0 and tot_exp > 0 and badrec == 0 and planted_seen > 0
print("PASS" if good else "FAIL")
sys.exit(0 if good else 1)
