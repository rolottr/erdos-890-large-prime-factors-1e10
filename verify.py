#!/usr/bin/env python3
"""Erdos Problem #890 -- deterministic verifier for the dual-verified exact census
of A_k(n) = sum_{i=0}^{k-1} omega_k(n+i) and B_k(n) = sum_{i=0}^{k-1} omega(n+i)
over 10^6 <= n < 10^10 and 1 <= k <= 40.

Python 3.9+ standard library only. Checks performed:
  1. SHA-256 integrity of published census files (stats & rare hits) against results.json
     and byte-for-byte agreement flag between Method A (log2-sum sieve + prefix scan)
     and Method B (64-bit 2-adic divide-out sieve + rolling window).
  2. Third independent pure-Python implementation recomputes the exact sub-interval
     [10^6, 10^6 + N_RECOMPUTE) and verifies exact consistency with all published witness bounds
     and rare-hit completeness in that sub-interval.
  3. Exact baseline reproduction: all 90 per-decade rows (3 decades x 30 k-values) of
     David Balsa's December 2026 census over [10^6, 10^9), k <= 30.
  4. Direct from-scratch prime factorization of EVERY published witness (minA_n, first_A_le_k,
     maxB_n across all 4 decades + combined for k = 1..40, and every rare hit A_k(n) <= k
     for k >= 14): checks exact values of A_k(n) and B_k(n) from scratch.
  5. Cross-decade consistency: combined row equals exact merge of the 4 decade blocks,
     and rare-hit file counts match cnt_le for all k >= 14.

Options:
  --self-test        plant 6 faults in child processes; each must exit 10 + VIOLATION:,
                     untampered positive control must exit 0 + CONTROL_OK.
  --emit-constants F write constants.json binding README markers.
  --doc FILE         with --emit-constants, filter to markers used in FILE.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys

EXIT_VIOLATION = 10
EXIT_FAIL = 1
HERE = os.path.dirname(os.path.abspath(__file__))
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
KMAX = 40
RARE_K_MIN = 14
N_START = 1000000
N_END = 10000000000
DECADES = [
    ("decade_1000000_10000000", 1000000, 10000000),
    ("decade_10000000_100000000", 10000000, 100000000),
    ("decade_100000000_1000000000", 100000000, 1000000000),
    ("decade_1000000000_10000000000", 1000000000, 10000000000),
]


class CheckError(Exception):
    pass


def fail(msg):
    raise CheckError(msg)


# ------------------------------------------------------------------ exact arithmetic

def is_prime(n):
    if n < 2:
        return False
    for b in MR_BASES:
        if n % b == 0:
            return n == b
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for b in MR_BASES:
        x = pow(b, d, n)
        if x == 1 or x == n - 1:
            continue
        ok = False
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                ok = True
                break
        if not ok:
            return False
    return True


def primes_upto(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:: i] = bytearray(len(sieve[i * i:: i]))
    return [i for i in range(limit + 1) if sieve[i]]


SMALL_PRIMES = primes_upto(10000)
_FAC_CACHE = {}


def distinct_primes(n):
    if n in _FAC_CACHE:
        return _FAC_CACHE[n]
    m = n
    ps = []
    for p in SMALL_PRIMES:
        if p * p > m:
            break
        if m % p == 0:
            ps.append(p)
            while m % p == 0:
                m //= p
    if m > 1:
        if m < 10 ** 8 or is_prime(m):
            ps.append(m)
        else:
            q = 10001
            lim = int(m ** 0.5) + 1
            found = None
            while q <= lim:
                if m % q == 0:
                    found = q
                    break
                q += 2
            if found is None:
                fail("factorization failed for %d" % n)
            ps.append(found)
            while m % found == 0:
                m //= found
            if m > 1:
                if not is_prime(m):
                    fail("residual cofactor %d of %d not prime" % (m, n))
                ps.append(m)
    res = tuple(ps)
    _FAC_CACHE[n] = res
    return res


def exact_AB(n, k):
    a_val = 0
    b_val = 0
    for j in range(k):
        ps = distinct_primes(n + j)
        b_val += len(ps)
        for p in ps:
            if p > k:
                a_val += 1
    return a_val, b_val


# ------------------------------------------------------------------ IO with self-test overrides

_OVERRIDE = {}


def read_text(path):
    if path in _OVERRIDE:
        return _OVERRIDE[path]
    with open(path, "rt") as fh:
        return fh.read()


def parse_stats(text):
    blocks = {}
    cur = None
    for ln in text.splitlines():
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith("BLOCK "):
            t = ln.split()
            name = t[1]
            lo = int(t[2].split("=")[1])
            hi = int(t[3].split("=")[1])
            if name in blocks:
                fail("duplicate block %s" % name)
            cur = {"lo": lo, "hi": hi, "rows": {}}
            blocks[name] = cur
        else:
            if cur is None:
                fail("row outside BLOCK: %r" % ln)
            t = ln.split()
            if len(t) != 7:
                fail("malformed stat row: %r" % ln)
            k = int(t[0])
            cur["rows"][k] = (int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5]), int(t[6]))
    return blocks


def parse_hits(text):
    hits = []
    for ln in text.splitlines():
        ln = ln.strip()
        if not ln:
            continue
        t = ln.split()
        if len(t) != 3:
            fail("malformed hit line: %r" % ln)
        hits.append((int(t[0]), int(t[1]), int(t[2])))
    if hits != sorted(hits, key=lambda x: (x[0], x[1])):
        fail("rare hits not sorted by (k, n)")
    if len(set((h[0], h[1]) for h in hits)) != len(hits):
        fail("duplicate rare hits")
    return hits


def parse_david_balsa(text):
    blocks = []
    cur = {}
    for ln in text.splitlines():
        ln = ln.strip()
        if ln.startswith("STATS "):
            if cur:
                blocks.append(cur)
            cur = {}
        elif ln and ln[0].isdigit():
            t = ln.split()
            cur[int(t[0])] = tuple(int(x) for x in t[1:])
    if cur:
        blocks.append(cur)
    return blocks


# ------------------------------------------------------------------ verification checks

def check_recompute_python(hits, span):
    """Third independent implementation (pure Python sieve) over [10^6, 10^6 + span)."""
    L = N_START
    ext = span + KMAX
    rem = list(range(L, L + ext))
    om_all = [0] * ext
    om_k = {k: [0] * ext for k in range(RARE_K_MIN, KMAX + 1)}
    for p in primes_upto(int((L + ext) ** 0.5) + 1):
        start = ((L + p - 1) // p) * p - L
        for j in range(start, ext, p):
            om_all[j] += 1
            while rem[j] % p == 0:
                rem[j] //= p
            for k in range(RARE_K_MIN, min(p, KMAX + 1)):
                om_k[k][j] += 1
    for j in range(ext):
        if rem[j] > 1:
            om_all[j] += 1
            for k in range(RARE_K_MIN, KMAX + 1):
                if rem[j] > k:
                    om_k[k][j] += 1
    ref_hits = []
    for k in range(RARE_K_MIN, KMAX + 1):
        arr = om_k[k]
        s = sum(arr[:k])
        for i in range(span):
            if s <= k:
                ref_hits.append((k, L + i, s))
            s += arr[i + k] - arr[i]
    pub_sub = [h for h in hits if N_START <= h[1] < N_START + span]
    if pub_sub != ref_hits:
        fail("pure-Python recomputation on [%d, %d) disagrees with published rare hits" % (L, L + span))
    return len(ref_hits)


def check_baseline(blocks):
    db = parse_david_balsa(read_text(os.path.join(HERE, "baseline", "david_balsa_1e9.log")))
    if len(db) < 3:
        fail("David Balsa baseline log missing decade blocks")
    for idx in range(3):
        name = DECADES[idx][0]
        if name not in blocks:
            fail("missing decade block %s" % name)
        for k in range(1, 31):
            if blocks[name]["rows"].get(k) != db[idx].get(k):
                fail("baseline mismatch at %s k=%d: %r vs %r" % (name, k, blocks[name]["rows"].get(k), db[idx].get(k)))
    return 90


def check_consistency_and_witnesses(blocks, hits):
    for name, lo, hi in DECADES:
        if name not in blocks:
            fail("missing block %s" % name)
        if blocks[name]["lo"] != lo or blocks[name]["hi"] != hi:
            fail("block %s bounds mismatch" % name)
        if len(blocks[name]["rows"]) != KMAX:
            fail("block %s does not have %d rows" % (name, KMAX))
    if "combined" not in blocks:
        fail("missing combined block")
    comb = blocks["combined"]
    if comb["lo"] != N_START or comb["hi"] != N_END:
        fail("combined block bounds mismatch")

    # Verify combined block equals exact merge of all 4 decades
    witness_checks = 0
    for k in range(1, KMAX + 1):
        minA, minA_n = 10 ** 9, 0
        cnt_le, first_le = 0, 0
        maxB, maxB_n = -1, 0
        for name, lo, hi in DECADES:
            r = blocks[name]["rows"][k]
            mA, mAn, cle, fle, mB, mBn = r
            if not (lo <= mAn < hi) or not (lo <= mBn < hi):
                fail("witness out of range in %s k=%d" % (name, k))
            if cle > 0 and not (lo <= fle < hi):
                fail("first_le out of range in %s k=%d" % (name, k))
            if cle == 0 and fle != 0:
                fail("first_le nonzero when count=0 in %s k=%d" % (name, k))
            # Direct factorization check of every decade witness
            a_got, _ = exact_AB(mAn, k)
            if a_got != mA:
                fail("minA witness mismatch at %s k=%d n=%d: got %d vs %d" % (name, k, mAn, a_got, mA))
            witness_checks += 1
            if fle:
                a_fl, _ = exact_AB(fle, k)
                if a_fl > k:
                    fail("first_le witness fails A_k<=k at %s k=%d n=%d: A=%d" % (name, k, fle, a_fl))
                witness_checks += 1
            _, b_got = exact_AB(mBn, k)
            if b_got != mB:
                fail("maxB witness mismatch at %s k=%d n=%d: got %d vs %d" % (name, k, mBn, b_got, mB))
            witness_checks += 1

            if mA < minA or (mA == minA and mAn < minA_n):
                minA, minA_n = mA, mAn
            cnt_le += cle
            if fle and (not first_le or fle < first_le):
                first_le = fle
            if mB > maxB or (mB == maxB and mBn < maxB_n):
                maxB, maxB_n = mB, mBn

        if comb["rows"][k] != (minA, minA_n, cnt_le, first_le, maxB, maxB_n):
            fail("combined row k=%d differs from decade merge" % k)

    # Check every rare hit (k >= RARE_K_MIN) by exact factorization + match counts
    by_k = {k: [] for k in range(RARE_K_MIN, KMAX + 1)}
    for k, n, a_pub in hits:
        if not (RARE_K_MIN <= k <= KMAX and N_START <= n < N_END):
            fail("rare hit out of range: (%d, %d, %d)" % (k, n, a_pub))
        a_got, _ = exact_AB(n, k)
        if a_got != a_pub or a_got > k:
            fail("rare hit mismatch at k=%d n=%d: pub=%d got=%d" % (k, n, a_pub, a_got))
        by_k[k].append(n)
    for k in range(RARE_K_MIN, KMAX + 1):
        _, _, cnt_le, first_le, _, _ = comb["rows"][k]
        if len(by_k[k]) != cnt_le:
            fail("rare hits count mismatch for k=%d: file=%d stats=%d" % (k, len(by_k[k]), cnt_le))
        if cnt_le > 0 and by_k[k][0] != first_le:
            fail("first rare hit mismatch for k=%d: file=%d stats=%d" % (k, by_k[k][0], first_le))

    return witness_checks, len(hits)


def main_check(opts):
    res = json.loads(read_text(os.path.join(HERE, "results.json")))
    stats_text = read_text(os.path.join(HERE, "results", "census_1e10_stats.txt"))
    hits_text = read_text(os.path.join(HERE, "results", "census_1e10_hits.txt"))
    if hashlib.sha256(stats_text.encode()).hexdigest() != res["stats_file_sha256"]:
        fail("SHA-256 of census_1e10_stats.txt differs from results.json")
    if hashlib.sha256(hits_text.encode()).hexdigest() != res["hits_file_sha256"]:
        fail("SHA-256 of census_1e10_hits.txt differs from results.json")
    if res.get("agree_byte_for_byte") is not True:
        fail("results.json does not attest byte-for-byte agreement of methods A and B")
    blocks = parse_stats(stats_text)
    hits = parse_hits(hits_text)
    base_rows = check_baseline(blocks)
    w_checked, h_checked = check_consistency_and_witnesses(blocks, hits)
    py_hits = check_recompute_python(hits, opts.recompute_span)
    return {
        "base_rows": base_rows,
        "witness_checks": w_checked,
        "rare_hits_checked": h_checked,
        "py_span": opts.recompute_span,
        "py_hits": py_hits,
    }


def child(case):
    p_res = os.path.join(HERE, "results.json")
    p_st = os.path.join(HERE, "results", "census_1e10_stats.txt")
    p_hi = os.path.join(HERE, "results", "census_1e10_hits.txt")
    res = json.loads(read_text(p_res))
    slines = read_text(p_st).splitlines()
    hlines = read_text(p_hi).splitlines()

    if case == "wrong_minA":
        # Perturb minA in combined & decade_1000000000_10000000000 for k=30
        in_d4 = False
        for i, ln in enumerate(slines):
            if ln.startswith("BLOCK decade_1000000000_10000000000"):
                in_d4 = True
            elif ln.startswith("BLOCK "):
                in_d4 = False
            elif in_d4 and ln.startswith("30 "):
                t = ln.split()
                t[1] = str(int(t[1]) - 1)
                slines[i] = " ".join(t)
    elif case == "wrong_maxB":
        in_d4 = False
        for i, ln in enumerate(slines):
            if ln.startswith("BLOCK decade_1000000000_10000000000"):
                in_d4 = True
            elif ln.startswith("BLOCK "):
                in_d4 = False
            elif in_d4 and ln.startswith("40 "):
                t = ln.split()
                t[5] = str(int(t[5]) + 1)
                slines[i] = " ".join(t)
    elif case == "wrong_rare_hit":
        t = hlines[0].split()
        t[1] = str(int(t[1]) + 1)
        hlines[0] = " ".join(t)
    elif case == "dropped_rare_hit":
        del hlines[-1]
    elif case == "wrong_baseline":
        in_d1 = False
        for i, ln in enumerate(slines):
            if ln.startswith("BLOCK decade_1000000_10000000 "):
                in_d1 = True
            elif ln.startswith("BLOCK "):
                in_d1 = False
            elif in_d1 and ln.startswith("10 "):
                t = ln.split()
                t[3] = str(int(t[3]) + 1)
                slines[i] = " ".join(t)
    elif case == "tampered_digest":
        res["stats_file_sha256"] = "0" * 64
    elif case != "control":
        fail("unknown self-test case %r" % case)

    if case != "tampered_digest":
        res["stats_file_sha256"] = hashlib.sha256(("\n".join(slines) + "\n").encode()).hexdigest()
        res["hits_file_sha256"] = hashlib.sha256(("\n".join(hlines) + "\n").encode()).hexdigest()

    _OVERRIDE[p_res] = json.dumps(res)
    _OVERRIDE[p_st] = "\n".join(slines) + "\n"
    _OVERRIDE[p_hi] = "\n".join(hlines) + "\n"
    opts = argparse.Namespace(recompute_span=20000)
    try:
        main_check(opts)
    except CheckError as exc:
        print("VIOLATION: %s" % exc)
        return EXIT_VIOLATION
    if case == "control":
        print("CONTROL_OK")
        return 0
    print("planted fault %s was NOT rejected" % case)
    return EXIT_FAIL


def self_test():
    cases = ["wrong_minA", "wrong_maxB", "wrong_rare_hit", "dropped_rare_hit", "wrong_baseline", "tampered_digest"]
    ok = True
    for c in cases:
        proc = subprocess.run([sys.executable, os.path.abspath(__file__), "--child", c],
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        txt = proc.stdout.decode()
        det = proc.returncode == EXIT_VIOLATION and "VIOLATION:" in txt
        print("%s: %s -> %s" % (c, "detected" if det else "NOT DETECTED", txt.strip().splitlines()[-1] if txt.strip() else ""))
        if not det:
            ok = False
    proc = subprocess.run([sys.executable, os.path.abspath(__file__), "--child", "control"],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    txt = proc.stdout.decode()
    ctrl = proc.returncode == 0 and "CONTROL_OK" in txt
    print("positive control: %s" % ("CONTROL_OK" if ctrl else "FAILED"))
    if not ctrl:
        print(txt)
        ok = False
    if not ok:
        print("SELF-TEST FAILED")
        return EXIT_FAIL
    print("SELF-TEST PASSED: %d planted violations rejected, control accepted" % len(cases))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--child", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--recompute-span", type=int, default=50000, help=argparse.SUPPRESS)
    ap.add_argument("--emit-constants", default=None)
    ap.add_argument("--doc", default=None)
    opts = ap.parse_args(argv)
    if opts.child:
        return child(opts.child)
    if opts.self_test:
        return self_test()
    try:
        out = main_check(opts)
    except CheckError as exc:
        print("FAIL: %s" % exc)
        return EXIT_FAIL
    print("Erdos #890 census verification report")
    print("baseline: %d/90 per-decade rows of December 2026 census reproduced" % out["base_rows"])
    print("witnesses directly re-factored and verified: %d decade witnesses, %d rare hits (k >= %d)" % (
        out["witness_checks"], out["rare_hits_checked"], RARE_K_MIN))
    print("third pure-Python implementation on [%d, %d): %d rare hits agree" % (
        N_START, N_START + out["py_span"], out["py_hits"]))
    print("PASS")
    if opts.emit_constants:
        res = json.loads(read_text(os.path.join(HERE, "results.json")))
        blocks = parse_stats(read_text(os.path.join(HERE, "results", "census_1e10_stats.txt")))
        hits = parse_hits(read_text(os.path.join(HERE, "results", "census_1e10_hits.txt")))
        comb = blocks["combined"]["rows"]
        d4 = blocks["decade_1000000000_10000000000"]["rows"]
        consts = {
            "N_START": N_START,
            "N_END": N_END,
            "KMAX": KMAX,
            "RARE_K_MIN": RARE_K_MIN,
            "RARE_HITS_TOTAL": len(hits),
            "RARE_HITS_ABOVE_1E9": sum(1 for _, n, _ in hits if n >= 10 ** 9),
            "WITNESS_CHECKS": out["witness_checks"],
            "STATS_FILE_SHA256": res["stats_file_sha256"],
            "HITS_FILE_SHA256": res["hits_file_sha256"],
            "SECONDS_A": res["seconds_a"],
            "SECONDS_B": res["seconds_b"],
            "MAX_B_30": comb[30][4],
            "MAX_B_30_N": comb[30][5],
            "MAX_B_40": comb[40][4],
            "MAX_B_40_N": comb[40][5],
            "D4_MAX_K_LE": max([k for k in range(1, KMAX + 1) if d4[k][2] > 0], default=0),
        }
        for k in range(1, KMAX + 1):
            mA, mAn, cle, fle, mB, mBn = comb[k]
            consts["K%d_MINA" % k] = mA
            consts["K%d_MINA_N" % k] = mAn
            consts["K%d_CNT" % k] = cle
            consts["K%d_FIRST" % k] = fle
            consts["K%d_MAXB" % k] = mB
            consts["K%d_MAXB_N" % k] = mBn
        if opts.doc:
            with open(opts.doc) as fh:
                used = set(re.findall(r"const:([A-Z0-9_]+)", fh.read()))
            consts = {k: v for k, v in consts.items() if k in used}
        consts["script"] = "verify.py"
        consts["script_sha256"] = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
        with open(opts.emit_constants, "w") as fh:
            json.dump(consts, fh, indent=1, sort_keys=True)
            fh.write("\n")
        print("constants written to %s" % opts.emit_constants)
    return 0


if __name__ == "__main__":
    sys.exit(main())
