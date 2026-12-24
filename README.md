# Erdős Problem #890 — dual-verified exact census of $A_k(n)$ and $B_k(n)$ over $10^6 \le n < 10^{10}$, $1 \le k \le 40$

> **Scope, up front.** This is a **partial computational result**. Erdős Problem #890 is **open**
> and asks asymptotic questions ($\liminf$ and $\limsup$ as $n \to \infty$). Nothing here proves
> or disproves either limit. What is here is an exact, byte-for-byte dual-verified finite census
> extending the December 2026 census ($10^6 \le n < 10^9$, $k \le 30$) tenfold in $n$ (and
> 100-fold in dual-verified range) and to $1 \le k \le 40$.

## Problem statement

Write $\omega(m) = \#\{\text{prime } p : p \mid m\}$ and $\omega_k(m) = \#\{\text{prime } p > k : p \mid m\}$.
For each $k \ge 1$ and $n \ge 1$, define

$$A_k(n) \;=\; \sum_{i=0}^{k-1} \omega_k(n+i), \qquad B_k(n) \;=\; \sum_{i=0}^{k-1} \omega(n+i).$$

Since any prime $p > k$ divides at most one of $n, n+1, \dots, n+k-1$, $A_k(n)$ equals the number of
distinct prime factors larger than $k$ of the product $\prod_{i=0}^{k-1}(n+i)$. Erdős and Selfridge
([#890](https://www.erdosproblems.com/890)) ask whether for every $k \ge 1$:

1. $\liminf_{n\to\infty} A_k(n) \le k$, and
2. $\limsup_{n\to\infty} B_k(n) \frac{\log\log n}{\log n} = 1$.

## Main computational findings ($10^6 \le n < 10^{10}$, $1 \le k \le 40$)

* **First attainment of $A_{16}(n) \le 16$ for $n \ge 10^6$:** in the December 2026 census over
  $[10^6, 10^9)$, $k = 16$ had zero attainments ($\min A_{16} = 17$). In $[10^9, 10^{10})$ we find
  the unique attainment $n = 4{,}875{,}968{,}425$, which satisfies
  $A_{16}(4{,}875{,}968{,}425) = 16$ (and in fact attains $A_k(n) = k$ simultaneously for
  $k = 14, 15, 16, 17$). Consequently, over $[10^6, 10^{10})$, $A_k(n) \le k$ is attained for
  **every** $1 \le k \le 20$ as well as $k = 23$.
* **New global minimum for $k = 2$:** $\min A_2(n)$ drops from $2$ (over $[10^6, 10^9)$) to
  **$1$** at the Mersenne prime $n = 2^{31}-1 = 2{,}147{,}483{,}647$ (where $n$ is prime and
  $n+1 = 2^{31}$ has no prime factor $> 2$).
* **New rare hits ($k \ge 14$):** <!-- const:RARE_HITS_TOTAL -->47<!-- /const --> total pairs
  $(k, n)$ with $k \ge 14$ and $A_k(n) \le k$ across $[10^6, 10^{10})$, of which
  <!-- const:RARE_HITS_ABOVE_1E9 -->15<!-- /const --> lie in the new decade $[10^9, 10^{10})$,
  reaching $k = 19$ at $n = 1{,}095{,}804{,}069$ (vs $k = 15$ in $[10^8, 10^9)$).
* **Upper records for $B_k$:** $\max B_{30}$ rises from $119$ to
  <!-- const:MAX_B_30 -->124<!-- /const --> (at $n =$ <!-- const:MAX_B_30_N -->7239492624<!-- /const -->),
  and at $k = 40$, $\max B_{40} =$ <!-- const:MAX_B_40 -->163<!-- /const -->
  (at $n =$ <!-- const:MAX_B_40_N -->9969244851<!-- /const -->).

### Combined table over $10^6 \le n < 10^{10}$ ($1 \le k \le 40$)

| $k$ | $\min A_k$ | at $n$ | $\#\{A_k \le k\}$ | first $n$ | $\max B_k$ | at $n$ |
|---|---|---|---|---|---|---|
| 1 | <!-- const:K1_MINA -->1<!-- /const --> | <!-- const:K1_MINA_N -->1000003<!-- /const --> | <!-- const:K1_CNT -->454983861<!-- /const --> | <!-- const:K1_FIRST -->1000003<!-- /const --> | <!-- const:K1_MAXB -->10<!-- /const --> | <!-- const:K1_MAXB_N -->6469693230<!-- /const --> |
| 2 | <!-- const:K2_MINA -->1<!-- /const --> | <!-- const:K2_MINA_N -->2147483647<!-- /const --> | <!-- const:K2_CNT -->58675831<!-- /const --> | <!-- const:K2_FIRST -->1000081<!-- /const --> | <!-- const:K2_MAXB -->15<!-- /const --> | <!-- const:K2_MAXB_N -->5163068910<!-- /const --> |
| 3 | <!-- const:K3_MINA -->2<!-- /const --> | <!-- const:K3_MINA_N -->1492992<!-- /const --> | <!-- const:K3_CNT -->19637372<!-- /const --> | <!-- const:K3_FIRST -->1000191<!-- /const --> | <!-- const:K3_MAXB -->20<!-- /const --> | <!-- const:K3_MAXB_N -->5386096364<!-- /const --> |
| 4 | <!-- const:K4_MINA -->3<!-- /const --> | <!-- const:K4_MINA_N -->5308416<!-- /const --> | <!-- const:K4_CNT -->1393064<!-- /const --> | <!-- const:K4_FIRST -->1000666<!-- /const --> | <!-- const:K4_MAXB -->25<!-- /const --> | <!-- const:K4_MAXB_N -->5313193818<!-- /const --> |
| 5 | <!-- const:K5_MINA -->4<!-- /const --> | <!-- const:K5_MINA_N -->7464956<!-- /const --> | <!-- const:K5_CNT -->931668<!-- /const --> | <!-- const:K5_FIRST -->1000287<!-- /const --> | <!-- const:K5_MAXB -->29<!-- /const --> | <!-- const:K5_MAXB_N -->5313193818<!-- /const --> |
| 6 | <!-- const:K6_MINA -->5<!-- /const --> | <!-- const:K6_MINA_N -->83980800<!-- /const --> | <!-- const:K6_CNT -->80389<!-- /const --> | <!-- const:K6_FIRST -->1000287<!-- /const --> | <!-- const:K6_MAXB -->33<!-- /const --> | <!-- const:K6_MAXB_N -->7319328936<!-- /const --> |
| 7 | <!-- const:K7_MINA -->6<!-- /const --> | <!-- const:K7_MINA_N -->5334330<!-- /const --> | <!-- const:K7_CNT -->101152<!-- /const --> | <!-- const:K7_FIRST -->1000187<!-- /const --> | <!-- const:K7_MAXB -->38<!-- /const --> | <!-- const:K7_MAXB_N -->9450528900<!-- /const --> |
| 8 | <!-- const:K8_MINA -->7<!-- /const --> | <!-- const:K8_MINA_N -->5334330<!-- /const --> | <!-- const:K8_CNT -->14599<!-- /const --> | <!-- const:K8_FIRST -->1011067<!-- /const --> | <!-- const:K8_MAXB -->41<!-- /const --> | <!-- const:K8_MAXB_N -->4658895108<!-- /const --> |
| 9 | <!-- const:K9_MINA -->9<!-- /const --> | <!-- const:K9_MINA_N -->1042328<!-- /const --> | <!-- const:K9_CNT -->1747<!-- /const --> | <!-- const:K9_FIRST -->1042328<!-- /const --> | <!-- const:K9_MAXB -->46<!-- /const --> | <!-- const:K9_MAXB_N -->4658895108<!-- /const --> |
| 10 | <!-- const:K10_MINA -->10<!-- /const --> | <!-- const:K10_MINA_N -->1627055<!-- /const --> | <!-- const:K10_CNT -->139<!-- /const --> | <!-- const:K10_FIRST -->1627055<!-- /const --> | <!-- const:K10_MAXB -->49<!-- /const --> | <!-- const:K10_MAXB_N -->5711326689<!-- /const --> |
| 11 | <!-- const:K11_MINA -->11<!-- /const --> | <!-- const:K11_MINA_N -->1116936<!-- /const --> | <!-- const:K11_CNT -->299<!-- /const --> | <!-- const:K11_FIRST -->1116936<!-- /const --> | <!-- const:K11_MAXB -->53<!-- /const --> | <!-- const:K11_MAXB_N -->4829071464<!-- /const --> |
| 12 | <!-- const:K12_MINA -->12<!-- /const --> | <!-- const:K12_MINA_N -->1950755<!-- /const --> | <!-- const:K12_CNT -->44<!-- /const --> | <!-- const:K12_FIRST -->1950755<!-- /const --> | <!-- const:K12_MAXB -->57<!-- /const --> | <!-- const:K12_MAXB_N -->7208456035<!-- /const --> |
| 13 | <!-- const:K13_MINA -->12<!-- /const --> | <!-- const:K13_MINA_N -->2914909<!-- /const --> | <!-- const:K13_CNT -->91<!-- /const --> | <!-- const:K13_FIRST -->1535068<!-- /const --> | <!-- const:K13_MAXB -->61<!-- /const --> | <!-- const:K13_MAXB_N -->4828967154<!-- /const --> |
| 14 | <!-- const:K14_MINA -->14<!-- /const --> | <!-- const:K14_MINA_N -->1642916<!-- /const --> | <!-- const:K14_CNT -->23<!-- /const --> | <!-- const:K14_FIRST -->1642916<!-- /const --> | <!-- const:K14_MAXB -->65<!-- /const --> | <!-- const:K14_MAXB_N -->5351959184<!-- /const --> |
| 15 | <!-- const:K15_MINA -->15<!-- /const --> | <!-- const:K15_MINA_N -->1950752<!-- /const --> | <!-- const:K15_CNT -->7<!-- /const --> | <!-- const:K15_FIRST -->1950752<!-- /const --> | <!-- const:K15_MAXB -->70<!-- /const --> | <!-- const:K15_MAXB_N -->8917862030<!-- /const --> |
| 16 | <!-- const:K16_MINA -->16<!-- /const --> | <!-- const:K16_MINA_N -->4875968425<!-- /const --> | <!-- const:K16_CNT -->1<!-- /const --> | <!-- const:K16_FIRST -->4875968425<!-- /const --> | <!-- const:K16_MAXB -->73<!-- /const --> | <!-- const:K16_MAXB_N -->6506893470<!-- /const --> |
| 17 | <!-- const:K17_MINA -->17<!-- /const --> | <!-- const:K17_MINA_N -->1950750<!-- /const --> | <!-- const:K17_CNT -->5<!-- /const --> | <!-- const:K17_FIRST -->1950750<!-- /const --> | <!-- const:K17_MAXB -->77<!-- /const --> | <!-- const:K17_MAXB_N -->7571230470<!-- /const --> |
| 18 | <!-- const:K18_MINA -->18<!-- /const --> | <!-- const:K18_MINA_N -->1950750<!-- /const --> | <!-- const:K18_CNT -->2<!-- /const --> | <!-- const:K18_FIRST -->1950750<!-- /const --> | <!-- const:K18_MAXB -->80<!-- /const --> | <!-- const:K18_MAXB_N -->7571230470<!-- /const --> |
| 19 | <!-- const:K19_MINA -->19<!-- /const --> | <!-- const:K19_MINA_N -->2118112<!-- /const --> | <!-- const:K19_CNT -->7<!-- /const --> | <!-- const:K19_FIRST -->2118112<!-- /const --> | <!-- const:K19_MAXB -->84<!-- /const --> | <!-- const:K19_MAXB_N -->3049312704<!-- /const --> |
| 20 | <!-- const:K20_MINA -->20<!-- /const --> | <!-- const:K20_MINA_N -->3190149<!-- /const --> | <!-- const:K20_CNT -->1<!-- /const --> | <!-- const:K20_FIRST -->3190149<!-- /const --> | <!-- const:K20_MAXB -->88<!-- /const --> | <!-- const:K20_MAXB_N -->8951453648<!-- /const --> |
| 21 | <!-- const:K21_MINA -->22<!-- /const --> | <!-- const:K21_MINA_N -->2118108<!-- /const --> | <!-- const:K21_CNT -->0<!-- /const --> | <!-- const:K21_FIRST -->0<!-- /const --> | <!-- const:K21_MAXB -->92<!-- /const --> | <!-- const:K21_MAXB_N -->7829046140<!-- /const --> |
| 22 | <!-- const:K22_MINA -->23<!-- /const --> | <!-- const:K22_MINA_N -->2118108<!-- /const --> | <!-- const:K22_CNT -->0<!-- /const --> | <!-- const:K22_FIRST -->0<!-- /const --> | <!-- const:K22_MAXB -->95<!-- /const --> | <!-- const:K22_MAXB_N -->7724831310<!-- /const --> |
| 23 | <!-- const:K23_MINA -->23<!-- /const --> | <!-- const:K23_MINA_N -->2118108<!-- /const --> | <!-- const:K23_CNT -->1<!-- /const --> | <!-- const:K23_FIRST -->2118108<!-- /const --> | <!-- const:K23_MAXB -->99<!-- /const --> | <!-- const:K23_MAXB_N -->7771267994<!-- /const --> |
| 24 | <!-- const:K24_MINA -->25<!-- /const --> | <!-- const:K24_MINA_N -->2118107<!-- /const --> | <!-- const:K24_CNT -->0<!-- /const --> | <!-- const:K24_FIRST -->0<!-- /const --> | <!-- const:K24_MAXB -->102<!-- /const --> | <!-- const:K24_MAXB_N -->7724831308<!-- /const --> |
| 25 | <!-- const:K25_MINA -->26<!-- /const --> | <!-- const:K25_MINA_N -->2118108<!-- /const --> | <!-- const:K25_CNT -->0<!-- /const --> | <!-- const:K25_FIRST -->0<!-- /const --> | <!-- const:K25_MAXB -->107<!-- /const --> | <!-- const:K25_MAXB_N -->8345389546<!-- /const --> |
| 26 | <!-- const:K26_MINA -->28<!-- /const --> | <!-- const:K26_MINA_N -->1187000<!-- /const --> | <!-- const:K26_CNT -->0<!-- /const --> | <!-- const:K26_FIRST -->0<!-- /const --> | <!-- const:K26_MAXB -->110<!-- /const --> | <!-- const:K26_MAXB_N -->8345389545<!-- /const --> |
| 27 | <!-- const:K27_MINA -->29<!-- /const --> | <!-- const:K27_MINA_N -->1187000<!-- /const --> | <!-- const:K27_CNT -->0<!-- /const --> | <!-- const:K27_FIRST -->0<!-- /const --> | <!-- const:K27_MAXB -->113<!-- /const --> | <!-- const:K27_MAXB_N -->7273490184<!-- /const --> |
| 28 | <!-- const:K28_MINA -->30<!-- /const --> | <!-- const:K28_MINA_N -->1462500<!-- /const --> | <!-- const:K28_CNT -->0<!-- /const --> | <!-- const:K28_FIRST -->0<!-- /const --> | <!-- const:K28_MAXB -->117<!-- /const --> | <!-- const:K28_MAXB_N -->9606724500<!-- /const --> |
| 29 | <!-- const:K29_MINA -->31<!-- /const --> | <!-- const:K29_MINA_N -->1462500<!-- /const --> | <!-- const:K29_CNT -->0<!-- /const --> | <!-- const:K29_FIRST -->0<!-- /const --> | <!-- const:K29_MAXB -->120<!-- /const --> | <!-- const:K29_MAXB_N -->4335371544<!-- /const --> |
| 30 | <!-- const:K30_MINA -->32<!-- /const --> | <!-- const:K30_MINA_N -->2980465<!-- /const --> | <!-- const:K30_CNT -->0<!-- /const --> | <!-- const:K30_FIRST -->0<!-- /const --> | <!-- const:K30_MAXB -->124<!-- /const --> | <!-- const:K30_MAXB_N -->7239492624<!-- /const --> |
| 31 | <!-- const:K31_MINA -->33<!-- /const --> | <!-- const:K31_MINA_N -->1254527<!-- /const --> | <!-- const:K31_CNT -->0<!-- /const --> | <!-- const:K31_FIRST -->0<!-- /const --> | <!-- const:K31_MAXB -->128<!-- /const --> | <!-- const:K31_MAXB_N -->7363192302<!-- /const --> |
| 32 | <!-- const:K32_MINA -->34<!-- /const --> | <!-- const:K32_MINA_N -->1254527<!-- /const --> | <!-- const:K32_CNT -->0<!-- /const --> | <!-- const:K32_FIRST -->0<!-- /const --> | <!-- const:K32_MAXB -->132<!-- /const --> | <!-- const:K32_MAXB_N -->7363192302<!-- /const --> |
| 33 | <!-- const:K33_MINA -->36<!-- /const --> | <!-- const:K33_MINA_N -->1133453<!-- /const --> | <!-- const:K33_CNT -->0<!-- /const --> | <!-- const:K33_FIRST -->0<!-- /const --> | <!-- const:K33_MAXB -->136<!-- /const --> | <!-- const:K33_MAXB_N -->8332732358<!-- /const --> |
| 34 | <!-- const:K34_MINA -->37<!-- /const --> | <!-- const:K34_MINA_N -->1411181<!-- /const --> | <!-- const:K34_CNT -->0<!-- /const --> | <!-- const:K34_FIRST -->0<!-- /const --> | <!-- const:K34_MAXB -->139<!-- /const --> | <!-- const:K34_MAXB_N -->7363192302<!-- /const --> |
| 35 | <!-- const:K35_MINA -->38<!-- /const --> | <!-- const:K35_MINA_N -->1411181<!-- /const --> | <!-- const:K35_CNT -->0<!-- /const --> | <!-- const:K35_FIRST -->0<!-- /const --> | <!-- const:K35_MAXB -->142<!-- /const --> | <!-- const:K35_MAXB_N -->6614408162<!-- /const --> |
| 36 | <!-- const:K36_MINA -->40<!-- /const --> | <!-- const:K36_MINA_N -->1030736<!-- /const --> | <!-- const:K36_CNT -->0<!-- /const --> | <!-- const:K36_FIRST -->0<!-- /const --> | <!-- const:K36_MAXB -->146<!-- /const --> | <!-- const:K36_MAXB_N -->7363192302<!-- /const --> |
| 37 | <!-- const:K37_MINA -->40<!-- /const --> | <!-- const:K37_MINA_N -->1832188<!-- /const --> | <!-- const:K37_CNT -->0<!-- /const --> | <!-- const:K37_FIRST -->0<!-- /const --> | <!-- const:K37_MAXB -->152<!-- /const --> | <!-- const:K37_MAXB_N -->9969244854<!-- /const --> |
| 38 | <!-- const:K38_MINA -->42<!-- /const --> | <!-- const:K38_MINA_N -->1030736<!-- /const --> | <!-- const:K38_CNT -->0<!-- /const --> | <!-- const:K38_FIRST -->0<!-- /const --> | <!-- const:K38_MAXB -->155<!-- /const --> | <!-- const:K38_MAXB_N -->9969244853<!-- /const --> |
| 39 | <!-- const:K39_MINA -->43<!-- /const --> | <!-- const:K39_MINA_N -->1065309<!-- /const --> | <!-- const:K39_CNT -->0<!-- /const --> | <!-- const:K39_FIRST -->0<!-- /const --> | <!-- const:K39_MAXB -->159<!-- /const --> | <!-- const:K39_MAXB_N -->9969244852<!-- /const --> |
| 40 | <!-- const:K40_MINA -->44<!-- /const --> | <!-- const:K40_MINA_N -->1091230<!-- /const --> | <!-- const:K40_CNT -->0<!-- /const --> | <!-- const:K40_FIRST -->0<!-- /const --> | <!-- const:K40_MAXB -->163<!-- /const --> | <!-- const:K40_MAXB_N -->9969244851<!-- /const --> |

Per-decade tables for $[10^6, 10^7)$, $[10^7, 10^8)$, $[10^8, 10^9)$, and $[10^9, 10^{10})$ are in
`results/census_1e10_stats.txt`, and all <!-- const:RARE_HITS_TOTAL -->47<!-- /const --> rare hits
with $k \ge 14$ are listed in `results/census_1e10_hits.txt`.

## Two completely independent implementations

Both programs compute all four decade blocks and the combined table for $1 \le k \le 40$, plus the
complete sorted list of rare hits $A_k(n) \le k$ ($k \ge 14$), and agree **byte for byte**:

* **Method A (`sieve_log_a.c`) — division-free $\log_2$-sum segmented sieve + bucketed prefix-sum
  chunked scan.** Sieves primes and prime powers up to $\sqrt{N + 40}$, accumulating scaled
  $\lfloor 1024 \log_2 p + \frac12\rfloor$ to detect any residual prime factor $> \sqrt{N+40}$
  with an explicit ambiguity guard (`diff` must stay outside $(250, 18000)$). Computes 13 prime-step
  prefix-sum arrays and scans in chunks of 1,024. Runtime on 2 x86-64 cores:
  <!-- const:SECONDS_A -->97.1<!-- /const --> s.
* **Method B (`sieve_div_b.c`) — exact 64-bit 2-adic divide-out sieve + direct rolling windows.**
  Uses zero floating point and zero logarithms: shifts out powers of $2$, divides out every odd
  prime power $p^e$ exactly via its 2-adic inverse $p^{-1} \bmod 2^{64}$, checks `rem[i] > 1`, and
  maintains direct rolling-window sums for each $k = 1, \dots, 40$. Runtime on 2 x86-64 cores:
  <!-- const:SECONDS_B -->224.85<!-- /const --> s.

SHA-256 of `results/census_1e10_stats.txt`: `<!-- const:STATS_FILE_SHA256 -->8528aa4b3dc116813241c59db965da5368be9fcd0db757994f7ea6e0238bb5c9<!-- /const -->`.
SHA-256 of `results/census_1e10_hits.txt`: `<!-- const:HITS_FILE_SHA256 -->71561b867682d46e0943badc5f875dfa5fd1b1b32f149d6d24baf9507e13e4e8<!-- /const -->`.

## Baseline reproduced & deterministic verification

* **December 2026 census** (David Balsa, `davidbp87-droid/erdos-890-large-prime-factors-census`):
  all **90 per-decade rows** ($[10^6, 10^7)$, $[10^7, 10^8)$, $[10^8, 10^9)$ for $1 \le k \le 30$)
  are reproduced identically (stored in `baseline/david_balsa_1e9.log`), and the top decade
  $[10^8, 10^9)$ is now independently dual-verified as well.

Python 3.9+ standard library only (< 1 s):

```sh
./verify.sh                     # full verification + 6-case planted-fault self-test
python3 verify.py               # check digests, 90 baseline rows, all witnesses & 3rd Python sieve
python3 verify.py --self-test   # 6 planted faults rejected (exit 10 + VIOLATION:), control CONTROL_OK
```

`verify.py` verifies all SHA-256 digests, checks all 90 baseline rows, directly factors from scratch
every one of the <!-- const:WITNESS_CHECKS -->388<!-- /const --> decade witnesses (`minA_n`,
`first_A_le_k`, `maxB_n`) and all <!-- const:RARE_HITS_TOTAL -->47<!-- /const --> rare hits, checks
that the combined table equals the exact merge of all four decades, and runs a third independent
pure-Python sieve over $[10^6, 1.05\cdot 10^6)$.

## Reproduce

```sh
sh run_batch.sh   # compiles and runs Method A & Method B over [10^6, 10^10), compares byte-for-byte
```

## Prior work and credits

* David Balsa, [erdos-890-large-prime-factors-census](https://github.com/davidbp87-droid/erdos-890-large-prime-factors-census)
  (2026-12-24): exact census over $10^6 \le n < 10^9$, $1 \le k \le 30$ (baseline reproduced here).
* The [erdosproblemaday.com working report on #890](https://erdosproblemaday.com/report/890)
  (2026-07-27): earlier scan over $5{,}000{,}001 \le n \le 10^7$, $k \le 20$.

## Licence

MIT (see `LICENCE`).
