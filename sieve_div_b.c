#define _GNU_SOURCE
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * Erdos #890 - Method B: Exact 64-bit cofactor divide-out segmented sieve
 * (zero floating point, zero logarithms) + direct rolling-window scan.
 *
 * Completely independent arithmetic and sliding-window logic from Method A;
 * outputs the exact same file format for byte-for-byte comparison.
 */

#define KMAX 40
#define SEG_SIZE (1 << 17)   /* 131072: fits rem[] (1 MB) in L2/L3 cache */

static const int SMALL_P[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};

typedef struct {
    int minA;
    uint64_t minA_n;
    uint64_t cnt_le;
    uint64_t first_le;
    int maxB;
    uint64_t maxB_n;
} StatK;

typedef struct {
    StatK s[KMAX + 1];
} RangeStats;

static void init_stats(RangeStats *st) {
    for (int k = 1; k <= KMAX; k++) {
        st->s[k].minA = 1000000000;
        st->s[k].minA_n = 0;
        st->s[k].cnt_le = 0;
        st->s[k].first_le = 0;
        st->s[k].maxB = -1;
        st->s[k].maxB_n = 0;
    }
}

static void merge_stats(RangeStats *dst, const RangeStats *src) {
    for (int k = 1; k <= KMAX; k++) {
        const StatK *b = &src->s[k];
        StatK *a = &dst->s[k];
        if (b->minA < a->minA || (b->minA == a->minA && b->minA_n && (!a->minA_n || b->minA_n < a->minA_n))) {
            a->minA = b->minA;
            a->minA_n = b->minA_n;
        }
        a->cnt_le += b->cnt_le;
        if (b->first_le && (!a->first_le || b->first_le < a->first_le)) {
            a->first_le = b->first_le;
        }
        if (b->maxB > a->maxB || (b->maxB == a->maxB && b->maxB_n && (!a->maxB_n || b->maxB_n < a->maxB_n))) {
            a->maxB = b->maxB;
            a->maxB_n = b->maxB_n;
        }
    }
}

typedef struct {
    uint32_t p;
    uint64_t inv;   /* Barrett/exact odd-prime modular inverse or reciprocal */
    int is_odd;
} PrimeDiv;

/* 2-adic inverse of odd p mod 2^64: p * inv == 1 (mod 2^64).
 * Since p divides rem[j] whenever we step by p, multiplying by inv gives EXACT rem[j]/p! */
static uint64_t inv_mod64(uint64_t p) {
    uint64_t x = p;
    for (int i = 0; i < 6; i++) x *= 2ULL - p * x;
    return x;
}

static PrimeDiv *build_primes(uint64_t limit, int *out_n) {
    uint8_t *is_comp = calloc(limit + 1, 1);
    if (!is_comp) abort();
    for (uint64_t i = 2; i * i <= limit; i++) {
        if (!is_comp[i]) {
            for (uint64_t j = i * i; j <= limit; j += i) is_comp[j] = 1;
        }
    }
    int cnt = 0;
    for (uint64_t i = 2; i <= limit; i++) if (!is_comp[i]) cnt++;
    PrimeDiv *arr = malloc((size_t)cnt * sizeof(PrimeDiv));
    if (!arr) abort();
    int idx = 0;
    for (uint64_t i = 2; i <= limit; i++) {
        if (!is_comp[i]) {
            arr[idx].p = (uint32_t)i;
            arr[idx].is_odd = (i & 1) ? 1 : 0;
            arr[idx].inv = (i & 1) ? inv_mod64(i) : 0;
            idx++;
        }
    }
    free(is_comp);
    *out_n = cnt;
    return arr;
}

typedef struct {
    int k;
    uint64_t n;
    int a;
} RareHit;

typedef struct {
    RareHit *arr;
    size_t len;
    size_t cap;
} HitList;

static void push_hit(HitList *hl, int k, uint64_t n, int a) {
    if (hl->len == hl->cap) {
        hl->cap = hl->cap ? hl->cap * 2 : 1024;
        hl->arr = realloc(hl->arr, hl->cap * sizeof(RareHit));
        if (!hl->arr) abort();
    }
    hl->arr[hl->len++] = (RareHit){k, n, a};
}

static int cmp_hit(const void *pa, const void *pb) {
    const RareHit *a = pa, *b = pb;
    if (a->k != b->k) return a->k - b->k;
    if (a->n < b->n) return -1;
    if (a->n > b->n) return 1;
    return 0;
}

static uint8_t POP_SMALL[KMAX + 1][4096];

static void init_tables(void) {
    for (int k = 1; k <= KMAX; k++) {
        int mask = 0;
        for (int i = 0; i < 12; i++) {
            if (SMALL_P[i] > k) mask |= (1 << i);
        }
        for (int m = 0; m < 4096; m++) {
            POP_SMALL[k][m] = (uint8_t)__builtin_popcount(m & mask);
        }
    }
}

static void process_range(uint64_t range_lo, uint64_t range_hi,
                          const PrimeDiv *primes, int nprimes,
                          int rare_k_min,
                          RangeStats *out_stats, HitList *out_hits) {
    init_stats(out_stats);
    uint64_t total_len = range_hi - range_lo;
    uint64_t nsegs = (total_len + SEG_SIZE - 1) / SEG_SIZE;

    int nthreads = omp_get_max_threads();
    RangeStats *tstats = malloc((size_t)nthreads * sizeof(RangeStats));
    HitList *thits = calloc((size_t)nthreads, sizeof(HitList));
    for (int t = 0; t < nthreads; t++) init_stats(&tstats[t]);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        RangeStats *ls = &tstats[tid];
        HitList *lh = &thits[tid];

        const int BUF = SEG_SIZE + KMAX + 16;
        uint64_t *rem = malloc((size_t)BUF * sizeof(uint64_t));
        uint8_t  *omega_big = malloc((size_t)BUF * sizeof(uint8_t));
        uint16_t *smask = malloc((size_t)BUF * sizeof(uint16_t));
        uint8_t  *om_all = malloc((size_t)BUF * sizeof(uint8_t));
        if (!rem || !omega_big || !smask || !om_all) abort();

        #pragma omp for schedule(dynamic, 4)
        for (uint64_t s = 0; s < nsegs; s++) {
            uint64_t L = range_lo + s * SEG_SIZE;
            uint64_t R_end = L + SEG_SIZE;
            if (R_end > range_hi) R_end = range_hi;
            int slen = (int)(R_end - L);
            int ext = slen + KMAX - 1;
            uint64_t R_ext = L + (uint64_t)ext;

            for (int i = 0; i < ext; i++) {
                uint64_t m = L + (uint64_t)i;
                int tz = __builtin_ctzll(m);
                rem[i] = m >> tz;
                smask[i] = (tz > 0) ? 1u : 0u;
                omega_big[i] = 0;
            }

            /* Odd primes <= 37 (indices 1..11) */
            for (int pi = 1; pi < 12 && pi < nprimes; pi++) {
                uint64_t p = primes[pi].p;
                uint64_t inv = primes[pi].inv;
                uint16_t bit = (uint16_t)(1u << pi);
                uint64_t start = ((L + p - 1) / p) * p - L;
                for (uint64_t j = start; j < (uint64_t)ext; j += p) {
                    smask[j] |= bit;
                    rem[j] *= inv;
                }
                uint64_t pe = p * p;
                while (pe < R_ext) {
                    uint64_t st2 = ((L + pe - 1) / pe) * pe - L;
                    for (uint64_t j = st2; j < (uint64_t)ext; j += pe) {
                        rem[j] *= inv;
                    }
                    if (pe > R_ext / p) break;
                    pe *= p;
                }
            }

            /* Primes >= 41 up to sqrt(R_ext) */
            uint64_t p_cut = (uint64_t)sqrt((double)R_ext) + 1;
            for (int pi = 12; pi < nprimes; pi++) {
                uint64_t p = primes[pi].p;
                if (p > p_cut) break;
                uint64_t inv = primes[pi].inv;
                uint64_t start = ((L + p - 1) / p) * p - L;
                for (uint64_t j = start; j < (uint64_t)ext; j += p) {
                    omega_big[j]++;
                    rem[j] *= inv;
                }
                if (p <= 1000000ULL && p * p < R_ext) {
                    uint64_t pe = p * p;
                    while (pe < R_ext) {
                        uint64_t st2 = ((L + pe - 1) / pe) * pe - L;
                        for (uint64_t j = st2; j < (uint64_t)ext; j += pe) {
                            rem[j] *= inv;
                        }
                        if (pe > R_ext / p) break;
                        pe *= p;
                    }
                }
            }

            for (int i = 0; i < ext; i++) {
                if (rem[i] > 1) omega_big[i]++;
                om_all[i] = omega_big[i] + (uint8_t)__builtin_popcount(smask[i]);
            }

            /* Independent direct rolling-window computation per k */
            for (int k = 1; k <= KMAX; k++) {
                const uint8_t *ptab = POP_SMALL[k];
                StatK *sk = &ls->s[k];
                int winA = 0, winB = 0;
                for (int i = 0; i < k; i++) {
                    winA += (int)omega_big[i] + (int)ptab[smask[i]];
                    winB += (int)om_all[i];
                }
                int cur_minA = sk->minA;
                int cur_maxB = sk->maxB;
                for (int i = 0; i < slen; i++) {
                    uint64_t n = L + (uint64_t)i;
                    if (winA < cur_minA || (winA == cur_minA && n < sk->minA_n)) {
                        cur_minA = winA;
                        sk->minA = winA;
                        sk->minA_n = n;
                    }
                    if (winA <= k) {
                        sk->cnt_le++;
                        if (!sk->first_le || n < sk->first_le) sk->first_le = n;
                        if (k >= rare_k_min) push_hit(lh, k, n, winA);
                    }
                    if (winB > cur_maxB || (winB == cur_maxB && n < sk->maxB_n)) {
                        cur_maxB = winB;
                        sk->maxB = winB;
                        sk->maxB_n = n;
                    }
                    if (i + 1 < slen) {
                        winA += ((int)omega_big[i + k] + (int)ptab[smask[i + k]])
                              - ((int)omega_big[i]     + (int)ptab[smask[i]]);
                        winB += (int)om_all[i + k] - (int)om_all[i];
                    }
                }
            }
        }

        free(rem);
        free(omega_big);
        free(smask);
        free(om_all);
    }

    for (int t = 0; t < nthreads; t++) {
        merge_stats(out_stats, &tstats[t]);
        for (size_t i = 0; i < thits[t].len; i++) {
            push_hit(out_hits, thits[t].arr[i].k, thits[t].arr[i].n, thits[t].arr[i].a);
        }
        free(thits[t].arr);
    }
    free(tstats);
    free(thits);
}

static void write_stats_block(FILE *fp, const char *label, uint64_t lo, uint64_t hi, const RangeStats *st) {
    fprintf(fp, "BLOCK %s lo=%llu hi=%llu\n", label, (unsigned long long)lo, (unsigned long long)hi);
    for (int k = 1; k <= KMAX; k++) {
        const StatK *s = &st->s[k];
        fprintf(fp, "%d %d %llu %llu %llu %d %llu\n",
                k, s->minA, (unsigned long long)s->minA_n,
                (unsigned long long)s->cnt_le, (unsigned long long)s->first_le,
                s->maxB, (unsigned long long)s->maxB_n);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <N_END> <RARE_K_MIN> <OUT_PREFIX>\n", argv[0]);
        return 1;
    }
    uint64_t N_END = strtoull(argv[1], NULL, 10);
    int rare_k_min = atoi(argv[2]);
    const char *prefix = argv[3];

    double t0 = omp_get_wtime();
    init_tables();

    uint64_t p_limit = (uint64_t)sqrt((double)(N_END + KMAX)) + 10;
    int nprimes = 0;
    PrimeDiv *primes = build_primes(p_limit, &nprimes);

    char stats_path[512], hits_path[512];
    snprintf(stats_path, sizeof(stats_path), "%s_stats.txt", prefix);
    snprintf(hits_path, sizeof(hits_path), "%s_hits.txt", prefix);
    FILE *fs = fopen(stats_path, "w");
    FILE *fh = fopen(hits_path, "w");
    if (!fs || !fh) abort();

    RangeStats combined;
    init_stats(&combined);
    HitList all_hits = {0};

    uint64_t lo = 1000000ULL;
    while (lo < N_END) {
        uint64_t hi = lo * 10ULL;
        if (hi > N_END) hi = N_END;
        RangeStats dec;
        double td0 = omp_get_wtime();
        process_range(lo, hi, primes, nprimes, rare_k_min, &dec, &all_hits);
        double td1 = omp_get_wtime();
        char label[64];
        snprintf(label, sizeof(label), "decade_%llu_%llu", (unsigned long long)lo, (unsigned long long)hi);
        write_stats_block(fs, label, lo, hi, &dec);
        merge_stats(&combined, &dec);
        fprintf(stderr, "[B] %s done in %.2fs\n", label, td1 - td0);
        lo = hi;
    }
    write_stats_block(fs, "combined", 1000000ULL, N_END, &combined);

    qsort(all_hits.arr, all_hits.len, sizeof(RareHit), cmp_hit);
    for (size_t i = 0; i < all_hits.len; i++) {
        fprintf(fh, "%d %llu %d\n", all_hits.arr[i].k, (unsigned long long)all_hits.arr[i].n, all_hits.arr[i].a);
    }

    double t1 = omp_get_wtime();
    fprintf(stderr, "[B] TOTAL N_END=%llu KMAX=%d rare_hits=%zu time=%.2fs\n",
            (unsigned long long)N_END, KMAX, all_hits.len, t1 - t0);

    fclose(fs);
    fclose(fh);
    free(all_hits.arr);
    free(primes);
    return 0;
}
