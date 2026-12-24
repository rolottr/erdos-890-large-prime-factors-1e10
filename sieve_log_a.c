#define _GNU_SOURCE
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/*
 * Erdos #890 - Method A: Division-free log2-sum segmented sieve +
 * bucketed prefix-sum AVX-vectorizable window scan.
 *
 * Computes exact per-decade and combined statistics over [START, END)
 * for 1 <= k <= KMAX:
 *   A_k(n) = sum_{i=0}^{k-1} omega_k(n+i),  omega_k(m) = #{p > k : p | m}
 *   B_k(n) = sum_{i=0}^{k-1} omega(n+i)
 */

#define KMAX 40
#define SEG_SIZE (1 << 18)   /* 262144 */
#define CHUNK 1024

static const int SMALL_P[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
/* 13 buckets: b=0 is omega (all primes, also A_1); b=1..12 exclude primes <= SMALL_P[b-1] */
#define NBUCKETS 13

static int bucket_of_k(int k) {
    int b = 0;
    for (int i = 0; i < 12; i++) {
        if (SMALL_P[i] <= k) b = i + 1;
    }
    return b;
}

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
    uint16_t w;
} PrimeW;

static PrimeW *build_primes(uint64_t limit, int *out_n) {
    uint8_t *is_comp = calloc(limit + 1, 1);
    if (!is_comp) abort();
    for (uint64_t i = 2; i * i <= limit; i++) {
        if (!is_comp[i]) {
            for (uint64_t j = i * i; j <= limit; j += i) is_comp[j] = 1;
        }
    }
    int cnt = 0;
    for (uint64_t i = 2; i <= limit; i++) if (!is_comp[i]) cnt++;
    PrimeW *arr = malloc((size_t)cnt * sizeof(PrimeW));
    if (!arr) abort();
    int idx = 0;
    for (uint64_t i = 2; i <= limit; i++) {
        if (!is_comp[i]) {
            arr[idx].p = (uint32_t)i;
            arr[idx].w = (uint16_t)llround(1024.0 * log2((double)i));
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

/* Precomputed popcount of (mask & tail_mask[b]) for 12-bit mask */
static uint8_t POP_TAB[NBUCKETS][4096];

static void init_tables(void) {
    for (int b = 0; b < NBUCKETS; b++) {
        int tail = (~((1 << b) - 1)) & 4095;
        for (int m = 0; m < 4096; m++) {
            POP_TAB[b][m] = (uint8_t)__builtin_popcount(m & tail);
        }
    }
}

static void process_range(uint64_t range_lo, uint64_t range_hi,
                          const PrimeW *primes, int nprimes,
                          uint64_t p_limit, int rare_k_min,
                          RangeStats *out_stats, HitList *out_hits) {
    init_stats(out_stats);
    uint64_t total_len = range_hi - range_lo;
    uint64_t nsegs = (total_len + SEG_SIZE - 1) / SEG_SIZE;
    int b_of_k[KMAX + 1];
    for (int k = 1; k <= KMAX; k++) b_of_k[k] = bucket_of_k(k);

    int nthreads = omp_get_max_threads();
    RangeStats *tstats = malloc((size_t)nthreads * sizeof(RangeStats));
    HitList *thits = calloc((size_t)nthreads, sizeof(HitList));
    for (int t = 0; t < nthreads; t++) init_stats(&tstats[t]);

    /* Minimum log2 of any prime > p_limit */
    int thresh_lo = 250;
    int thresh_hi = (int)floor(1024.0 * log2((double)(p_limit + 1))) - 250;
    int thresh_mid = thresh_hi / 2;
    if (thresh_hi <= 1000) {
        fprintf(stderr, "p_limit too small for log threshold!\n");
        abort();
    }

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        RangeStats *ls = &tstats[tid];
        HitList *lh = &thits[tid];

        const int BUF = SEG_SIZE + KMAX + 16;
        uint16_t *log_acc = aligned_alloc(64, (size_t)BUF * sizeof(uint16_t));
        uint8_t  *omega_big = aligned_alloc(64, (size_t)BUF * sizeof(uint8_t));
        uint16_t *smask = aligned_alloc(64, (size_t)BUF * sizeof(uint16_t));
        uint32_t *P[NBUCKETS];
        for (int b = 0; b < NBUCKETS; b++) {
            P[b] = aligned_alloc(64, (size_t)(BUF + 16) * sizeof(uint32_t));
        }

        #pragma omp for schedule(dynamic, 4)
        for (uint64_t s = 0; s < nsegs; s++) {
            uint64_t L = range_lo + s * SEG_SIZE;
            uint64_t R_end = L + SEG_SIZE;
            if (R_end > range_hi) R_end = range_hi;
            int slen = (int)(R_end - L);
            int ext = slen + KMAX - 1;  /* need values for L .. R_end + KMAX - 2 */
            uint64_t R_ext = L + (uint64_t)ext;

            memset(log_acc, 0, (size_t)ext * sizeof(uint16_t));
            memset(omega_big, 0, (size_t)ext * sizeof(uint8_t));
            memset(smask, 0, (size_t)ext * sizeof(uint16_t));

            /* Sieve primes <= 37 (first 12 primes) */
            for (int pi = 0; pi < 12 && pi < nprimes; pi++) {
                uint64_t p = primes[pi].p;
                uint16_t w = primes[pi].w;
                uint16_t bit = (uint16_t)(1u << pi);
                uint64_t start = ((L + p - 1) / p) * p - L;
                for (uint64_t j = start; j < (uint64_t)ext; j += p) {
                    smask[j] |= bit;
                    log_acc[j] += w;
                }
                uint64_t pe = p * p;
                while (pe < R_ext) {
                    uint64_t st2 = ((L + pe - 1) / pe) * pe - L;
                    for (uint64_t j = st2; j < (uint64_t)ext; j += pe) {
                        log_acc[j] += w;
                    }
                    if (pe > R_ext / p) break;
                    pe *= p;
                }
            }

            /* Sieve primes 41 .. p_limit */
            for (int pi = 12; pi < nprimes; pi++) {
                uint64_t p = primes[pi].p;
                if (p > p_limit) break;
                uint16_t w = primes[pi].w;
                uint64_t start = ((L + p - 1) / p) * p - L;
                for (uint64_t j = start; j < (uint64_t)ext; j += p) {
                    omega_big[j]++;
                    log_acc[j] += w;
                }
                if (p <= 1000000ULL && p * p < R_ext) {
                    uint64_t pe = p * p;
                    while (pe < R_ext) {
                        uint64_t st2 = ((L + pe - 1) / pe) * pe - L;
                        for (uint64_t j = st2; j < (uint64_t)ext; j += pe) {
                            log_acc[j] += w;
                        }
                        if (pe > R_ext / p) break;
                        pe *= p;
                    }
                }
            }

            /* Detect any remaining prime factor > p_limit using exact log2 gap */
            double lm0 = 1024.0 * log2((double)L);
            double lm1 = 1024.0 * log2((double)(R_ext - 1));
            double slope = (ext > 1) ? (lm1 - lm0) / (double)(ext - 1) : 0.0;
            for (int i = 0; i < ext; i++) {
                int lm = (int)(lm0 + slope * (double)i + 0.5);
                int diff = lm - (int)log_acc[i];
                if (diff > thresh_mid) {
                    if (diff < thresh_hi) {
                        /* Fallback exact verification if ever close (should never happen) */
                        fprintf(stderr, "AMBIGUOUS LOG DIFF=%d at m=%llu\n", diff, (unsigned long long)(L + i));
                        abort();
                    }
                    omega_big[i]++;
                } else if (diff > thresh_lo) {
                    fprintf(stderr, "AMBIGUOUS LOG DIFF=%d at m=%llu\n", diff, (unsigned long long)(L + i));
                    abort();
                }
            }

            /* Build prefix sums for all 13 buckets */
            for (int b = 0; b < NBUCKETS; b++) P[b][0] = 0;
            for (int i = 0; i < ext; i++) {
                uint32_t ob = omega_big[i];
                uint16_t sm = smask[i];
                for (int b = 0; b < NBUCKETS; b++) {
                    P[b][i + 1] = P[b][i] + ob + POP_TAB[b][sm];
                }
            }

            /* Scan each k in chunks for fast auto-vectorized min/max */
            const uint32_t *pb = P[0];
            for (int k = 1; k <= KMAX; k++) {
                const uint32_t *pa = P[b_of_k[k]];
                StatK *sk = &ls->s[k];
                int cur_minA = sk->minA;
                int cur_maxB = sk->maxB;

                for (int c0 = 0; c0 < slen; c0 += CHUNK) {
                    int c1 = c0 + CHUNK;
                    if (c1 > slen) c1 = slen;

                    /* Vectorizable maxB check */
                    uint32_t cmaxB = 0;
                    for (int i = c0; i < c1; i++) {
                        uint32_t v = pb[i + k] - pb[i];
                        if (v > cmaxB) cmaxB = v;
                    }
                    if ((int)cmaxB >= cur_maxB) {
                        for (int i = c0; i < c1; i++) {
                            int v = (int)(pb[i + k] - pb[i]);
                            if (v > cur_maxB || (v == cur_maxB && (L + i) < sk->maxB_n)) {
                                cur_maxB = v;
                                sk->maxB = v;
                                sk->maxB_n = L + i;
                            }
                        }
                    }

                    /* Vectorizable minA check */
                    uint32_t cminA = 1000000000u;
                    for (int i = c0; i < c1; i++) {
                        uint32_t v = pa[i + k] - pa[i];
                        if (v < cminA) cminA = v;
                    }
                    if ((int)cminA <= k || (int)cminA <= cur_minA) {
                        for (int i = c0; i < c1; i++) {
                            int v = (int)(pa[i + k] - pa[i]);
                            uint64_t n = L + i;
                            if (v < cur_minA || (v == cur_minA && n < sk->minA_n)) {
                                cur_minA = v;
                                sk->minA = v;
                                sk->minA_n = n;
                            }
                            if (v <= k) {
                                sk->cnt_le++;
                                if (!sk->first_le || n < sk->first_le) sk->first_le = n;
                                if (k >= rare_k_min) push_hit(lh, k, n, v);
                            }
                        }
                    }
                }
            }
        }

        free(log_acc);
        free(omega_big);
        free(smask);
        for (int b = 0; b < NBUCKETS; b++) free(P[b]);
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

    /* Choose p_limit = floor(sqrt(N_END + KMAX)) + 10, at least 40000 for big log gap */
    uint64_t p_limit = (uint64_t)sqrt((double)(N_END + KMAX)) + 10;
    if (p_limit < 40000) p_limit = 40000;
    int nprimes = 0;
    PrimeW *primes = build_primes(p_limit, &nprimes);

    char stats_path[512], hits_path[512];
    snprintf(stats_path, sizeof(stats_path), "%s_stats.txt", prefix);
    snprintf(hits_path, sizeof(hits_path), "%s_hits.txt", prefix);
    FILE *fs = fopen(stats_path, "w");
    FILE *fh = fopen(hits_path, "w");
    if (!fs || !fh) abort();

    RangeStats combined;
    init_stats(&combined);
    HitList all_hits = {0};

    /* Process per decade: [10^6, 10^7), [10^7, 10^8), ... up to N_END */
    uint64_t lo = 1000000ULL;
    while (lo < N_END) {
        uint64_t hi = lo * 10ULL;
        if (hi > N_END) hi = N_END;
        RangeStats dec;
        double td0 = omp_get_wtime();
        process_range(lo, hi, primes, nprimes, p_limit, rare_k_min, &dec, &all_hits);
        double td1 = omp_get_wtime();
        char label[64];
        snprintf(label, sizeof(label), "decade_%llu_%llu", (unsigned long long)lo, (unsigned long long)hi);
        write_stats_block(fs, label, lo, hi, &dec);
        merge_stats(&combined, &dec);
        fprintf(stderr, "[A] %s done in %.2fs\n", label, td1 - td0);
        lo = hi;
    }
    write_stats_block(fs, "combined", 1000000ULL, N_END, &combined);

    qsort(all_hits.arr, all_hits.len, sizeof(RareHit), cmp_hit);
    for (size_t i = 0; i < all_hits.len; i++) {
        fprintf(fh, "%d %llu %d\n", all_hits.arr[i].k, (unsigned long long)all_hits.arr[i].n, all_hits.arr[i].a);
    }

    double t1 = omp_get_wtime();
    fprintf(stderr, "[A] TOTAL N_END=%llu KMAX=%d rare_hits=%zu time=%.2fs\n",
            (unsigned long long)N_END, KMAX, all_hits.len, t1 - t0);

    fclose(fs);
    fclose(fh);
    free(all_hits.arr);
    free(primes);
    return 0;
}
