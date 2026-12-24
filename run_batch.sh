#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p results
gcc -O3 -march=native -std=c11 -fopenmp -o sieve_log_a sieve_log_a.c -lm
gcc -O3 -march=native -std=c11 -fopenmp -o sieve_div_b sieve_div_b.c -lm
./sieve_log_a 10000000000 14 results/method_a_1e10
./sieve_div_b 10000000000 14 results/method_b_1e10
cmp results/method_a_1e10_stats.txt results/method_b_1e10_stats.txt
cmp results/method_a_1e10_hits.txt results/method_b_1e10_hits.txt
echo "methods A and B agree byte for byte over [10^6, 10^10), k <= 40"
