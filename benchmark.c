
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>

#include "Word.h"
#include "implementation.h"
#include "welch_berlekamp.h"
#include "optimised_decoder.h"
#include "finite_field_arithmetic.h"

static int check_result(struct Word a, struct Word b)
{
    if (a.elts == NULL || a.size != b.size)
        return 0;

    for (int i = 0; i < a.size; i++) {
        if (a.elts[i] != b.elts[i])
            return 0;
    }

    return 1;
}

static void benchmark_case(int N, int n, uint32_t p, ff_elem alpha)
{
    int t = (N - n) / 2;

    printf("\n====================================\n");
    printf("N = %d, n = %d, p = %u\n", N, n, p);
    printf("Maximum correctable errors = %d\n", t);
    printf("====================================\n");

    struct Word points = new_word(N);
    struct Word original = new_word(n);

    for (int i = 0; i < N; i++)
        points.elts[i] = ff_pow(alpha, i, p);

    for (int i = 0; i < n; i++)
        original.elts[i] = (i * 7 + 3) % p;

    struct Word encoded = codeword(original, points, p);
    struct Word received = new_word(N);

    for (int i = 0; i < N; i++)
        received.elts[i] = encoded.elts[i];

    /* Introduce t errors. */
    for (int i = 0; i < t; i++)
        received.elts[i] = ff_add(received.elts[i], i + 1, p);

    clock_t start, end;
    double elapsed;

    /* Standard Welch-Berlekamp decoder */
    start = clock();

    struct Word standard = welch_berlekamp(
        received, points, n, p
    );

    end = clock();

    elapsed = (double)(end - start) / CLOCKS_PER_SEC;

    printf("\nStandard decoder:\n");
    printf("Time: %.6f seconds\n", elapsed);
    printf("Correct: %s\n",
           check_result(standard, original) ? "YES" : "NO");

    /* Optimised decoder */
    start = clock();

    struct Word optimised = optimised_decoding(
        received, n, p, alpha
    );

    end = clock();

    elapsed = (double)(end - start) / CLOCKS_PER_SEC;

    printf("\nOptimised decoder:\n");
    printf("Time: %.6f seconds\n", elapsed);
    printf("Correct: %s\n",
           check_result(optimised, original) ? "YES" : "NO");

    free(points.elts);
    free(original.elts);
    free(encoded.elts);
    free(received.elts);
    free(standard.elts);
    free(optimised.elts);
}

int main(void)
{
    benchmark_case(16, 8, 17, 3);
    benchmark_case(256, 64, 257, 3);

    return 0;
}

