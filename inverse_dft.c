
#include <stdlib.h>

#include "inverse_dft.h"

/*
 * Computes the inverse DFT over the finite field F_p.
 *
 * X[k] = (1/N) * sum(values[i] * alpha^(-i*k))
 *
 * Requirements:
 * - N must be a power of two.
 * - alpha must have multiplicative order N.
 * - p must be prime.
 *
 * Uses radix-2 Cooley-Tukey.
 * Complexity: O(N log N).
 */

struct Word inverse_dft(
    struct Word values,
    ff_elem alpha,
    uint32_t p
) {
    int N = values.size;

    // Validate input.
    if (N <= 0 || values.elts == NULL || p < 2) {
        return (struct Word){NULL, 0};
    }

    // N must be a power of two.
    if ((N & (N - 1)) != 0) {
        return (struct Word){NULL, 0};
    }

    // Check that alpha has exact order N.
    if (ff_pow(alpha, N, p) != 1) {
        return (struct Word){NULL, 0};
    }

    if (N > 1 && ff_pow(alpha, N / 2, p) == 1) {
        return (struct Word){NULL, 0};
    }

    // Copy input because the algorithm modifies its working array.
    struct Word result = new_word(N);

    for (int i = 0; i < N; i++) {
        result.elts[i] = values.elts[i];
    }

    // Compute alpha^(-1).
    ff_elem omega = ff_inv(alpha, p);

    // Bit-reversal permutation.
    int j = 0;

    for (int i = 1; i < N; i++) {
        int bit = N / 2;

        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }

        j ^= bit;

        if (i < j) {
            ff_elem temp = result.elts[i];
            result.elts[i] = result.elts[j];
            result.elts[j] = temp;
        }
    }

    // Cooley-Tukey butterfly stages.
    for (int len = 2; len <= N; len *= 2) {

        ff_elem wlen = ff_pow(omega, N / len, p);

        for (int i = 0; i < N; i += len) {

            ff_elem w = 1;

            for (int k = 0; k < len / 2; k++) {

                ff_elem u = result.elts[i + k];

                ff_elem v = ff_mul(
                    result.elts[i + k + len / 2],
                    w,
                    p
                );

                result.elts[i + k] = ff_add(u, v, p);

                result.elts[i + k + len / 2] =
                    ff_add(u, ff_neg(v, p), p);

                w = ff_mul(w, wlen, p);
            }
        }

        if (len == N) {
            break;
        }
    }

    // Normalise by multiplying every coefficient by 1/N.
    ff_elem invN = ff_inv(N % p, p);

    for (int i = 0; i < N; i++) {
        result.elts[i] = ff_mul(result.elts[i], invN, p);
    }

    return result;
}

