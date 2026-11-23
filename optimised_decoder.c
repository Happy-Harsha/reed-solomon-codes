
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>

#include "optimised_decoder.h"
#include "structured_decoder.h"
#include "Matrix_ff.h"

static struct Word decoder_empty_word(void)
{
    struct Word result = {NULL, 0};
    return result;
}


struct Word optimised_decoding(
    struct Word received,
    int n,
    uint32_t p,
    ff_elem alpha
)
{
    int N = received.size;

    if (received.elts == NULL ||
        n <= 0 ||
        N < n ||
        p < 2) {
        return decoder_empty_word();
    }

    int t = (N - n) / 2;
    int g_cols = n + t;

    //printf("\n--- Optimised decoder diagnostics ---\n");
    //printf("N = %d, n = %d, p = %u, alpha = %u\n",N, n, p, alpha);

    /*
     * Compute the inverse DFT.
     * Only N field elements are stored.
     */
    struct Word transformed = build_wb_transformed_word(
        received, p, alpha
    );

    if (transformed.elts == NULL ||
        transformed.size != N) {
        printf("ERROR: Inverse DFT failed.\n");
        free(transformed.elts);
        return decoder_empty_word();
    }

    /*
     * Solve the bottom block for the coefficients
     * e_0,...,e_(t-1).
     */
    struct Word e = decoder_empty_word();

    if (t > 0) {

        struct MatrixFF bottom = build_wb_bottom_system(
            transformed, n, p
        );

        if (bottom.data == NULL) {
            free(transformed.elts);
            return decoder_empty_word();
        }

        //printf("Bottom system: %d rows, %d columns\n",bottom.nb_lines, bottom.nb_cols);

        e = gaussian_elimination_augmented(bottom, p);

        free(bottom.data);

        if (e.elts == NULL || e.size != t) {
            printf("ERROR: Bottom system could not be solved.\n");
            free(transformed.elts);
            free(e.elts);
            return decoder_empty_word();
        }

        //printf("Solution size: %d\n", e.size);
        //printf("Solution: ");
        //print_word(e);
    }

    /*
     * Recover G coefficients directly.
     *
     * g[k] = z[(k-t) mod N]
     *        + sum_j z[(k-j) mod N] * e[j]
     *
     * No top block matrix is constructed.
     */
    struct Word G = new_word(g_cols);

    if (G.elts == NULL) {
        free(transformed.elts);
        free(e.elts);
        return decoder_empty_word();
    }

    for (int k = 0; k < g_cols; k++) {

        int rhs_index = (k - t + N) % N;

        ff_elem value = transformed.elts[rhs_index];

        for (int j = 0; j < t; j++) {

            int index = (k - j + N) % N;

            ff_elem product = ff_mul(
                transformed.elts[index],
                e.elts[j],
                p
            );

            value = ff_add(value, product, p);
        }

        G.elts[k] = value;
    }

    free(transformed.elts);


    /*
     * Construct E(x), with leading coefficient 1.
     */
    struct Word E = new_word(t + 1);

    if (E.elts == NULL) {
        free(G.elts);
        free(e.elts);
        return decoder_empty_word();
    }

    for (int i = 0; i < t; i++)
        E.elts[i] = e.elts[i];

    E.elts[t] = 1;

    free(e.elts);


    /*
     * Divide G(x) by E(x).
     */
    struct Word remainder = new_word(g_cols);

    if (remainder.elts == NULL) {
        free(G.elts);
        free(E.elts);
        return decoder_empty_word();
    }

    for (int i = 0; i < g_cols; i++)
        remainder.elts[i] = G.elts[i];

    struct Word W = new_word(n);

    if (W.elts == NULL) {
        free(G.elts);
        free(E.elts);
        free(remainder.elts);
        return decoder_empty_word();
    }

    for (int k = g_cols - 1; k >= t; k--) {

        ff_elem factor = remainder.elts[k];

        int quotient_index = k - t;

        if (quotient_index >= n) {
            free(G.elts);
            free(E.elts);
            free(remainder.elts);
            free(W.elts);
            return decoder_empty_word();
        }

        W.elts[quotient_index] = factor;

        for (int j = 0; j <= t; j++) {

            ff_elem product = ff_mul(
                factor,
                E.elts[j],
                p
            );

            int index = quotient_index + j;

            remainder.elts[index] = ff_add(
                remainder.elts[index],
                ff_neg(product, p),
                p
            );
        }
    }

    /*
     * Verify that polynomial division has zero remainder.
     */
    for (int i = 0; i < t; i++) {

        if (remainder.elts[i] != 0) {

            printf("ERROR: Polynomial division has non-zero remainder.\n");

            free(G.elts);
            free(E.elts);
            free(remainder.elts);
            free(W.elts);

            return decoder_empty_word();
        }
    }

    free(G.elts);
    free(E.elts);
    free(remainder.elts);

    return W;
}

