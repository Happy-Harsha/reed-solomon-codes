
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>

#include "welch_berlekamp.h"


/* Return an empty Word when decoding fails. */
static struct Word decoding_failure(void)
{
    struct Word result;
    result.elts = NULL;
    result.size = 0;
    return result;
}


/*
 * Solve an overdetermined linear system:
 *
 *     A * x = b
 *
 * A has rows rows and columns cols.
 *
 * The matrix is stored in row-major order.
 *
 * Free variables are assigned zero.
 *
 * Returns false if the system is inconsistent.
 */
static bool solve_system(
    ff_elem *A,
    ff_elem *b,
    int rows,
    int cols,
    ff_elem *solution,
    uint32_t p
)
{
    int width = cols + 1;

    ff_elem *aug = malloc(
        (size_t)rows * width * sizeof(ff_elem)
    );

    if (aug == NULL)
        return false;

    /* Construct augmented matrix [A | b]. */
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++)
            aug[i * width + j] = A[i * cols + j];

        aug[i * width + cols] = b[i];
    }

    int *pivot_row = malloc(
        (size_t)cols * sizeof(int)
    );

    if (pivot_row == NULL) {
        free(aug);
        return false;
    }

    for (int j = 0; j < cols; j++)
        pivot_row[j] = -1;

    int current_row = 0;

    /* Gaussian elimination with row pivoting. */
    for (int col = 0; col < cols && current_row < rows; col++) {

        int pivot = current_row;

        while (
            pivot < rows &&
            aug[pivot * width + col] == 0
        ) {
            pivot++;
        }

        /* No pivot in this column: free variable. */
        if (pivot == rows)
            continue;

        /* Swap rows. */
        if (pivot != current_row) {
            for (int j = 0; j < width; j++) {
                ff_elem temp =
                    aug[current_row * width + j];

                aug[current_row * width + j] =
                    aug[pivot * width + j];

                aug[pivot * width + j] = temp;
            }
        }

        ff_elem pivot_value =
            aug[current_row * width + col];

        /* Normalise pivot row. */
        for (int j = col; j < width; j++) {
            aug[current_row * width + j] =
                ff_div(
                    aug[current_row * width + j],
                    pivot_value,
                    p
                );
        }

        /* Eliminate this column from every other row. */
        for (int i = 0; i < rows; i++) {

            if (i == current_row)
                continue;

            ff_elem factor =
                aug[i * width + col];

            if (factor == 0)
                continue;

            for (int j = col; j < width; j++) {

                ff_elem product =
                    ff_mul(
                        factor,
                        aug[current_row * width + j],
                        p
                    );

                aug[i * width + j] =
                    ff_add(
                        aug[i * width + j],
                        ff_neg(product, p),
                        p
                    );
            }
        }

        pivot_row[col] = current_row;
        current_row++;
    }

    /* Check for inconsistent rows: [0 ... 0 | nonzero]. */
    bool consistent = true;

    for (int i = 0; i < rows; i++) {

        bool all_zero = true;

        for (int j = 0; j < cols; j++) {
            if (aug[i * width + j] != 0) {
                all_zero = false;
                break;
            }
        }

        if (
            all_zero &&
            aug[i * width + cols] != 0
        ) {
            consistent = false;
            break;
        }
    }

    if (consistent) {

        /* Set free variables to zero. */
        for (int j = 0; j < cols; j++)
            solution[j] = 0;

        /* Read pivot variables. */
        for (int j = 0; j < cols; j++) {

            if (pivot_row[j] != -1) {
                solution[j] =
                    aug[pivot_row[j] * width + cols];
            }
        }
    }

    free(pivot_row);
    free(aug);

    return consistent;
}


/*
 * Welch-Berlekamp decoder.
 *
 * We seek:
 *
 *     G(x) = W(x) E(x)
 *
 * where:
 *
 *     deg(W) < n
 *     deg(E) = t
 *
 * and E is monic.
 *
 * The received values satisfy:
 *
 *     G(a_i) = y_i E(a_i)
 *
 * for every evaluation point a_i.
 */
struct Word welch_berlekamp(
    struct Word received,
    struct Word points,
    int n,
    uint32_t p
)
{
    int N = received.size;

    /* Validate inputs. */
    if (
        p < 2 ||
        n <= 0 ||
        N < n ||
        points.size != N ||
        received.elts == NULL ||
        points.elts == NULL
    ) {
        return decoding_failure();
    }

    /*
     * Maximum number of correctable errors:
     *
     * t = floor((N - n) / 2)
     */
    int t = (N - n) / 2;

    /*
     * E(x) = e_0 + e_1*x + ... +
     *        e_(t-1)*x^(t-1) + x^t
     *
     * G(x) has degree < n+t.
     *
     * Unknowns:
     *
     * g_0, ..., g_(n+t-1),
     * e_0, ..., e_(t-1)
     *
     * Total unknowns = n + 2t.
     */
    int cols = n + 2 * t;

    ff_elem *A = calloc(
        (size_t)N * cols,
        sizeof(ff_elem)
    );

    ff_elem *b = calloc(
        (size_t)N,
        sizeof(ff_elem)
    );

    ff_elem *solution = calloc(
        (size_t)cols,
        sizeof(ff_elem)
    );

    if (A == NULL || b == NULL || solution == NULL) {
        free(A);
        free(b);
        free(solution);
        return decoding_failure();
    }

    /*
     * Evaluation points must be distinct.
     */
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {

            if (points.elts[i] == points.elts[j]) {
                free(A);
                free(b);
                free(solution);
                return decoding_failure();
            }
        }
    }

    /*
     * Construct the Welch-Berlekamp system.
     *
     * G(a_i) = y_i E(a_i)
     *
     * Therefore:
     *
     * sum(g_j * a_i^j)
     * -
     * y_i * sum(e_j * a_i^j)
     * =
     * y_i * a_i^t
     */

    for (int i = 0; i < N; i++) {

        ff_elem a = points.elts[i];
        ff_elem y = received.elts[i];

        ff_elem power = 1;

        /* Coefficients of G(x). */
        for (int j = 0; j < n + t; j++) {

            A[i * cols + j] = power;

            power = ff_mul(power, a, p);
        }

        power = 1;

        /* Coefficients of E(x), excluding its monic term. */
        for (int j = 0; j < t; j++) {

            A[i * cols + (n + t + j)] =
                ff_neg(ff_mul(y, power, p), p);

            power = ff_mul(power, a, p);
        }

        /* Right-hand side: y_i * a_i^t. */
        b[i] = ff_mul(y, ff_pow(a, t, p), p);
    }

    /*
     * Solve the linear system.
     */
    bool success = solve_system(
        A,
        b,
        N,
        cols,
        solution,
        p
    );

    free(A);
    free(b);

    if (!success) {
        free(solution);
        return decoding_failure();
    }

    /*
     * Extract G(x).
     *
     * G has n+t coefficients.
     */
    int g_size = n + t;

    ff_elem *G = malloc(
        (size_t)g_size * sizeof(ff_elem)
    );

    /*
     * Construct E(x).
     *
     * E has t+1 coefficients.
     * Its leading coefficient is 1.
     */
    ff_elem *E = calloc(
        (size_t)t + 1,
        sizeof(ff_elem)
    );

    if (G == NULL || E == NULL) {
        free(solution);
        free(G);
        free(E);
        return decoding_failure();
    }

    for (int i = 0; i < g_size; i++)
        G[i] = solution[i];

    for (int i = 0; i < t; i++)
        E[i] = solution[n + t + i];

    E[t] = 1;

    free(solution);

    /*
     * Polynomial division:
     *
     *     W(x) = G(x) / E(x)
     *
     * E is monic, so division is straightforward.
     */
    ff_elem *remainder = malloc(
        (size_t)g_size * sizeof(ff_elem)
    );

    ff_elem *quotient = calloc(
        (size_t)n,
        sizeof(ff_elem)
    );

    if (remainder == NULL || quotient == NULL) {
        free(G);
        free(E);
        free(remainder);
        free(quotient);
        return decoding_failure();
    }

    for (int i = 0; i < g_size; i++)
        remainder[i] = G[i];

    for (int k = g_size - 1; k >= t; k--) {

        ff_elem factor = remainder[k];

        quotient[k - t] = factor;

        for (int j = 0; j <= t; j++) {

            ff_elem product =
                ff_mul(factor, E[j], p);

            remainder[k - t + j] =
                ff_add(
                    remainder[k - t + j],
                    ff_neg(product, p),
                    p
                );
        }
    }

    /*
     * A valid division must leave zero remainder.
     */
    bool exact_division = true;

    for (int i = 0; i < t; i++) {
        if (remainder[i] != 0) {
            exact_division = false;
            break;
        }
    }

    free(G);
    free(E);
    free(remainder);

    if (!exact_division) {
        free(quotient);
        return decoding_failure();
    }

    /*
     * Construct the recovered polynomial.
     */
    struct Word result = new_word(n);

    if (result.elts == NULL) {
        free(quotient);
        return decoding_failure();
    }

    for (int i = 0; i < n; i++)
        result.elts[i] = quotient[i];

    free(quotient);

    return result;
}
