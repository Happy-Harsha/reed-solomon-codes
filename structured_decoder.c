
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>

#include "structured_decoder.h"
#include "inverse_dft.h"

/* Empty Word. */
static struct Word empty_word(void)
{
    struct Word result = {NULL, 0};
    return result;
}

/* Empty matrix. */
static struct MatrixFF empty_matrix(void)
{
    struct MatrixFF result = {NULL, 0, 0};
    return result;
}


/* ------------------------------------------------ */
/* 1. GAUSSIAN ELIMINATION                           */
/* ------------------------------------------------ */

struct Word gaussian_elimination_augmented(
    struct MatrixFF A,
    uint32_t p
)
{
    int rows = A.nb_lines;
    int cols = A.nb_cols - 1;

    if (A.data == NULL || rows <= 0 || cols <= 0 || p < 2)
        return empty_word();

    int width = cols + 1;

    ff_elem *mat = malloc(
        (size_t)rows * width * sizeof(ff_elem)
    );

    int *pivot_rows = malloc(
        (size_t)cols * sizeof(int)
    );

    if (mat == NULL || pivot_rows == NULL) {
        free(mat);
        free(pivot_rows);
        return empty_word();
    }

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < width; j++) {
            mat[i * width + j] = get(A, i, j);
        }
    }

    for (int j = 0; j < cols; j++)
        pivot_rows[j] = -1;

    int rank = 0;

    for (int col = 0; col < cols && rank < rows; col++) {

        int pivot = rank;

        while (pivot < rows &&
               mat[pivot * width + col] == 0) {
            pivot++;
        }

        if (pivot == rows)
            continue;

        /* Swap rows. */
        if (pivot != rank) {
            for (int j = 0; j < width; j++) {
                ff_elem temp = mat[rank * width + j];

                mat[rank * width + j] =
                    mat[pivot * width + j];

                mat[pivot * width + j] = temp;
            }
        }

        ff_elem pivot_value = mat[rank * width + col];

        /* Normalise pivot row. */
        for (int j = col; j < width; j++) {
            mat[rank * width + j] = ff_div(
                mat[rank * width + j],
                pivot_value,
                p
            );
        }

        /* Eliminate pivot column. */
        for (int i = 0; i < rows; i++) {

            if (i == rank)
                continue;

            ff_elem factor = mat[i * width + col];

            if (factor == 0)
                continue;

            for (int j = col; j < width; j++) {

                ff_elem product = ff_mul(
                    factor,
                    mat[rank * width + j],
                    p
                );

                mat[i * width + j] = ff_add(
                    mat[i * width + j],
                    ff_neg(product, p),
                    p
                );
            }
        }

        pivot_rows[col] = rank;
        rank++;
    }

    /* Check consistency. */
    bool consistent = true;

    for (int i = 0; i < rows; i++) {

        bool zero_row = true;

        for (int j = 0; j < cols; j++) {
            if (mat[i * width + j] != 0) {
                zero_row = false;
                break;
            }
        }

        if (zero_row && mat[i * width + cols] != 0) {
            consistent = false;
            break;
        }
    }

    struct Word result = empty_word();

    if (consistent) {

        result = new_word(cols);

        if (result.elts != NULL) {

            /* Explicitly initialise free variables to zero. */
            for (int j = 0; j < cols; j++)
                result.elts[j] = 0;

            for (int j = 0; j < cols; j++) {
                if (pivot_rows[j] != -1) {
                    result.elts[j] =
                        mat[pivot_rows[j] * width + cols];
                }
            }
        }
    }

    free(mat);
    free(pivot_rows);

    return result;
}


/* ------------------------------------------------ */
/* 2. VANDERMONDE MATRIX                             */
/* ------------------------------------------------ */

struct MatrixFF vandermonde_matrix(
    struct Word points,
    int n,
    uint32_t p
)
{
    if (points.elts == NULL ||
        points.size <= 0 ||
        n <= 0 ||
        p < 2) {
        return empty_matrix();
    }

    struct MatrixFF V = new_empty_matrix(points.size, n);

    if (V.data == NULL)
        return empty_matrix();

    for (int i = 0; i < points.size; i++) {

        ff_elem power = 1;

        for (int j = 0; j < n; j++) {

            set(V, i, j, power);

            power = ff_mul(power, points.elts[i], p);
        }
    }

    return V;
}


/* ------------------------------------------------ */
/* 3. DFT PARAMETER VALIDATION                       */
/* ------------------------------------------------ */

static bool valid_dft_parameters(
    int N,
    uint32_t p,
    ff_elem alpha
)
{
    if (N <= 0 ||
        (N & (N - 1)) != 0 ||
        p < 2) {
        return false;
    }

    if (ff_pow(alpha, N, p) != 1)
        return false;

    /*
     * N is a power of two.
     * These conditions establish that alpha has exact order N.
     */
    if (N > 1 && ff_pow(alpha, N / 2, p) == 1)
        return false;

    return true;
}


/* ------------------------------------------------ */
/* 4. COMPUTE TRANSFORMED RECEIVED WORD               */
/* ------------------------------------------------ */

struct Word build_wb_transformed_word(
    struct Word received,
    uint32_t p,
    ff_elem alpha
)
{
    int N = received.size;

    if (received.elts == NULL ||
        !valid_dft_parameters(N, p, alpha)) {
        return empty_word();
    }

    return inverse_dft(received, alpha, p);
}


/* ------------------------------------------------ */
/* 5. CONSTRUCT ONLY THE BOTTOM BLOCK                */
/* ------------------------------------------------ */

/*
 * Original transformed system:
 *
 * [ I_(n+t)       B_top       | b_top    ]
 * [ 0             B_bottom    | b_bottom ]
 *
 * We only construct:
 *
 * [ B_bottom | b_bottom ]
 *
 * where:
 *
 * t = floor((N-n)/2)
 *
 * B[k][j] = -z[(k-j) mod N]
 *
 * b[k] = z[(k-t) mod N]
 *
 * This avoids allocating the complete dense matrix.
 */

struct MatrixFF build_wb_bottom_system(
    struct Word transformed,
    int n,
    uint32_t p
)
{
    int N = transformed.size;

    if (transformed.elts == NULL ||
        n <= 0 ||
        N < n ||
        p < 2) {
        return empty_matrix();
    }

    int t = (N - n) / 2;

    if (t == 0)
        return empty_matrix();

    int g_cols = n + t;
    int bottom_rows = N - g_cols;

    struct MatrixFF bottom = new_empty_matrix(
        bottom_rows,
        t + 1
    );

    if (bottom.data == NULL)
        return empty_matrix();

    for (int i = 0; i < bottom_rows; i++) {

        int k = g_cols + i;

        for (int j = 0; j < t; j++) {

            int index = (k - j + N) % N;

            set(
                bottom,
                i,
                j,
                ff_neg(transformed.elts[index], p)
            );
        }

        int rhs_index = (k - t + N) % N;

        set(
            bottom,
            i,
            t,
            transformed.elts[rhs_index]
        );
    }

    return bottom;
}

