/*
This file is used to test each of our functions. 
When an error occurs, the convention is to print a message with "function_that_gave_the_error | error"
For example, if foo(2) returns 3 instead of 5, we can write "foo | foo(2) = 3 != 5"
*/

#include "implementation.h"
#include "linear_solving.h"
#include <stdlib.h>
#include "welch_berlekamp.h"
#include "structured_decoder.h"
#include "inverse_dft.h"
#include "optimised_decoder.h"

void test_polynom_eval(int *nb_errors) {
    struct Word pol = new_word(2);
    pol.elts[0] = 9; pol.elts[1] = 3;
    // pol = 9 + 3x

    ff_elem res = polynom_eval(2, pol, 10);
    if (res != 5) {
        printf("polynom_eval | polynom_eval(2, 9+3x, 10) = %d != 5\n", res);
        (*nb_errors)++;
    }
    res = polynom_eval(1, pol, 10);
    if (res != 2) {
        printf("polynom_eval | polynom_eval(1, 9+3x, 10) = %d != 2\n", res);
        (*nb_errors)++;
    }

    pol.elts = realloc(pol.elts, sizeof(ff_elem) * 5); pol.size = 5;
    pol.elts[0] = 9; pol.elts[1] = 3; pol.elts[2] = 2; pol.elts[3] = ff_neg(1, 10); pol.elts[4] = 1;
    // pol = 9 + 3x + 2 x^2 - x^3 + x^4

    res = polynom_eval(2, pol, 10);
    if (res != 1) {
        printf("polynom_eval | polynom_eval(2, 9+3x+2x^2-x^3+x^4, 10) = %d != 1\n", res);
        (*nb_errors)++;
    }

    free(pol.elts);

}



void test_codeword(int *nb_errors) {
    struct Word word = new_word(2);
    word.elts[0] = 4;
    word.elts[1] = 2;

    struct Word interp_points = new_word(3);
    interp_points.elts[0] = 0;
    interp_points.elts[1] = 1;
    interp_points.elts[2] = 2;

    struct Word code = codeword(word, interp_points, 10);

    struct Word true_code = new_word(3);
    true_code.elts[0] = 4; true_code.elts[1] = 6; true_code.elts[2] = 8;
    if (!equals(code, true_code)) {
        printf("codeword | codeword("); print_word(word); printf(", "); print_word(interp_points); 
        printf(", 10) = "); print_word(code); printf(" != "); print_word(true_code); printf("\n");
        (*nb_errors)++;
    }

    free(word.elts);
    free(interp_points.elts);
    free(code.elts);
    free(true_code.elts);
}


void test_codeword_v2(int *nb_errors) {
    struct Word word = new_word(2);
    word.elts[0] = 4;
    word.elts[1] = 2;

    struct Word interp_points = new_word(3);
    interp_points.elts[0] = 0;
    interp_points.elts[1] = 1;
    interp_points.elts[2] = 2;

    struct Word code = codeword_v2(word, interp_points, 10);

    struct Word true_code = new_word(3);
    true_code.elts[0] = 4; true_code.elts[1] = 6; true_code.elts[2] = 8;
    if (!equals(code, true_code)) {
        printf("codeword_v2 | codeword_v2("); print_word(word); printf(", "); print_word(interp_points); 
        printf(", 10) = "); print_word(code); printf(" != "); print_word(true_code); printf("\n");
        (*nb_errors)++;
    }

    free(word.elts);
    free(interp_points.elts);
    free(code.elts);
    free(true_code.elts);
}


void test_decoding(int * nb_errors) {
    int size = 5;
    int p = 11;
    struct Word inter_points = new_word(size);

    for (int j = 0; j < size; j++) {
        inter_points.elts[j] = j;
    }

    struct Word word = new_word(size);
    for (int i = 0; i < 100; i++) {
        for (int j = 0; j < size; j++) {
            word.elts[j] = rand() % p;
        }

        struct Word code = codeword(word, inter_points, p);
        struct Word decoded = decoding(code, inter_points, p);
        if (!equals(word, decoded)) {
            printf("decoding | ne donne pas le code original :\nmot original : ");
            print_word(word);
            printf("\nencode : "); print_word(code);
            printf("\nrenvoye : "); print_word(decoded);
            printf("\n");
            (*nb_errors)++;
            
            free(decoded.elts);
            free(code.elts);
            break;
        }
        free(decoded.elts);
        free(code.elts);
    }
    free(word.elts);
    free(inter_points.elts);
}


void test_welch_berlekamp(int *nb_errors) {

    int n = 3;
    int N = 7;
    int p = 11;

    /*
     * Original polynomial:
     *
     * W(x) = 3 + 2x + 4x^2
     */
    struct Word word = new_word(n);
    word.elts[0] = 3;
    word.elts[1] = 2;
    word.elts[2] = 4;

    /*
     * Evaluation points: 0, 1, 2, 3, 4, 5, 6
     */
    struct Word inter_points = new_word(N);

    for (int i = 0; i < N; i++) {
        inter_points.elts[i] = i;
    }

    /*
     * Encode the original polynomial.
     */
    struct Word code = codeword(word, inter_points, p);

    /*
     * Introduce two errors.
     *
     * The decoder should correct up to:
     *
     * t = floor((N - n) / 2)
     *   = floor((7 - 3) / 2)
     *   = 2 errors.
     */
    code.elts[1] = ff_add(code.elts[1], 3, p);
    code.elts[5] = ff_add(code.elts[5], 4, p);

    /*
     * Decode using Welch-Berlekamp.
     */
    struct Word decoded = welch_berlekamp(
        code,
        inter_points,
        n,
        p
    );

    /*
     * Check the recovered polynomial.
     */
    if (!equals(word, decoded)) {

        printf("welch_berlekamp | failed to correct two errors\n");

        printf("Original polynomial: ");
        print_word(word);

        printf("\nReceived codeword: ");
        print_word(code);

        printf("\nDecoded polynomial: ");
        print_word(decoded);

        printf("\n");

        (*nb_errors)++;
    }

    free(word.elts);
    free(inter_points.elts);
    free(code.elts);
    free(decoded.elts);
}

void test_triangular_solving_M(int *nb_errors) {
    struct MatrixFF matrix = new_empty_matrix(2, 3);
    set(matrix, 0, 0, 1);
    set(matrix, 0, 1, 1);
    set(matrix, 1, 1, 1);
    set(matrix, 0, 2, 2);
    set(matrix, 1, 2, 1);
    // matrix = [1 1 2]
    //          [0 1 1]
    struct MatrixFF x = triangular_linear_solving_M(matrix, 7);
    struct MatrixFF wanted_x = new_empty_matrix(2, 1);
    set(wanted_x, 0, 0, 1);
    set(wanted_x, 1, 0, 1);
    if (!equals_mat(wanted_x, x)) {
        printf("triangular_linear_solving_M | the solution is wrong\n");
        print_matrix(x);
        (*nb_errors)++;
    }
    free(matrix.data);
    free(x.data);
    free(wanted_x.data);


    matrix = new_empty_matrix(1, 2);
    set(matrix, 0, 1, 1);
    // matrix = [0, 1]
    x = triangular_linear_solving_M(matrix, 7);
    if (x.nb_cols > 0 || x.nb_lines > 0 || x.data != NULL) {
        printf("triangular_linear_solving_M | Gave a solution, while it should give no solution : \n");
        print_matrix(x);
        free(x.data);
        (*nb_errors)++;
    }
    free(matrix.data);


    matrix = new_empty_matrix(2, 2);
    set(matrix, 1, 1, 1);
    // matrix = [0, 0]
    //          [0, 1]
    x = triangular_linear_solving_M(matrix, 7);
    if (x.nb_cols > 0 || x.nb_lines > 0 || x.data != NULL) {
        printf("triangular_linear_solving_M | Gave a solution, while it should give no solution : \n");
        print_matrix(x);
        free(x.data);
        (*nb_errors)++;
    }
    free(matrix.data);
}


void test_triangular_solving_W(int *nb_errors) {
    struct MatrixFF matrix = new_empty_matrix(2, 3);
    set(matrix, 0, 0, 1);
    set(matrix, 0, 1, 1);
    set(matrix, 1, 1, 1);
    // matrix = [1 1]
    //          [0 1]
    struct Word b = new_word(2);
    b.elts[0] = 2;
    b.elts[1] = 1;
    // b = [1 2]

    struct Word x = triangular_linear_solving_W(matrix, b, 7);

    struct Word wanted_x = new_word(2);
    wanted_x.elts[0] = 1;
    wanted_x.elts[1] = 1;
    // wanted_x = [1 1]

    if (!equals(wanted_x, x)) {
        printf("triangular_linear_solving_W | returned ");
        print_word(x);
        printf(" instead of ");
        print_word(wanted_x); printf("\n");
        (*nb_errors)++;
    }
    free(matrix.data);
    free(x.elts);
}


void test_gaussian_elimination_M(int *nb_errors) {
    struct MatrixFF matrix = new_empty_matrix(2, 3);
    set(matrix, 0, 0, 1); set(matrix, 0, 1, 1); set(matrix, 0, 2, 1); 
    set(matrix, 1, 0, 2); set(matrix, 1, 1, 0); set(matrix, 1, 2, 1);
    // matrix = [1, 1, 1]
    //          [2, 0, 1]
    struct MatrixFF x = gaussian_elimination_M(matrix, 7);
    struct MatrixFF wanted_x = new_empty_matrix(2, 1);
    set(wanted_x, 0, 0, 4); set(wanted_x, 1, 0, 4);
    if (!equals_mat(x, wanted_x)) {
        printf("gaussian_elimination_M | returned : \n");
        print_matrix(x);
        printf(" instead of \n");
        print_matrix(wanted_x);
        (*nb_errors)++;
    }

    free(matrix.data); free(x.data); free(wanted_x.data);
}


void test_gaussian_elimination_augmented(int *nb_errors) {
    int p = 7;

    // System:
    // x + y = 3
    // x + 2y = 5
    // Solution: x = 1, y = 2

    struct MatrixFF A = new_empty_matrix(2, 3);

    set(A, 0, 0, 1);
    set(A, 0, 1, 1);
    set(A, 0, 2, 3);

    set(A, 1, 0, 1);
    set(A, 1, 1, 2);
    set(A, 1, 2, 5);

    struct Word solution = gaussian_elimination_augmented(A, p);

    if (solution.size != 2 ||
        solution.elts[0] != 1 ||
        solution.elts[1] != 2) {
        printf("test_gaussian_elimination_augmented | incorrect solution\n");
        (*nb_errors)++;
    }

    free(A.data);
    free(solution.elts);
}

void test_vandermonde_matrix(int *nb_errors) {
    int p = 5;

    // Evaluation points: 0, 1, 2
    struct Word points = new_word(3);

    points.elts[0] = 0;
    points.elts[1] = 1;
    points.elts[2] = 2;

    struct MatrixFF V = vandermonde_matrix(points, 3, p);

    // Expected matrix:
    // 1 0 0
    // 1 1 1
    // 1 2 4

    ff_elem expected[3][3] = {
        {1, 0, 0},
        {1, 1, 1},
        {1, 2, 4}
    };

    int failed = 0;

    if (V.nb_lines != 3 || V.nb_cols != 3) {
        failed = 1;
    } else {
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                if (get(V, i, j) != expected[i][j]) {
                    failed = 1;
                }
            }
        }
    }

    if (failed) {
        printf("test_vandermonde_matrix | incorrect matrix\n");
        (*nb_errors)++;
    }

    free(points.elts);
    free(V.data);
}

/*void test_wb_block_system(int *nb_errors) {
    int p = 5;
    int n = 2;
    ff_elem alpha = 2;

    // N = 4, p = 5, alpha = 2
    // alpha has multiplicative order 4 modulo 5.

    struct Word received = new_word(4);

    received.elts[0] = 1;
    received.elts[1] = 2;
    received.elts[2] = 3;
    received.elts[3] = 4;

    struct MatrixFF A =
        build_wb_block_system(received, n, p, alpha);

    // t = (N-n)/2 = 1
    // Number of unknowns = n + 2t = 4
    // Augmented matrix dimensions = 4 x 5

    int failed = 0;

    if (A.nb_lines != 4 || A.nb_cols != 5) {
        failed = 1;
    } else {
        // The first n+t = 3 columns must have
        // an identity matrix at the top.

        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 3; j++) {
                ff_elem expected = (i == j) ? 1 : 0;

                if (get(A, i, j) != expected) {
                    failed = 1;
                }
            }
        }
    }

    if (failed) {
        printf("test_wb_block_system | incorrect block structure\n");
        (*nb_errors)++;
    }

    free(received.elts);
    free(A.data);
}

*/

void test_inverse_dft(int *nb_errors) {
    int p = 5;
    ff_elem alpha = 2;
    int N = 4;

    struct Word values = new_word(N);

    values.elts[0] = 1;
    values.elts[1] = 2;
    values.elts[2] = 3;
    values.elts[3] = 4;

    struct Word result = inverse_dft(values, alpha, p);

    int failed = (result.size != N);
    printf("%d",failed);

    // Independently calculate the expected result
    // using the direct inverse DFT formula.

    if (!failed) {
        ff_elem alpha_inv = ff_inv(alpha, p);
        ff_elem invN = ff_inv(N % p, p);

        for (int k = 0; k < N; k++) {
            ff_elem sum = 0;

            for (int i = 0; i < N; i++) {
                ff_elem exponent = ff_pow(alpha_inv, i * k, p);

                ff_elem term = ff_mul(
                    values.elts[i],
                    exponent,
                    p
                );

                sum = ff_add(sum, term, p);
            }

            ff_elem expected = ff_mul(sum, invN, p);

            if (result.elts[k] != expected) {
                failed = 1;
                break;
            }
        }
    }

    if (failed) {
        printf("test_inverse_dft | incorrect inverse DFT\n");
        (*nb_errors)++;
    }

    free(values.elts);
    free(result.elts);
}

void test_optimised_decoding(int *nb_errors)
{
    int p = 5;
    int N = 4;
    int n = 2;
    ff_elem alpha = 2;

    /*
     * alpha = 2 has order 4 modulo 5.
     *
     * Evaluation points:
     * 1, 2, 4, 3
     */

    struct Word points = new_word(N);

    points.elts[0] = 1;
    points.elts[1] = 2;
    points.elts[2] = 4;
    points.elts[3] = 3;

    /*
     * Original polynomial:
     *
     * W(x) = 2 + 3x
     */

    struct Word original = new_word(n);

    original.elts[0] = 2;
    original.elts[1] = 3;

    /*
     * Generate the valid codeword.
     */
    struct Word encoded = codeword(original, points, p);

    /*
     * TEST 1: Decode without errors.
     */
    struct Word decoded = optimised_decoding(
        encoded,
        n,
        p,
        alpha
    );

    int failed = 0;
    printf("Expected: ");
    print_word(original);

    printf("Received: ");
    print_word(decoded);
    if (decoded.size != n || decoded.elts == NULL) {
        failed = 1;
    } else {
        for (int i = 0; i < n; i++) {
            if (decoded.elts[i] != original.elts[i]) {
                failed = 1;
            }
        }
    }

    if (failed) {
        printf("test_optimised_decoding | failed without errors\n");
        (*nb_errors)++;
    }

    free(decoded.elts);

    /*
     * TEST 2: Decode with one corrupted symbol.
     */
    struct Word corrupted = new_word(N);

    for (int i = 0; i < N; i++) {
        corrupted.elts[i] = encoded.elts[i];
    }

    /* Introduce one error at position 1. */
    corrupted.elts[1] = ff_add(
        corrupted.elts[1],
        1,
        p
    );

    decoded = optimised_decoding(
        corrupted,
        n,
        p,
        alpha
    );

    failed = 0;

    if (decoded.size != n || decoded.elts == NULL) {
        failed = 1;
    } else {
        for (int i = 0; i < n; i++) {
            if (decoded.elts[i] != original.elts[i]) {
                failed = 1;
            }
        }
    }

    if (failed) {
        printf("test_optimised_decoding | failed with one error\n");
        (*nb_errors)++;
    }

    free(points.elts);
    free(original.elts);
    free(encoded.elts);
    free(corrupted.elts);
    free(decoded.elts);
}
void test_optimised_decoding_multiple_errors(int *nb_errors)
{
    uint32_t p = 17;
    int N = 8;
    int n = 3;
    ff_elem alpha = 2;

    struct Word points = new_word(N);

    for (int i = 0; i < N; i++) {
        points.elts[i] = ff_pow(alpha, i, p);
    }

    struct Word original = new_word(n);
    original.elts[0] = 3;
    original.elts[1] = 5;
    original.elts[2] = 2;

    struct Word encoded = codeword(original, points, p);

    /* Introduce two errors. */
    struct Word corrupted = new_word(N);

    for (int i = 0; i < N; i++) {
        corrupted.elts[i] = encoded.elts[i];
    }

    corrupted.elts[1] = ff_add(corrupted.elts[1], 4, p);
    corrupted.elts[5] = ff_add(corrupted.elts[5], 7, p);

    struct Word decoded = optimised_decoding(
        corrupted, n, p, alpha
    );

    int failed = 0;

    if (decoded.elts == NULL || decoded.size != n) {
        failed = 1;
    } else {
        for (int i = 0; i < n; i++) {
            if (decoded.elts[i] != original.elts[i]) {
                failed = 1;
                break;
            }
        }
    }

    if (failed) {
        printf("test_optimised_decoding_multiple_errors | failed\n");
    
        printf("Expected: ");
        print_word(original);
    
        printf("Received: ");
        print_word(decoded);
    
        printf("Decoded size: %d\n", decoded.size);
    
        (*nb_errors)++;
    }

    free(points.elts);
    free(original.elts);
    free(encoded.elts);
    free(corrupted.elts);
    free(decoded.elts);
}

void test_optimised_decoding_error_cases(int *nb_errors)
{
    uint32_t p = 17;
    int N = 8;
    int n = 3;
    ff_elem alpha = 2;

    struct Word points = new_word(N);

    for (int i = 0; i < N; i++) {
        points.elts[i] = ff_pow(alpha, i, p);
    }

    struct Word original = new_word(n);
    original.elts[0] = 3;
    original.elts[1] = 5;
    original.elts[2] = 2;

    struct Word encoded = codeword(original, points, p);

    struct Word received = new_word(N);
    struct Word decoded;

    int failed;

    /* CASE 1: Zero errors */
    for (int i = 0; i < N; i++) {
        received.elts[i] = encoded.elts[i];
    }

    decoded = optimised_decoding(received, n, p, alpha);

    failed = (decoded.elts == NULL || decoded.size != n);

    if (!failed) {
        for (int i = 0; i < n; i++) {
            if (decoded.elts[i] != original.elts[i]) {
                failed = 1;
                break;
            }
        }
    }

    if (failed) {
        printf("optimised decoder | zero-error case failed\n");
        (*nb_errors)++;
    }

    free(decoded.elts);

    /* CASE 2: One error */
    for (int i = 0; i < N; i++) {
        received.elts[i] = encoded.elts[i];
    }

    received.elts[2] = ff_add(received.elts[2], 6, p);

    decoded = optimised_decoding(received, n, p, alpha);

    failed = (decoded.elts == NULL || decoded.size != n);

    if (!failed) {
        for (int i = 0; i < n; i++) {
            if (decoded.elts[i] != original.elts[i]) {
                failed = 1;
                break;
            }
        }
    }

    if (failed) {
        printf("optimised decoder | one-error case failed\n");
        (*nb_errors)++;
    }

    free(decoded.elts);

    /* CASE 3: Two errors */
    for (int i = 0; i < N; i++) {
        received.elts[i] = encoded.elts[i];
    }

    received.elts[0] = ff_add(received.elts[0], 4, p);
    received.elts[6] = ff_add(received.elts[6], 9, p);

    decoded = optimised_decoding(received, n, p, alpha);

    failed = (decoded.elts == NULL || decoded.size != n);

    if (!failed) {
        for (int i = 0; i < n; i++) {
            if (decoded.elts[i] != original.elts[i]) {
                failed = 1;
                break;
            }
        }
    }

    if (failed) {
        printf("optimised decoder | two-error case failed\n");
        (*nb_errors)++;
    }

    free(decoded.elts);

    free(points.elts);
    free(original.elts);
    free(encoded.elts);
    free(received.elts);
}


void test_optimised_decoding_N16(int *nb_errors)
{
    uint32_t p = 17;
    int N = 16;
    int n = 8;
    ff_elem alpha = 3;

    struct Word points = new_word(N);

    for (int i = 0; i < N; i++) {
        points.elts[i] = ff_pow(alpha, i, p);
    }

    struct Word original = new_word(n);

    original.elts[0] = 2;
    original.elts[1] = 4;
    original.elts[2] = 1;
    original.elts[3] = 7;
    original.elts[4] = 3;
    original.elts[5] = 6;
    original.elts[6] = 5;
    original.elts[7] = 2;

    struct Word encoded = codeword(original, points, p);
    struct Word received = new_word(N);

    for (int i = 0; i < N; i++) {
        received.elts[i] = encoded.elts[i];
    }

    /* Introduce four errors. */
    received.elts[1] = ff_add(received.elts[1], 3, p);
    received.elts[4] = ff_add(received.elts[4], 5, p);
    received.elts[9] = ff_add(received.elts[9], 7, p);
    received.elts[14] = ff_add(received.elts[14], 2, p);

    struct Word decoded = optimised_decoding(
        received, n, p, alpha
    );

    int failed = (decoded.elts == NULL || decoded.size != n);

    if (!failed) {
        for (int i = 0; i < n; i++) {
            if (decoded.elts[i] != original.elts[i]) {
                failed = 1;
                break;
            }
        }
    }

    if (failed) {
        printf("test_optimised_decoding_N16 | failed\n");

        printf("Expected: ");
        print_word(original);

        printf("Received: ");
        print_word(decoded);

        (*nb_errors)++;
    }

    free(points.elts);
    free(original.elts);
    free(encoded.elts);
    free(received.elts);
    free(decoded.elts);
}

int main() {

    int nb_errors = 0;

    test_polynom_eval(&nb_errors);
    test_codeword(&nb_errors);
    test_codeword_v2(&nb_errors);
    test_decoding(&nb_errors);
    test_welch_berlekamp(&nb_errors);
    test_triangular_solving_M(&nb_errors);
    test_triangular_solving_W(&nb_errors);
    test_gaussian_elimination_M(&nb_errors);
    test_gaussian_elimination_augmented(&nb_errors);
    test_vandermonde_matrix(&nb_errors);
    //test_wb_block_system(&nb_errors);
    test_inverse_dft(&nb_errors);
    test_optimised_decoding(&nb_errors);
    test_optimised_decoding_multiple_errors(&nb_errors);
    test_optimised_decoding_error_cases(&nb_errors);
    test_optimised_decoding_N16(&nb_errors);
    printf("Tests finished with %d errors \n", nb_errors);

    return 0;
}



