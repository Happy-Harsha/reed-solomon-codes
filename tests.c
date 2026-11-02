/*
This file is used to test each of our functions. 
When an error occurs, the convention is to print a message with "function_that_gave_the_error | error"
For example, if foo(2) returns 3 instead of 5, we can write "foo | foo(2) = 3 != 5"
*/

#include "implementation.h"
#include "linear_solving.h"
#include <stdlib.h>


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


int main() {

    int nb_errors = 0;

    test_polynom_eval(&nb_errors);
    test_codeword(&nb_errors);
    test_codeword_v2(&nb_errors);
    test_decoding(&nb_errors);
    test_triangular_solving_M(&nb_errors);
    test_triangular_solving_W(&nb_errors);
    test_gaussian_elimination_M(&nb_errors);

    printf("Tests finished with %d errors \n", nb_errors);

    return 0;
}



