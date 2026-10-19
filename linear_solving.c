#include "linear_solving.h"



struct MatrixFF triangular_linear_solving_M(struct MatrixFF A, uint32_t p) {
    struct MatrixFF res = new_empty_matrix(A.nb_lines, 1);
    // For each line, we compute the result of this line, and put at zero the elements above
    for (int line=A.nb_lines-1; line >= 0; line--) {
        // To prevent seeing outside the matrix for non square matrices
        if (line >= A.nb_cols-1) line = A.nb_cols - 2;

        // If the system is unsolvable
        if (get(A, line, line) % p == 0 && get(A, line, A.nb_cols-1) % p != 0) {
            free(res.data);
            struct MatrixFF empty = {NULL, 0, 0};
            return empty;
        }
        // If this line doesn't give any information, we skip it, and put 0 in the result
        else if (get(A, line, line) == 0 && get(A, line, A.nb_cols-1) == 0) {
            set(res, line, 0, 0);
        } 
        else {
            // We divide the line by A[line, line]
            double div = get(A, line, line);
            for (int j = line; j < A.nb_cols; j++) {
                set(A, line, j, ff_div(get(A, line, j), div, p));
            }

            // We remove enough in the upper lines to put zeros above A[line, line]
            for (int i = line-1; i >= 0; i--) {
                // n is the number of times we must remove to line i the line line
                int n = get(A, i, line); 
                for (int j = line; j < A.nb_cols; j++) {
                    set(A, i, j, ff_add(get(A, i, j), ff_mul(ff_neg(n, p), get(A, line, j), p), p));
                }
            }
            // We add the new part of the result found in res
            set(res, line, 0, get(A, line, A.nb_cols-1));
        }
    }
    return res;
}