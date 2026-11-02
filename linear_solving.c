#include "linear_solving.h"



struct MatrixFF triangular_linear_solving_M(struct MatrixFF A, uint32_t p) {
    // If the matrix has more lines than columns (i.e. more equations than unknowns)
    // the system of equations has a solution if the lines below are filled with zeros
    // We suppose the matrix triangular, so the equations have a solution if A[nb_cols-1][nb_cols-1] == 0
    if (A.nb_lines >= A.nb_cols && get(A, A.nb_cols-1, A.nb_cols-1) % p != 0) {
        struct MatrixFF empty = {NULL, 0, 0};
        return empty;
    }

    struct MatrixFF res = new_empty_matrix(A.nb_lines, 1);

    // For each line, we compute the result of this line, and put at zero the elements above
    for (int line = A.nb_lines - 1; line >= 0; line--) {
        // To prevent seeing outside the matrix for non square matrices
        if (line >= A.nb_cols-1) line = A.nb_cols - 2;

        // If the system is unsolvable
        // The second condition is for systems with more equations than unknowns
        if (get(A, line, line) % p == 0 && get(A, line, A.nb_cols-1) % p != 0) {
            free(res.data);
            struct MatrixFF empty = {NULL, 0, 0};
            return empty;
        }
        // If this line doesn't give any information, we skip it, and put 0 in the result
        else if (get(A, line, line) % p == 0 && get(A, line, A.nb_cols-1) % p == 0) {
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




struct Word triangular_linear_solving_W(struct MatrixFF M, struct Word b, uint32_t p) {
    if (M.nb_lines != b.size) {
        perror("M and b doesn't have the same number of lines");
    }

    // We use the function above.
    // So we create the matrix A that follows the instruction in the docstring of the function above

    struct MatrixFF A = new_empty_matrix(M.nb_lines, M.nb_cols+1);

    // We iterate in this order to limit as much as possible the number of cache misses.
    for (int line = 0; line < M.nb_lines; line++) {
        for (int col = 0; col < M.nb_cols; col++) {
            set(A, line, col, get(M, line, col));
        }
        set(A, line, M.nb_cols, b.elts[line]);
    }

    struct MatrixFF x = triangular_linear_solving_M(A, p);
    
    free(A.data);
    if (x.data == NULL) {
        struct Word res;
        res.elts = NULL;
        res.size = 0;
        return res;
    } else {
        struct Word res;
        res.elts = x.data;
        res.size = x.nb_lines;
        return res;
    }
}



struct MatrixFF gaussian_elimination_M(struct MatrixFF A, uint32_t p) {
    for (int line=0; line < A.nb_lines; line++) {
        // If A[line][line] is 0, it would create divisions by 0, so we try to switch with another line
        if (get(A, line, line) % p == 0) {
            bool found_non_zero = false;
            for (int i = line + 1; i < A.nb_lines; i++) {
                if (get(A, i, line) % p != 0) {
                    found_non_zero = true;

                    //switch the two lines
                    for (int j=0; j<A.nb_cols; j++) {
                        double temp = get(A, line, j);
                        set(A, i, j, get(A, line, j));
                        set(A, i, j, temp);
                    }
                    break;
                }
            }

            // If every line has 0 in the line-th column, skip the line
            if (!found_non_zero) {
                line++;
            }
        }

        // Add zeros below A[line][line]
        for (int i=line+1; i < A.nb_lines; i++) {
            // n is how much we must remove line line to the line i.
            double n = ff_div(get(A, i, line), get(A, line, line), p);
            // L_i = L_i - n * L_line
            for (int j=line; j < A.nb_cols; j++) {
                set(A, i, j, ff_add(get(A, i, j), ff_neg(ff_mul(n, get(A, line, j), p), p), p));
            }
        }
    }
    return triangular_linear_solving_M(A, p);
}




struct Word gaussian_elimination(struct MatrixFF M, struct Word b, uint32_t p) {
    if (M.nb_lines != b.size) {
        perror("M and b doesn't have the same number of lines");
    }

    struct MatrixFF A = new_empty_matrix(M.nb_lines, M.nb_cols+1);

    // We iterate in this order to limit as much as possible the number of cache misses.
    for (int line = 0; line < M.nb_lines; line++) {
        for (int col = 0; col < M.nb_cols; col++) {
            set(A, line, col, get(M, line, col));
        }
        set(A, line, M.nb_cols, b.elts[line]);
    }

    struct MatrixFF x = gaussian_elimination_M(A, p);

    free(A.data);
    if (x.data == NULL) {
        struct Word res;
        res.elts = NULL;
        res.size = 0;
        return res;
    } else {
        struct Word res;
        res.elts = x.data;
        res.size = x.nb_lines;
        return res;
    }
}