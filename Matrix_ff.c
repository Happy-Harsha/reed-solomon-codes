#include "Matrix_ff.h"



ff_elem get(struct MatrixFF matrix, int line, int col) {
    return matrix.data[col + matrix.nb_cols * line];
}

void set(struct MatrixFF matrix, int line, int col, ff_elem new_value) {
    matrix.data[col + matrix.nb_cols * line] = new_value;
}

void copy_mat(struct MatrixFF A, struct MatrixFF* B) {
    B->nb_cols = A.nb_cols;
    B->nb_lines = A.nb_lines;
    B->data = (ff_elem*) malloc(sizeof(ff_elem) * A.nb_cols * A.nb_lines);
    for (int i = 0; i < A.nb_cols * A.nb_lines; i++) {
        B->data[i] = A.data[i];
    }
}

/**
It creates a new matrix filled of zeroes with the size given in parameters
*/
struct MatrixFF new_empty_matrix(int nb_lines, int nb_cols) {
    ff_elem* data = (ff_elem*) malloc(sizeof(ff_elem) * nb_cols * nb_lines);
    for (int i=0; i < nb_cols * nb_lines; i++) {
        data[i] = 0;
    }
    struct MatrixFF res = {data, nb_lines, nb_cols};
    return res;
}

struct MatrixFF identity(int nb_lines, int nb_cols) {
    ff_elem* data = (ff_elem*) malloc(sizeof(ff_elem) * nb_cols * nb_lines);
    for (int i=0; i<nb_cols * nb_lines; i++) {
        if (i/nb_cols == i%nb_cols)
            data[i] = 1.0;
        else
            data[i] = 0.0;
    }
    struct MatrixFF res = {data, nb_lines, nb_cols};
    return res;
}

void iadd(struct MatrixFF A, struct MatrixFF B, uint32_t p) {
    if (A.nb_lines != B.nb_lines || A.nb_cols != B.nb_cols) perror("Can not add two matrices with different shapes");

    for (int i=0; i < A.nb_lines * A.nb_cols; i++) {
        A.data[i] = ff_add(A.data[i], B.data[i], p);
    }
}


struct MatrixFF add(struct MatrixFF A, struct MatrixFF B, uint32_t p) {
    if (A.nb_lines != B.nb_lines || A.nb_cols != B.nb_cols) perror("Can not add two matrices with different shapes");

    struct MatrixFF res = new_empty_matrix(A.nb_lines, B.nb_cols);
    for (int i=0; i < A.nb_lines * A.nb_cols; i++) {
        res.data[i] = ff_add(A.data[i], B.data[i], p);
    }
    return res;
}


/* Compute the matrix multiplication A*B */
struct MatrixFF mult(struct MatrixFF A, struct MatrixFF B, uint32_t p) {
    if (A.nb_cols != B.nb_lines) perror("Can not do the matrix multiplication, bad shapes");

    struct MatrixFF res = new_empty_matrix(A.nb_lines, B.nb_cols);
    for (int i=0; i<A.nb_lines; i++) {
        for (int j=0; j < B.nb_cols; j++) {
            for (int k=0; k < A.nb_cols; k++) {
                set(res, i, j, ff_add(get(res, i, j), ff_mul(get(A, i, k), get(B, k, j), p), p));
            }
        }
    }
    return res;
}

struct MatrixFF transpose(struct MatrixFF M) {
    struct MatrixFF res = new_empty_matrix(M.nb_cols, M.nb_lines);
    for (int i = 0; i < M.nb_lines; i++) {
        for (int j = 0; j < M.nb_cols; j++) {
            set(res, j, i, get(M, i, j));
        }
    }
    return res;
}


bool equals_mat(struct MatrixFF m1, struct MatrixFF m2) {
    if (m1.nb_cols != m2.nb_cols || m1.nb_lines != m2.nb_lines)
        return false;
    for (int i = 0; i < m1.nb_cols * m1.nb_lines; i++) {
        if (m1.data[i] != m2.data[i])
            return false;
    }
    return true;
}


void print_matrix(struct MatrixFF matrix) {
    for (int line = 0; line < matrix.nb_lines; line++) {
        for (int col = 0; col < matrix.nb_cols; col++) {
            char str[100];
            sprintf(str, "%d", get(matrix, line, col));
            printf("%s ", str);
        }
        printf("\n");
    }
}


struct MatrixFF wordToMatrix(struct Word word) {
    struct MatrixFF res;
    res.data = word.elts;
    res.nb_cols = 1;
    res.nb_lines = word.size;
    //return res;
}