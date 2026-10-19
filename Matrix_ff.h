#ifndef MATRIX_FF_H
#define MATRIX_FF_H


#include "Word.h"
#include "finite_field_arithmetic.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>


/** A helpful structure that stores a Matrix of ff_elem
 * 
 * - nb_cols is the number of columns
 * - nb_lines is thenumber of lines
 * - data is an array of (nb_lines * nb_cols) elements.
 * 
 * Use the function get to access a certain element of the MatrixFF, and set to modify a specific element.
 * Be aware of the fact that data is normally stored on the heap. So, you must free it once you finished using it.
 */
struct MatrixFF {
    ff_elem* data;
    int nb_lines;
    int nb_cols;
};


/** Get a specific element of the matrix */
ff_elem get(struct MatrixFF matrix, int line, int col);

/** Modify a specific element of the matrix */
void set(struct MatrixFF matrix, int line, int col, ff_elem new_value);




/** Copy A into B
 * The memory of B is not freed before putting A into it 
 */
void copy_mat(struct MatrixFF A, struct MatrixFF* B);

/**
 * Create a new matrix filled of zeroes with the size given in parameters
 */
struct MatrixFF new_empty_matrix(int nb_lines, int nb_cols);

/**
 * Create a new identity matrix, with the size given in parameters (it can be rectangular instead of square)
 */
struct MatrixFF identity(int nb_lines, int nb_cols);





/** Put the result of the addition of A and B into A */
void iadd(struct MatrixFF A, struct MatrixFF B, uint32_t p);

/** Return A + B */
struct MatrixFF add(struct MatrixFF A, struct MatrixFF B, uint32_t p);


/* Compute the matrix multiplication A*B */
struct MatrixFF mult(struct MatrixFF A, struct MatrixFF B, uint32_t p);

/** Return M transpose */
struct MatrixFF transpose(struct MatrixFF M);

bool equals_mat(struct MatrixFF m1, struct MatrixFF m2);



void print_matrix(struct MatrixFF matrix);




/** Consider the word as a column matrix.
 * 
 * Be aware, it doesn't allocate new memory, it uses the same as Word.
 * Modifying a value in the word modify the matrix too, and vice versa.
 */
struct MatrixFF wordToMatrix(struct Word);


#endif