#ifndef IMPLEMENTATION_H
#define IMPLEMENTATION_H


#include "finite_field_arithmetic.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>


/** an array of elements
 * 
 *  It can be used to represent polynomials,
 *  for example, for size = 5, and elts = [1, 2, 3, 4, 5], the corresponding polynomial is 1 + 2x + 3x^2 + 4x^3 + 5x^4
 * 
 *  Be aware that you must free the word when you stop using it.
 */
struct Word {
    ff_elem *elts;
    int size;
};


struct Word new_word(int size);
struct Word copy(struct Word w);
bool equals(struct Word w1, struct Word w2);
void print_word(struct Word w);


/**  
 *  Evaluate the polynomial pol on the point w, 
 *  where w is in Z/pZ, and pol is a polynomial over Z/pZ
 *
 *  We use here the fact that a0 + a1 x + a2 x^2 + ... + an x^n = a0 + x(a1 + x(a2 + x(...)))
 */
ff_elem polynom_eval(ff_elem x, struct Word pol, uint32_t p);


/** Task 1.1
 * 
 * Return the evaluation of each interpolation point in inter_points by the polynomial defined with w
 */
struct Word codeword(struct Word w, struct Word inter_points, uint32_t p);

#endif



