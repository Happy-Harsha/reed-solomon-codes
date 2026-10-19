#ifndef IMPLEMENTATION_H
#define IMPLEMENTATION_H


#include "finite_field_arithmetic.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>

#include "Word.h"
#include "Matrix_ff.h"






/**  
 *  Evaluate the polynomial pol on the point w, 
 *  where w is in Z/pZ, and pol is a polynomial over Z/pZ
 *
 *  We use here the fact that a0 + a1 x + a2 x^2 + ... + an x^n = a0 + x(a1 + x(a2 + x(...)))
 */
ff_elem polynom_eval(ff_elem x, struct Word pol, uint32_t p);


/** Task 1.1
 * 
 * Return the evaluation of each interpolation point in inter_points by the polynomial defined by w
 */
struct Word codeword(struct Word w, struct Word inter_points, uint32_t p);


/** Task 1.1  other version
 * 
 * We evaluate the polynomials using divide and conquer.
 */
struct Word fast_codeword(struct Word P, struct Word inter_points, uint32_t p);

#endif

