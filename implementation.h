#ifndef IMPLEMENTATION_H
#define IMPLEMENTATION_H


#include "finite_field_arithmetic.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>

#include "Word.h"
#include "Matrix_ff.h"
#include "linear_solving.h"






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
 * 
 * This function evaluate the polynomial on each interpolation point. 
 * The evaluation complexity is linear in the size of the polynomial.
 * So, the complexity of codeword is 
 * C = O(w.size * interp_points.size)
 */
struct Word codeword(struct Word w, struct Word inter_points, uint32_t p);


/** Task 1.1  other version
 * 
 * We evaluate the polynomials using divide and conquer.
 * The complexity of codeword_v2 is 
 * C = O(P.size * inter_points.size)
 */
struct Word codeword_v2(struct Word P, struct Word inter_points, uint32_t p);


/** Task 1.2
 * 
 * Return the decoding of a word coded with the Reed-Solomon algorithm
 * It uses the gaussian-elimination algorithm to find the solution of the linear system.
 */
struct Word decoding(struct Word coded, struct Word inter_points, uint32_t p);

#endif

