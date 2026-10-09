#ifndef IMPLEMENTATION_H
#define IMPLEMENTATION_H


#include "finite_field_arithmetic.h"
#include <stdio.h>
#include <stdlib.h>


/** Struct to help the usage of polynomials
 * 
 *  for example, for size = 5, and coeffs = [1, 2, 3, 4, 5], the corresponding polynomial is 1 + 2x + 3x^2 + 4x^3 + 5x^4
 */
struct Polynomial {
    ff_elem *coeffs;
    int size;
};



/**  Task1.1
 *
 *  Evaluate the polynomial pol on the point w, 
 *  where w is in Z/pZ, and pol is a polynomial over Z/pZ
 *
 *  We use here the fact that a0 + a1 x + a2 x^2 + ... + an x^n = a0 + x(a1 + x(a2 + x(...)))
 */
ff_elem polynom_eval(ff_elem w, struct Polynomial pol, uint32_t p);



#endif



