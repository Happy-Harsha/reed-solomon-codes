/*
This file is used to test each of our functions. 
When an error occurs, the convention is to print a message with "function_that_gave_the_error | error"
For example, if foo(2) returns 3 instead of 5, we can write "foo | foo(2) = 3 != 5"
*/

#include "implementation.h"


void test_polynom_eval() {
    struct Word pol = new_word(2);
    pol.elts[0] = 9; pol.elts[1] = 3;
    // pol = 9 + 3x

    ff_elem res = polynom_eval(2, pol, 10);
    if (res != 5) printf("polynom_eval | polynom_eval(2, 9+3x, 10) = %d != 5\n", res);
    res = polynom_eval(1, pol, 10);
    if (res != 2) printf("polynom_eval | polynom_eval(1, 9+3x, 10) = %d != 2\n", res);

    pol.elts = realloc(pol.elts, sizeof(ff_elem) * 5); pol.size = 5;
    pol.elts[0] = 9; pol.elts[1] = 3; pol.elts[2] = 2; pol.elts[3] = ff_neg(1, 10); pol.elts[4] = 1;
    // pol = 9 + 3x + 2 x^2 - x^3 + x^4
    res = polynom_eval(2, pol, 10);
    if (res != 1) printf("polynom_eval | polynom_eval(2, 9+3x+2x^2-x^3+x^4, 10) = %d != 1\n", res);

    free(pol.elts);

}



int main() {

    test_polynom_eval();

    return 0;
}



