#include "implementation.h"



/*
*****************************************************
************ TASKS IMPLEMENTATIONS ******************
*****************************************************
*/



ff_elem polynom_eval(ff_elem x, struct Word pol, uint32_t p) {
    // We take the convention that the empty polynomial is the same as 0
    if (pol.size == 0) {
        return 0;
    }

    ff_elem res = 0;
    for (int i = pol.size - 1; i >= 0; i--) {
        res = ff_mul(res, x, p);
        res = ff_add(res, pol.elts[i], p);
    }
    return res;
}


struct Word codeword(struct Word w, struct Word inter_points, uint32_t p) {

    struct Word res = new_word(inter_points.size);
    for (int i=0; i < inter_points.size; i++) {
        res.elts[i] = polynom_eval(inter_points.elts[i], w, p);
    }
    return res;
}