#include "implementation.h"





ff_elem polynom_eval(ff_elem w, struct Polynomial pol, uint32_t p) {
    // We take the convention that the empty polynomial is the same as 0
    if (pol.size == 0) {
        return 0;
    }

    ff_elem res = 0;
    for (int i = pol.size - 1; i > 0; i--) {
        res = ff_mul(res, pol.coeffs[i], p);
        res = ff_add(res, w, p);
    }
    return ff_add(res, pol.coeffs[0], p);
}