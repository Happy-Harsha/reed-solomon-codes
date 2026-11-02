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

struct Word codeword_v2(struct Word P, struct Word inter_points, uint32_t p) {
    // If P is constant
    if (P.size == 1) {
        struct Word res = new_word(inter_points.size);
        for (int i = 0; i < res.size; i++) {
            res.elts[i] = P.elts[0];
        }
        return res;
    }

    // Computation of Pe : the polynomial with only even coefficiants
    struct Word Pe = new_word(P.size/2 + P.size%2);
    for (int i = 0; i < Pe.size; i++) {
        Pe.elts[i] = P.elts[2*i];
    }

    // Computation of Po : the polynomial with only odd coefficiants
    struct Word Po = new_word(P.size/2);
    for (int i = 0; i < Po.size; i++) {
        Po.elts[i] = P.elts[2*i+1];
    }

    // Squaring the interpolation points
    struct Word squared_interp_points = copy_word(inter_points);
    for (int i = 0; i < squared_interp_points.size; i++) {
        squared_interp_points.elts[i] = ff_mul(squared_interp_points.elts[i], squared_interp_points.elts[i], p);
    }

    struct Word cw_e = codeword_v2(Pe, squared_interp_points, p);
    struct Word cw_o = codeword_v2(Po, squared_interp_points, p);

    struct Word res = new_word(inter_points.size);
    for (int i = 0; i < inter_points.size; i++) {
        // res.elts[i] = cw_e.elts[i] + inter_points.elts[i] * cw_o.elts[i]
        res.elts[i] = ff_add(cw_e.elts[i], ff_mul(inter_points.elts[i], cw_o.elts[i], p), p);
    }

    free(cw_e.elts);
    free(cw_o.elts);
    free(Po.elts);
    free(Pe.elts);
    return res;
}





struct Word decoding(struct Word coded, struct Word inter_points, uint32_t p) {
    struct MatrixFF M = new_empty_matrix(inter_points.size, coded.size);
    for (int line=0; line < inter_points.size; line++) {
        ff_elem a = 1;
        for (int col=0; col < coded.size; col++) {
            set(M, line, col, a);
            a = ff_mul(inter_points.elts[line], a, p);
        }
    }

    struct Word result = gaussian_elimination(M, coded, p);
    free(M.data);
    return result;
}
