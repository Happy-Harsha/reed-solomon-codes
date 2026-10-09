#include "implementation.h"


struct Word new_word(int size) {
    struct Word res;
    res.size = size;
    res.elts = (ff_elem*) calloc(size, sizeof(ff_elem)); // calloc fills the memory with zeros
    return res;
}

struct Word copy(struct Word w) {
    struct Word res;
    res.size = w.size;
    res.elts = (ff_elem*) malloc(sizeof(ff_elem) * w.size);
    for (int i=0; i < w.size; i++) {
        res.elts[i] = w.elts[i];
    }
    return res;
}

bool equals(struct Word w1, struct Word w2) {
    if (w1.size != w2.size) {
        return false;
    }
    for (int i=0; i < w1.size; i++) {
        if (w1.elts[i] != w2.elts[i]) {
            return false;
        }
    }
    return true;
}

void print_word(struct Word w) {
    printf("(");
    for (int i=0; i<w.size; i++) {
        printf("%d", w.elts[i]);
        if (i < w.size-1) {
            printf(" ");
        }
    }
    printf(")");
}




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