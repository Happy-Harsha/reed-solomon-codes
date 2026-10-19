#include "Word.h"



struct Word new_word(int size) {
    struct Word res;
    res.size = size;
    res.elts = (ff_elem*) calloc(size, sizeof(ff_elem)); // calloc fills the memory with zeros
    return res;
}

struct Word copy_word(struct Word w) {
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