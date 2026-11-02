#ifndef WORD_H
#define WORD_H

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

/* Creates a new word filled with zeros */
struct Word new_word(int size);

struct Word copy_word(struct Word w);
bool equals(struct Word w1, struct Word w2);
void print_word(struct Word w);




#endif
