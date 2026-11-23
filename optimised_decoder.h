
#ifndef OPTIMISED_DECODER_H
#define OPTIMISED_DECODER_H

#include "Word.h"
#include "finite_field_arithmetic.h"

/*
 * Optimised Welch-Berlekamp decoder.
 *
 * received: received codeword
 * n: original message polynomial degree bound
 * p: prime defining the finite field
 * alpha: primitive N-th root of unity
 *
 * Returns the decoded message polynomial.
 * Returns an empty Word if decoding fails.
 */
struct Word optimised_decoding(
    struct Word received,
    int n,
    uint32_t p,
    ff_elem alpha
);

#endif

