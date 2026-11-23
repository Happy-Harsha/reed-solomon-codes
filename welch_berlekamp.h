
#ifndef WELCH_BERLEKAMP_H
#define WELCH_BERLEKAMP_H

#include "Word.h"
#include "finite_field_arithmetic.h"

/*
 * Welch-Berlekamp decoding.
 *
 * received: received codeword (N values)
 * points:   evaluation points (N values)
 * n:        number of coefficients in the original polynomial
 * p:        prime modulus
 *
 * Returns:
 *   The recovered polynomial as a Word of size n.
 *   An empty Word (size 0) if decoding fails.
 */
struct Word welch_berlekamp(
    struct Word received,
    struct Word points,
    int n,
    uint32_t p
);

#endif
