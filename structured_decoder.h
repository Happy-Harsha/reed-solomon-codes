
#ifndef STRUCTURED_DECODER_H
#define STRUCTURED_DECODER_H

#include "Matrix_ff.h"
#include "Word.h"
#include "finite_field_arithmetic.h"

/* Gaussian elimination on an augmented matrix. */
struct Word gaussian_elimination_augmented(
    struct MatrixFF A,
    uint32_t p
);

/* Construct a Vandermonde matrix. */
struct MatrixFF vandermonde_matrix(
    struct Word points,
    int n,
    uint32_t p
);

/* Compute the inverse DFT of the received codeword. */
struct Word build_wb_transformed_word(
    struct Word received,
    uint32_t p,
    ff_elem alpha
);

/* Construct only the bottom block of the WB system. */
struct MatrixFF build_wb_bottom_system(
    struct Word transformed,
    int n,
    uint32_t p
);

#endif

