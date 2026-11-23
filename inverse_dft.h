
#ifndef INVERSE_DFT_H
#define INVERSE_DFT_H

#include "Word.h"
#include "finite_field_arithmetic.h"

struct Word inverse_dft(
    struct Word values,
    ff_elem alpha,
    uint32_t p
);

#endif

