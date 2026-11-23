
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>

#include "Word.h"
#include "finite_field_arithmetic.h"
#include "inverse_dft.h"
#include "optimised_decoder.h"

int main(void)
{
    const int N = 65536;
    const int n = 64512;
    const uint32_t p = 65537;
    const ff_elem alpha = 3;
    const int t = (N - n) / 2;

    printf("====================================\n");
    printf("LARGE CASE TEST\n");
    printf("====================================\n");
    printf("N = %d\n", N);
    printf("n = %d\n", n);
    printf("p = %u\n", p);
    printf("alpha = %u\n", alpha);
    printf("Maximum correctable errors = %d\n\n", t);

    /* 1. Verify alpha */
    if (ff_pow(alpha, N, p) != 1 ||
        ff_pow(alpha, N / 2, p) == 1)
    {
        printf("ERROR: alpha does not have exact order N.\n");
        return 1;
    }

    printf("Alpha verification: PASSED\n");

    /* 2. Generate the original polynomial */
    struct Word original = new_word(n);

    for (int i = 0; i < n; i++)
    {
        original.elts[i] = (ff_elem)((17ULL * i + 5) % p);
    }

    /* 3. Pad the polynomial to length N */
    struct Word padded = new_word(N);

    for (int i = 0; i < n; i++)
    {
        padded.elts[i] = original.elts[i];
    }

    for (int i = n; i < N; i++)
    {
        padded.elts[i] = 0;
    }

    /* 4. Encode using the forward DFT */
    ff_elem alpha_inv = ff_inv(alpha, p);

    struct Word encoded = inverse_dft(padded, alpha_inv, p);

    for (int i = 0; i < N; i++)
    {
        encoded.elts[i] = ff_mul(encoded.elts[i], N, p);
    }

    printf("Encoding: COMPLETED\n");

    /* 5. Introduce exactly t errors */
    struct Word received = copy_word(encoded);

    for (int i = 0; i < t; i++)
    {
        int position = (i * 127) % N;
        ff_elem error = (ff_elem)(i + 1);

        received.elts[position] =
            ff_add(received.elts[position], error, p);
    }

    printf("Corruption: %d errors introduced\n", t);

    /* 6. Decode */
    printf("\nStarting optimised decoder...\n");

    clock_t start = clock();

    struct Word decoded =
        optimised_decoding(received, n, p, alpha);

    clock_t end = clock();

    double elapsed =
        (double)(end - start) / CLOCKS_PER_SEC;

    printf("\nDecoding time: %.6f seconds\n", elapsed);

    /* 7. Compare decoded polynomial with original */
    int correct = (decoded.size == original.size);

    if (correct)
    {
        for (int i = 0; i < n; i++)
        {
            if (decoded.elts[i] != original.elts[i])
            {
                correct = 0;
                break;
            }
        }
    }

    printf("\n====================================\n");
    printf("RESULTS\n");
    printf("====================================\n");
    printf("Errors introduced: %d\n", t);
    printf("Decoded polynomial size: %d\n", decoded.size);
    printf("Original polynomial size: %d\n", original.size);
    printf("Decoding successful: %s\n",
           correct ? "YES" : "NO");

    free(original.elts);
    free(padded.elts);
    free(encoded.elts);
    free(received.elts);
    free(decoded.elts);

    return correct ? 0 : 1;
}

