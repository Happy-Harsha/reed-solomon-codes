
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <time.h>

#include "Word.h"
#include "finite_field_arithmetic.h"
#include "implementation.h"
#include "welch_berlekamp.h"
#include "optimised_decoder.h"

/* --------------------------------------------------
   MATHEMATICAL VALIDATION
   -------------------------------------------------- */

static int is_prime(uint32_t p)
{
    if (p < 2)
        return 0;

    if (p == 2)
        return 1;

    if (p % 2 == 0)
        return 0;

    for (uint64_t i = 3; i <= p / i; i += 2)
    {
        if (p % i == 0)
            return 0;
    }

    return 1;
}

static int is_power_of_two(int N)
{
    return N > 0 && (N & (N - 1)) == 0;
}

/* Find alpha with multiplicative order exactly N. */

static ff_elem find_root_of_order(int N, uint32_t p)
{
    if (!is_power_of_two(N) || N < 2)
        return 0;

    if ((p - 1) % (uint32_t)N != 0)
        return 0;

    for (uint64_t a = 2; a < p; a++)
    {
        if (ff_pow((int64_t)a, N, p) == 1 &&
            ff_pow((int64_t)a, N / 2, p) != 1)
        {
            return (ff_elem)a;
        }
    }

    return 0;
}

/* --------------------------------------------------
   RANDOM NUMBER GENERATION
   -------------------------------------------------- */

static uint64_t random_u64(void)
{
    uint64_t value = 0;

    for (int i = 0; i < 3; i++)
    {
        value = (value << 21) ^ (uint64_t)(unsigned)rand();
    }

    return value;
}

/* --------------------------------------------------
   WORD UTILITIES
   -------------------------------------------------- */

static int words_match(struct Word a, struct Word b)
{
    if (a.size != b.size)
        return 0;

    for (int i = 0; i < a.size; i++)
    {
        if (a.elts[i] != b.elts[i])
            return 0;
    }

    return 1;
}

static void display_polynomial(struct Word polynomial)
{
    printf("P(x) = ");

    for (int i = 0; i < polynomial.size; i++)
    {
        printf("%u", polynomial.elts[i]);

        if (i > 0)
            printf("x^%d", i);

        if (i != polynomial.size - 1)
            printf(" + ");
    }

    printf("\n");
}

/* --------------------------------------------------
   GENERATE EVALUATION POINTS
   -------------------------------------------------- */

static struct Word generate_points(
    int N,
    uint32_t p,
    ff_elem alpha)
{
    struct Word points = new_word(N);

    for (int i = 0; i < N; i++)
        points.elts[i] = ff_pow(alpha, i, p);

    return points;
}

/* --------------------------------------------------
   INTRODUCE RANDOM ERRORS
   -------------------------------------------------- */

static void introduce_errors(
    struct Word received,
    int error_count,
    uint32_t p)
{
    int N = received.size;

    int *positions = malloc((size_t)N * sizeof(int));

    if (positions == NULL)
    {
        fprintf(stderr, "Memory allocation failed.\n");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < N; i++)
        positions[i] = i;

    /* Select distinct random positions. */

    for (int i = N - 1; i > 0; i--)
    {
        int j = (int)(random_u64() % ((uint64_t)i + 1));

        int temp = positions[i];
        positions[i] = positions[j];
        positions[j] = temp;
    }

    for (int i = 0; i < error_count; i++)
    {
        int position = positions[i];

        /* Random non-zero error value. */

        ff_elem error =
            (ff_elem)(1 + random_u64() % (p - 1));

        received.elts[position] =
            ff_add(received.elts[position], error, p);

        printf("Error %d introduced at position %d\n",
               i + 1, position);
    }

    free(positions);
}

/* --------------------------------------------------
   INTERACTIVE IMPLEMENTATION FUNCTION
   -------------------------------------------------- */

int run_interactive_decoder(void)
{
    uint64_t p_input;
    int N, n, error_count;

    printf("\n");
    printf("============================================\n");
    printf("       REED-SOLOMON DECODING PROGRAMME\n");
    printf("============================================\n");

    /* STEP 1: FINITE FIELD */

    printf("\nSTEP 1: FINITE FIELD\n");
    printf("Enter prime number p: ");

    if (scanf("%" SCNu64, &p_input) != 1 ||
        p_input < 2 || p_input > UINT32_MAX)
    {
        printf("Invalid p.\n");
        return EXIT_FAILURE;
    }

    uint32_t p = (uint32_t)p_input;

    if (!is_prime(p))
    {
        printf("Error: p must be prime.\n");
        return EXIT_FAILURE;
    }

    printf("Using finite field F_%u.\n", p);

    /* STEP 2: CODE PARAMETERS */

    printf("\nSTEP 2: REED-SOLOMON CODE PARAMETERS\n");

    printf("Enter code length N: ");

    if (scanf("%d", &N) != 1 || N < 2)
    {
        printf("Invalid N.\n");
        return EXIT_FAILURE;
    }

    if ((uint64_t)N > (uint64_t)p - 1)
    {
        printf("Error: N must satisfy N <= p - 1.\n");
        return EXIT_FAILURE;
    }

    if (!is_power_of_two(N))
    {
        printf("Error: N must be a power of two for this programme.\n");
        return EXIT_FAILURE;
    }

    if ((p - 1) % (uint32_t)N != 0)
    {
        printf("Error: N must divide p - 1.\n");
        return EXIT_FAILURE;
    }

    printf("Enter message length n: ");

    if (scanf("%d", &n) != 1 || n < 1 || n > N)
    {
        printf("Invalid n. It must satisfy 1 <= n <= N.\n");
        return EXIT_FAILURE;
    }

    int maximum_errors = (N - n) / 2;

    printf("Maximum correctable errors: %d\n", maximum_errors);

    /* STEP 3: FIND ROOT OF UNITY */

    printf("\nSTEP 3: ROOT OF UNITY\n");

    ff_elem alpha = find_root_of_order(N, p);

    if (alpha == 0)
    {
        printf("Could not find a root of order N.\n");
        return EXIT_FAILURE;
    }

    printf("Found alpha = %u\n", alpha);
    printf("alpha^N mod p = %u\n", ff_pow(alpha, N, p));
    printf("alpha^(N/2) mod p = %u\n",
           ff_pow(alpha, N / 2, p));

    /* STEP 4: INPUT POLYNOMIAL */

    printf("\nSTEP 4: INPUT MESSAGE POLYNOMIAL\n");

    struct Word original = new_word(n);

    printf("Enter coefficients in ascending order:\n");
    printf("P(x) = a0 + a1*x + ... + a(n-1)*x^(n-1)\n");

    for (int i = 0; i < n; i++)
    {
        uint64_t coefficient;

        printf("a%d = ", i);

        if (scanf("%" SCNu64, &coefficient) != 1 ||
            coefficient >= p)
        {
            printf("Invalid coefficient. It must be in F_p.\n");
            free(original.elts);
            return EXIT_FAILURE;
        }

        original.elts[i] = (ff_elem)coefficient;
    }

    printf("\nOriginal polynomial:\n");
    display_polynomial(original);

    /* STEP 5: NUMBER OF ERRORS */

    printf("\nSTEP 5: ERROR GENERATION\n");

    printf("Enter number of errors (0 to %d): ",
           maximum_errors);

    if (scanf("%d", &error_count) != 1 ||
        error_count < 0 ||
        error_count > maximum_errors)
    {
        printf("Invalid number of errors.\n");
        free(original.elts);
        return EXIT_FAILURE;
    }

    /* STEP 6: GENERATE EVALUATION POINTS */

    printf("\nSTEP 6: GENERATING EVALUATION POINTS\n");

    struct Word points = generate_points(N, p, alpha);

    printf("Generated %d distinct evaluation points.\n", N);

    /* STEP 7: ENCODING */

    printf("\nSTEP 7: ENCODING\n");

    struct Word encoded = codeword(original, points, p);

    printf("Polynomial successfully encoded.\n");

    /* STEP 8: INTRODUCE ERRORS */

    printf("\nSTEP 8: INTRODUCING ERRORS\n");

    struct Word received = copy_word(encoded);

    introduce_errors(received, error_count, p);

    printf("Error generation completed.\n");

    /* STEP 9: STANDARD DECODER */

    printf("\nSTEP 9: STANDARD WELCH-BERLEKAMP DECODER\n");

    clock_t standard_start = clock();

    struct Word standard_result =
        welch_berlekamp(received, points, n, p);

    clock_t standard_end = clock();

    double standard_time =
        (double)(standard_end - standard_start) / CLOCKS_PER_SEC;

    int standard_correct =
        words_match(original, standard_result);

    printf("Standard decoder execution time: %.6f seconds\n",
           standard_time);

    printf("Standard decoder result: %s\n",
           standard_correct ? "SUCCESS" : "FAILURE");

    printf("Recovered polynomial:\n");
    display_polynomial(standard_result);

    /* STEP 10: OPTIMISED DECODER */

    printf("\nSTEP 10: OPTIMISED DECODER\n");

    clock_t optimised_start = clock();

    struct Word optimised_result =
        optimised_decoding(received, n, p, alpha);

    clock_t optimised_end = clock();

    double optimised_time =
        (double)(optimised_end - optimised_start) /
        CLOCKS_PER_SEC;

    int optimised_correct =
        words_match(original, optimised_result);

    printf("Optimised decoder execution time: %.6f seconds\n",
           optimised_time);

    printf("Optimised decoder result: %s\n",
           optimised_correct ? "SUCCESS" : "FAILURE");

    printf("Recovered polynomial:\n");
    display_polynomial(optimised_result);

    /* STEP 11: COMPARISON */

    printf("\n============================================\n");
    printf("             FINAL COMPARISON\n");
    printf("============================================\n");

    printf("Standard decoder:  %.6f seconds | %s\n",
           standard_time,
           standard_correct ? "CORRECT" : "INCORRECT");

    printf("Optimised decoder: %.6f seconds | %s\n",
           optimised_time,
           optimised_correct ? "CORRECT" : "INCORRECT");

    if (optimised_time > 0.0)
    {
        printf("Speedup: %.3fx\n",
               standard_time / optimised_time);
    }

    printf("\nOriginal polynomial:\n");
    display_polynomial(original);

    printf("\nFinal decoded polynomial (optimised decoder):\n");
    display_polynomial(optimised_result);

    printf("\n============================================\n");

    if (standard_correct && optimised_correct)
        printf("BOTH DECODERS RECOVERED THE ORIGINAL MESSAGE.\n");
    else
        printf("DECODING VERIFICATION FAILED.\n");

    printf("============================================\n");

    /* STEP 12: FREE MEMORY */

    free(original.elts);
    free(points.elts);
    free(encoded.elts);
    free(received.elts);
    free(standard_result.elts);
    free(optimised_result.elts);

    return (standard_correct && optimised_correct)
        ? EXIT_SUCCESS
        : EXIT_FAILURE;
}

int main(void)
{
    srand((unsigned int)time(NULL));

    return run_interactive_decoder();
}

