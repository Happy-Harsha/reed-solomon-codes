
#define _POSIX_C_SOURCE 200809L

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>

#include "Word.h"
#include "implementation.h"
#include "welch_berlekamp.h"
#include "optimised_decoder.h"

/* ---------- Basic utilities ---------- */

static int is_prime(uint32_t p)
{
    if (p < 2) return 0;

    for (uint32_t i = 2; i * i <= p; i++)
        if (p % i == 0) return 0;

    return 1;
}

static uint32_t mod_pow(uint32_t a, uint32_t e, uint32_t p)
{
    uint64_t result = 1;
    uint64_t base = a % p;

    while (e) {
        if (e & 1) result = result * base % p;
        base = base * base % p;
        e >>= 1;
    }

    return (uint32_t)result;
}

static uint32_t find_root(uint32_t p, uint32_t N)
{
    for (uint32_t a = 2; a < p; a++)
        if (mod_pow(a, N, p) == 1 &&
            mod_pow(a, N / 2, p) != 1)
            return a;

    return 0;
}

static uint32_t random_value(uint32_t limit)
{
    return (uint32_t)rand() % limit;
}

static int equal_words(struct Word a, struct Word b)
{
    if (a.size != b.size) return 0;

    for (int i = 0; i < a.size; i++)
        if (a.elts[i] != b.elts[i])
            return 0;

    return 1;
}

static struct Word generate_points(uint32_t N,
                                   uint32_t alpha,
                                   uint32_t p)
{
    struct Word points = new_word(N);
    uint32_t x = 1;

    for (uint32_t i = 0; i < N; i++) {
        points.elts[i] = x;
        x = (uint32_t)((uint64_t)x * alpha % p);
    }

    return points;
}

static struct Word random_polynomial(uint32_t n, uint32_t p)
{
    struct Word w = new_word(n);

    for (uint32_t i = 0; i < n; i++)
        w.elts[i] = random_value(p);

    return w;
}

/* ---------- Error generation ---------- */

/*
 * Introduce exactly e errors at distinct positions.
 *
 * magnitude is the symmetric field magnitude:
 * delta = magnitude or p - magnitude.
 */
static void introduce_errors(struct Word received,
                             uint32_t N,
                             uint32_t e,
                             uint32_t magnitude,
                             uint32_t p)
{
    uint32_t *positions = malloc(N * sizeof(uint32_t));

    if (!positions) {
        fprintf(stderr, "Memory allocation failed.\n");
        exit(EXIT_FAILURE);
    }

    for (uint32_t i = 0; i < N; i++)
        positions[i] = i;

    /* Shuffle positions */
    for (uint32_t i = N - 1; i > 0; i--) {
        uint32_t j = random_value(i + 1);

        uint32_t temp = positions[i];
        positions[i] = positions[j];
        positions[j] = temp;
    }

    for (uint32_t i = 0; i < e; i++) {
        uint32_t delta = magnitude;

        if (random_value(2))
            delta = p - magnitude;

        uint32_t pos = positions[i];

        received.elts[pos] =
            (received.elts[pos] + delta) % p;
    }

    free(positions);
}

/* ---------- Timing ---------- */

static uint64_t get_time_ns(void)
{
    struct timespec ts;

    clock_gettime(CLOCK_MONOTONIC, &ts);

    return (uint64_t)ts.tv_sec * 1000000000ULL +
           (uint64_t)ts.tv_nsec;
}

/* ---------- One paired experiment ---------- */

/*
 * Both decoders receive exactly the same corrupted codeword.
 * Only decoder execution time is measured.
 *
 * Results are written directly into the CSV file.
 */
static void run_trial(FILE *csv,
                      uint32_t p,
                      uint32_t N,
                      uint32_t n,
                      uint32_t alpha,
                      uint32_t e,
                      uint32_t magnitude,
                      struct Word points,
                      uint32_t trial,
                      const char *experiment)
{
    struct Word original = random_polynomial(n, p);
    struct Word encoded = codeword(original, points, p);
    struct Word received = copy_word(encoded);

    introduce_errors(received, N, e, magnitude, p);

    /* Standard Welch-Berlekamp decoder */
    uint64_t start = get_time_ns();

    struct Word standard =
        welch_berlekamp(received, points, n, p);

    uint64_t standard_time = get_time_ns() - start;

    int standard_ok = equal_words(original, standard);

    /* Optimised decoder */
    start = get_time_ns();

    struct Word optimised =
        optimised_decoding(received, n, p, alpha);

    uint64_t optimised_time = get_time_ns() - start;

    int optimised_ok = equal_words(original, optimised);

    /* Write standard decoder results */
    fprintf(csv,
            "%s,%u,%u,%u,%u,%u,%u,standard,%llu,%d\n",
            experiment, p, N, n, e, magnitude, trial,
            (unsigned long long)standard_time, standard_ok);

    /* Write optimised decoder results */
    fprintf(csv,
            "%s,%u,%u,%u,%u,%u,%u,optimised,%llu,%d\n",
            experiment, p, N, n, e, magnitude, trial,
            (unsigned long long)optimised_time, optimised_ok);

    free(original.elts);
    free(encoded.elts);
    free(received.elts);
    free(standard.elts);
    free(optimised.elts);
}

/* ---------- Main experiment ---------- */

int main(int argc, char **argv)
{
    uint32_t trials = 20;

    if (argc > 1) {
        char *end;
        unsigned long value = strtoul(argv[1], &end, 10);

        if (*argv[1] == '\0' || *end != '\0' ||
            value == 0 || value > UINT32_MAX) {
            fprintf(stderr, "Invalid trial count.\n");
            return EXIT_FAILURE;
        }

        trials = (uint32_t)value;
    }

    srand((unsigned int)time(NULL));

    /* Create CSV file */
    FILE *csv = fopen("monte_carlo_results.csv", "w");

    if (csv == NULL) {
        perror("Could not create monte_carlo_results.csv");
        return EXIT_FAILURE;
    }

    /* Write CSV header */
    fprintf(csv,
            "experiment,p,N,n,e,magnitude,trial,decoder,time_ns,success\n");

    fprintf(stderr, "Running Monte Carlo experiments...\n");
    fprintf(stderr, "Trials per data point: %u\n", trials);

    for (uint32_t p = 3; p < 100; p++) {

        if (!is_prime(p)) continue;

        for (uint32_t N = 2; N < 100; N *= 2) {

            if ((p - 1) % N != 0) continue;

            uint32_t alpha = find_root(p, N);
            if (!alpha) continue;

            struct Word points = generate_points(N, alpha, p);

            fprintf(stderr, "Testing p=%u, N=%u\n", p, N);

            /*
             * EXPERIMENT 1:
             * Message size versus decoding time.
             *
             * Fix the number of errors at one.
             * Vary n from 1 to N-2.
             */
            if (N >= 3) {
                for (uint32_t n = 1; n <= N - 2; n++) {
                    for (uint32_t t = 0; t < trials; t++) {
                        run_trial(csv, p, N, n, alpha,
                                  1, 1, points, t,
                                  "message_size");
                    }
                }
            }

            /*
             * Use n approximately N/2 for the
             * remaining two experiments.
             */
            uint32_t n = N / 2;
            if (n == 0) n = 1;

            uint32_t max_errors = (N - n) / 2;

            /*
             * EXPERIMENT 2:
             * Error magnitude versus decoding time.
             *
             * Fix the number of errors at one.
             * Test every possible symmetric magnitude.
             */
            if (max_errors >= 1) {
                for (uint32_t magnitude = 1;
                     magnitude <= p / 2;
                     magnitude++) {

                    for (uint32_t t = 0; t < trials; t++) {
                        run_trial(csv, p, N, n, alpha,
                                  1, magnitude, points, t,
                                  "error_magnitude");
                    }
                }
            }

            /*
             * EXPERIMENT 3:
             * Number of errors versus decoding time.
             *
             * Fix the error magnitude at one.
             * Vary e from zero to the correction limit.
             */
            for (uint32_t e = 0; e <= max_errors; e++) {
                for (uint32_t t = 0; t < trials; t++) {
                    run_trial(csv, p, N, n, alpha,
                              e, 1, points, t,
                              "error_count");
                }
            }

            free(points.elts);
        }
    }

    /* Close CSV file */
    fclose(csv);

    fprintf(stderr, "All experiments completed.\n");
    fprintf(stderr, "Results saved in monte_carlo_results.csv\n");

    return EXIT_SUCCESS;
}

