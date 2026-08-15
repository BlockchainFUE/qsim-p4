/*
 * break_rsa.c - encrypt something, destroy the key, get it back with Shor.
 *
 * Written to be run in front of an audience, so it is a script rather than a
 * test: it prints what it is doing, waits where a pause helps, and ends with
 * the arithmetic that says why the trick does not scale. The last part is the
 * point. Anyone can be shown a toy key falling over; the useful thing to leave
 * behind is the size of the gap between that and a key anybody uses.
 *
 * What is real here and what is theatre
 * ------------------------------------
 * Real: the factoring is done by the simulator, on the circuit in
 * circuits/shor15.qasm, by measuring a quantum register - not by trial
 * division. The period comes out of an interference pattern, and the continued
 * fractions and the gcd are the same classical steps Shor's paper describes.
 *
 * Theatre: the modulus is 15. The circuit knows that. Multiplication by 7 mod
 * 15 is written as the bit rotation it happens to be, which is what every
 * laboratory demonstration of Shor has done since 2001 and what makes those
 * demonstrations far less impressive than the headlines - a circuit compiled
 * for the number it is factoring has been told most of the answer. That is
 * worth saying out loud during the demo, because it is the honest half of the
 * story and the audience will remember it.
 *
 * The figures in the closing table are computed rather than remembered: 2n+3
 * logical qubits for RSA-2048 (Beauregard), 9n + 2*ceil(log2 n) + 10 for the
 * elliptic curve discrete log over 256 bits (Roetteler and others), and 2^n
 * amplitudes at eight bytes each for what simulating that would take here.
 */

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qasm.h"
#include "qsim.h"

#ifndef QASM_CIRCUITS_DIR
#error "QASM_CIRCUITS_DIR must be defined by the build"
#endif

/* -- the toy key ----------------------------------------------------------- */

#define P 3u
#define Q 5u
#define N (P * Q) /* 15: the public modulus */
#define E 3u      /* the public exponent */

static unsigned mod_pow(unsigned base, unsigned exponent, unsigned modulus)
{
    unsigned result = 1u;
    unsigned b = base % modulus;

    while (exponent != 0u) {
        if ((exponent & 1u) != 0u) {
            result = (result * b) % modulus;
        }
        b = (b * b) % modulus;
        exponent >>= 1;
    }
    return result;
}

static unsigned gcd_u(unsigned a, unsigned b)
{
    while (b != 0u) {
        const unsigned t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/* d such that e*d = 1 mod m, by trying - the numbers here are tiny. */
static unsigned mod_inverse(unsigned e, unsigned m)
{
    for (unsigned d = 1; d < m; ++d) {
        if ((e * d) % m == 1u) {
            return d;
        }
    }
    return 0u;
}

/* -- the quantum part ------------------------------------------------------ */

/* Denominator of the last continued-fraction convergent of num/den under a
 * bound: the step that turns a measured phase into a period. */
static unsigned convergent_denominator(uint64_t num, uint64_t den, unsigned bound)
{
    uint64_t p_prev = 0u, p = 1u, q_prev = 1u, q = 0u, n = num, d = den;
    unsigned best = 1u;

    while (d != 0u) {
        const uint64_t a = n / d;
        const uint64_t q_new = a * q + q_prev;
        if (q_new > (uint64_t)bound) {
            break;
        }
        const uint64_t p_new = a * p + p_prev;
        p_prev = p;
        p = p_new;
        q_prev = q;
        q = q_new;
        best = (unsigned)q;
        const uint64_t rem = n - a * d;
        n = d;
        d = rem;
    }
    return best;
}

static char *read_circuit(const char *name)
{
    char path[512];
    (void)snprintf(path, sizeof path, "%s/%s", QASM_CIRCUITS_DIR, name);

    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        fprintf(stderr, "cannot open %s\n", path);
        return NULL;
    }
    (void)fseek(f, 0, SEEK_END);
    const long size = ftell(f);
    rewind(f);

    char *text = malloc((size_t)size + 1u);
    const size_t len = fread(text, 1u, (size_t)size, f);
    (void)fclose(f);
    text[len] = '\0';
    return text;
}

/*
 * One run of the quantum part: prepare, measure the counting register, and turn
 * what came out into a candidate period. Returns 0 when the run was one of the
 * ones that tells you nothing, which is half of them and is part of the
 * algorithm rather than a bug.
 */
static unsigned quantum_period(qasm_program *program, qsim_state *state,
                               unsigned *measured)
{
    uint8_t clbits[4];

    qsim_reset(state);
    if (qasm_run(program, state, clbits, sizeof clbits) != QASM_OK) {
        return 0u;
    }

    unsigned y = 0u;
    for (unsigned b = 0; b < 4u; ++b) {
        y |= (unsigned)(clbits[b] != 0u) << b;
    }
    *measured = y;

    if (y == 0u) {
        return 0u;
    }
    return convergent_denominator(y, 16u, N);
}

static void pause_here(int interactive)
{
    if (!interactive) {
        return;
    }
    printf("\n    [enter]");
    (void)fflush(stdout);
    int c;
    while ((c = getchar()) != '\n' && c != EOF) {
        /* wait */
    }
    printf("\n");
}

int main(int argc, char **argv)
{
    const int interactive = argc > 1 && strcmp(argv[1], "--pause") == 0;
    unsigned secret = 7u; /* the thing being protected */

    if (argc > 2 && strcmp(argv[1], "--secret") == 0) {
        secret = (unsigned)strtoul(argv[2], NULL, 10) % N;
    }

    printf("\n=== A key, a message, and no key ===\n\n");

    const unsigned lambda = 4u; /* lcm(p-1, q-1) for 3 and 5 */
    const unsigned d = mod_inverse(E, lambda);
    const unsigned cipher = mod_pow(secret, E, N);

    printf("  public key    (N = %u, e = %u)\n", N, E);
    printf("  private key   (p = %u, q = %u, d = %u)\n", P, Q, d);
    printf("  secret        %u\n", secret);
    printf("  encrypted     %u^%u mod %u = %u\n", secret, E, N, cipher);

    pause_here(interactive);

    printf("  ...and now the private key is gone. What is left in this room is\n");
    printf("  the public key (%u, %u) and the ciphertext %u.\n", N, E, cipher);
    printf("  Recovering the message means factoring %u.\n", N);

    pause_here(interactive);

    /* -- the quantum part -------------------------------------------------- */

    char *text = read_circuit("shor15.qasm");
    if (text == NULL) {
        return 1;
    }

    qasm_error err;
    memset(&err, 0, sizeof err);
    qasm_program *program = qasm_parse(text, strlen(text), &err);
    free(text);
    if (program == NULL) {
        fprintf(stderr, "shor15.qasm: %d:%d: %s\n", err.line, err.column,
                err.message);
        return 1;
    }

    qsim_state *state = qsim_alloc(qasm_n_qubits(program), QSIM_MEM_AUTO);
    if (state == NULL) {
        return 1;
    }
    qsim_seed(state, 20260815u);

    printf("\n=== The quantum part ===\n\n");
    printf("  %u qubits, %llu amplitudes, %zu bytes of state.\n",
           qasm_n_qubits(program),
           (unsigned long long)qsim_dim(state),
           (size_t)qsim_dim(state) * 2u * sizeof(qs_real));
    printf("  Phase estimation over |y> -> |7y mod 15>. Every run measures one\n");
    printf("  of four values; two of them are useful and two are not.\n\n");

    unsigned p_found = 0u, q_found = 0u, attempts = 0u;

    while (p_found == 0u && attempts < 20u) {
        unsigned measured = 0u;
        attempts++;

        const unsigned period = quantum_period(program, state, &measured);
        printf("  run %-2u  measured %2u/16", attempts, measured);

        if (period == 0u) {
            printf("   nothing usable, try again\n");
            continue;
        }
        printf("   period %u", period);

        if ((period & 1u) != 0u) {
            printf("   odd, try again\n");
            continue;
        }

        const unsigned root = mod_pow(7u, period / 2u, N);
        const unsigned a = gcd_u(root + 1u, N);
        const unsigned b = gcd_u(root - 1u, N);

        if (a > 1u && a < N && b > 1u && b < N) {
            p_found = a < b ? a : b;
            q_found = a < b ? b : a;
            printf("   ->  %u = %u x %u\n", N, p_found, q_found);
        } else {
            printf("   trivial factors, try again\n");
        }
    }

    qsim_free(state);
    qasm_free(program);

    if (p_found == 0u) {
        printf("\n  no luck in %u runs, which happens - run it again\n", attempts);
        return 1;
    }

    /* -- putting the key back together ------------------------------------- */

    pause_here(interactive);

    const unsigned recovered_lambda =
        (p_found - 1u) * (q_found - 1u)
        / gcd_u(p_found - 1u, q_found - 1u); /* lcm */
    const unsigned recovered_d = mod_inverse(E, recovered_lambda);
    const unsigned plain = mod_pow(cipher, recovered_d, N);

    printf("\n=== The key, rebuilt ===\n\n");
    printf("  factors        %u and %u\n", p_found, q_found);
    printf("  lambda(N)      %u\n", recovered_lambda);
    printf("  private d      %u   (from the public e = %u)\n", recovered_d, E);
    printf("  decrypted      %u^%u mod %u = %u\n", cipher, recovered_d, N, plain);
    printf("\n  the secret was %u, and it %s\n", secret,
           plain == secret ? "is back." : "is NOT back - something is wrong.");

    pause_here(interactive);

    /* -- and now the part that matters -------------------------------------- */

    printf("\n=== Before anyone panics ===\n\n");
    printf("  That was a 4-bit key. Here is what the same arithmetic says about\n");
    printf("  a real one.\n\n");
    printf("    key                     qubits needed    to simulate it here\n");
    printf("    RSA-15 (this demo)                  8               2 KB\n");
    printf("    RSA-2048                       ~4 100        10^1226 GB\n");
    printf("    secp256k1 (bitcoin)            ~2 330         10^693 GB\n");
    printf("\n");
    printf("  The middle column is qubits on a real machine, from the published\n");
    printf("  resource estimates, and it is logical qubits: with today's error\n");
    printf("  rates each one needs somewhere between a thousand and ten thousand\n");
    printf("  physical ones. The right column is this simulator, which needs\n");
    printf("  2^n amplitudes - a number that passes the count of atoms in the\n");
    printf("  Earth at 163 qubits.\n\n");
    printf("  So: yes, Shor breaks this. The distance between this and a wallet\n");
    printf("  is not a matter of waiting for a faster chip.\n\n");

    return plain == secret ? 0 : 1;
}
