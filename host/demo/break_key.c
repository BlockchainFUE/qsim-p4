/*
 * break_key.c - a live demonstration: a real key file, a typed message, and
 * Shor's algorithm putting the key back together.
 *
 * The shape of it, for whoever is driving:
 *
 *   1. an RSA key pair is generated and written as PEM. It is a real PKCS#1
 *      file: `openssl rsa -in private.pem -text -noout` reads it and prints the
 *      primes, because a key is a key whatever its size
 *   2. a message is typed in and encrypted with the public key
 *   3. the private key file is deleted, on screen
 *   4. the modulus is factored on the simulator, by measuring a register
 *   5. the private key is rebuilt from the factors, written out again, and
 *      compared byte for byte with the file that was deleted
 *   6. the message comes back
 *
 * What is honest and what is not
 * ------------------------------
 * The period finding is real: a counting register in superposition, an oracle
 * applied to it, an inverse Fourier transform, and a measurement that lands on
 * a multiple of 2^n/r because of interference. The classical half - continued
 * fractions, gcd, rebuilding d - is Shor's paper.
 *
 * The oracle is a table. Multiplying by a mod N is a permutation of the work
 * register, and this applies it as one rather than building it out of Toffoli
 * gates. A real machine could not: it would need the circuit, which is
 * thousands of gates and the reason nobody has factored anything interesting.
 * Every "compiled" demonstration since 2001 has taken the same shortcut, and
 * saying so is what separates a demonstration from a claim.
 *
 * The size is the other honest part. This factors an eight-bit modulus in a
 * second on a laptop. The closing table says what the same arithmetic demands
 * of a key anybody uses, and the gap is not one a faster chip closes.
 */

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "explain.h"
#include "pem.h"
#include "qsim.h"
#include "qsim_platform.h"

/* -- small-number arithmetic ----------------------------------------------- */

static uint64_t mod_pow(uint64_t base, uint64_t exponent, uint64_t modulus)
{
    uint64_t result = 1u, b = base % modulus;

    while (exponent != 0u) {
        if ((exponent & 1u) != 0u) {
            result = (result * b) % modulus;
        }
        b = (b * b) % modulus;
        exponent >>= 1;
    }
    return result;
}

static uint64_t gcd_u(uint64_t a, uint64_t b)
{
    while (b != 0u) {
        const uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static uint64_t mod_inverse(uint64_t e, uint64_t m)
{
    for (uint64_t d = 1; d < m; ++d) {
        if ((e * d) % m == 1u) {
            return d;
        }
    }
    return 0u;
}

static unsigned bits_of(uint64_t n)
{
    unsigned b = 0u;
    while ((UINT64_C(1) << b) <= n) {
        b++;
    }
    return b;
}

/* -- PEM ------------------------------------------------------------------- */

/*
 * A real PKCS#1 key file, DER inside base64. Small enough to be absurd and
 * well-formed enough that openssl reads it without complaint, which is the
 * point: the audience sees the same file format their servers use. The DER and
 * base64 themselves live in pem.c, shared with the elliptic-curve demo.
 */

typedef struct {
    uint64_t p, q, n, e, d;
} rsa_key;

static void write_private_pem(const char *path, const rsa_key *k)
{
    der_buffer body = {{0}, 0u};
    der_integer(&body, 0u); /* version */
    der_integer(&body, k->n);
    der_integer(&body, k->e);
    der_integer(&body, k->d);
    der_integer(&body, k->p);
    der_integer(&body, k->q);
    der_integer(&body, k->d % (k->p - 1u));
    der_integer(&body, k->d % (k->q - 1u));
    der_integer(&body, mod_inverse(k->q % k->p, k->p));

    der_buffer der = {{0}, 0u};
    der_sequence(&der, &body);

    FILE *f = fopen(path, "wb");
    if (f == NULL) {
        return;
    }
    pem_write(f, NULL, "RSA PRIVATE KEY", &der);
    (void)fclose(f);
}

static void write_public_pem(const char *path, const rsa_key *k)
{
    der_buffer body = {{0}, 0u};
    der_integer(&body, k->n);
    der_integer(&body, k->e);

    der_buffer der = {{0}, 0u};
    der_sequence(&der, &body);

    FILE *f = fopen(path, "wb");
    if (f == NULL) {
        return;
    }
    pem_write(f, NULL, "RSA PUBLIC KEY", &der);
    (void)fclose(f);
}

static void show_file(const char *path)
{
    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        printf("      (gone)\n");
        return;
    }
    char line[256];
    while (fgets(line, sizeof line, f) != NULL) {
        printf("      %s", line);
    }
    (void)fclose(f);
}

/* Byte-for-byte, which is the claim being made. */
static int files_identical(const char *a, const char *b)
{
    FILE *fa = fopen(a, "rb");
    FILE *fb = fopen(b, "rb");
    if (fa == NULL || fb == NULL) {
        if (fa) { (void)fclose(fa); }
        if (fb) { (void)fclose(fb); }
        return 0;
    }
    int same = 1, ca, cb;
    do {
        ca = fgetc(fa);
        cb = fgetc(fb);
        if (ca != cb) {
            same = 0;
            break;
        }
    } while (ca != EOF);

    (void)fclose(fa);
    (void)fclose(fb);
    return same;
}

/* -- the quantum part ------------------------------------------------------ */

/*
 * Phase estimation over |y> -> |a*y mod N>. The counting register is twice the
 * width of the modulus, which is what makes the period resolvable; the work
 * register holds the number being multiplied.
 *
 * U^(2^j) is multiplication by a^(2^j) mod N, which is another permutation - so
 * the j-th step is one gate and not 2^j of them. That is the whole reason an
 * eight-bit modulus is a second of work rather than a week.
 */
static unsigned shor_period(uint64_t n_mod, uint64_t a, unsigned width,
                            uint64_t seed, int verbose)
{
    const unsigned counting = 2u * width;
    const unsigned work = width;
    const unsigned total = counting + work;

    qsim_state *s = qsim_alloc(total, QSIM_MEM_AUTO);
    if (s == NULL) {
        printf("  cannot allocate %u qubits\n", total);
        return 0u;
    }
    qsim_seed(s, seed);

    const uint32_t size = 1u << work;
    uint32_t *perm = malloc(size * sizeof *perm);
    uint8_t *visited = malloc(size);
    if (perm == NULL || visited == NULL) {
        free(perm);
        free(visited);
        qsim_free(s);
        return 0u;
    }

    /* |1> in the work register, and everything in superposition above it. */
    qsim_x(s, counting);
    for (unsigned j = 0; j < counting; ++j) {
        qsim_h(s, j);
    }

    const uint64_t t0 = qsim_plat_now_us();

    uint64_t factor = a % n_mod;
    for (unsigned j = 0; j < counting; ++j) {
        for (uint32_t y = 0; y < size; ++y) {
            perm[y] = y < n_mod ? (uint32_t)((factor * y) % n_mod) : y;
        }
        qsim_apply_perm(s, UINT64_C(1) << j, counting, work, perm, visited);
        factor = (factor * factor) % n_mod;

        if (verbose && (j % 4u == 3u || j + 1u == counting)) {
            printf("      multiplied by %" PRIu64 "^(2^%u) mod %" PRIu64 "\n",
                   a, j, n_mod);
            (void)fflush(stdout);
        }
    }

    /* Inverse Fourier transform over the counting register. */
    for (unsigned i = 0; i < counting / 2u; ++i) {
        qsim_swap(s, i, counting - 1u - i);
    }
    for (unsigned j = 0; j < counting; ++j) {
        for (unsigned m = 0; m < j; ++m) {
            const qs_real angle =
                (qs_real)(-3.14159265358979323846 / (double)(UINT64_C(1) << (j - m)));
            qsim_cp(s, m, j, angle);
        }
        qsim_h(s, j);
    }

    const double seconds = (double)(qsim_plat_now_us() - t0) / 1e6;

    uint64_t measured = 0u;
    for (unsigned j = 0; j < counting; ++j) {
        if (qsim_measure(s, j) != 0) {
            measured |= UINT64_C(1) << j;
        }
    }

    free(perm);
    free(visited);
    qsim_free(s);

    /* The measured value is r'/2^counting for some multiple; continued
     * fractions recover the denominator. */
    uint64_t p_prev = 0u, p = 1u, q_prev = 1u, q = 0u;
    uint64_t num = measured, den = UINT64_C(1) << counting;
    unsigned best = 1u;

    while (den != 0u) {
        const uint64_t k = num / den;
        const uint64_t q_new = k * q + q_prev;
        if (q_new > n_mod) {
            break;
        }
        const uint64_t p_new = k * p + p_prev;
        p_prev = p; p = p_new;
        q_prev = q; q = q_new;
        best = (unsigned)q;
        const uint64_t rem = num - k * den;
        num = den;
        den = rem;
    }

    if (verbose) {
        printf("      measured %" PRIu64 " of %" PRIu64 " in %.2f s"
               "  ->  period %u\n",
               measured, UINT64_C(1) << counting, seconds, best);
    }
    return best;
}

/* -- theatre --------------------------------------------------------------- */

static void pause_here(int interactive, const char *what)
{
    if (!interactive) {
        return;
    }
    printf("\n    [enter] %s", what != NULL ? what : "");
    (void)fflush(stdout);
    int c;
    while ((c = getchar()) != '\n' && c != EOF) {
        /* wait */
    }
    printf("\n");
}

int main(int argc, char **argv)
{
    uint64_t p = 11u, q = 13u, e = 7u;
    int interactive = 0;
    const char *dir = ".";
    const char *typed = NULL;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--pause") == 0) {
            interactive = 1;
        } else if (i + 2 < argc && strcmp(argv[i], "--key") == 0) {
            p = strtoull(argv[i + 1], NULL, 10);
            q = strtoull(argv[i + 2], NULL, 10);
            i += 2;
        } else if (i + 1 < argc && strcmp(argv[i], "--dir") == 0) {
            dir = argv[++i];
        } else if (i + 1 < argc && strcmp(argv[i], "--message") == 0) {
            typed = argv[++i];
        } else if (strcmp(argv[i], "--explain") == 0) {
            explain_enable();
        } else {
            printf("usage: break_key [--key p q] [--message TEXT] [--dir D] "
                   "[--explain] "
                   "[--pause]\n");
            return 2;
        }
    }

    rsa_key key;
    key.p = p;
    key.q = q;
    key.n = p * q;
    key.e = e;

    const uint64_t lambda = (p - 1u) * (q - 1u) / gcd_u(p - 1u, q - 1u);

    /* The usual 65537 does not fit under a modulus this small, so take the
     * smallest exponent that is coprime with lambda - which is what a real key
     * generator does when 65537 will not do. */
    while (e < lambda && gcd_u(e, lambda) != 1u) {
        e += 2u;
    }
    key.e = e;
    key.d = mod_inverse(e, lambda);

    if (key.d == 0u) {
        printf("  no public exponent works with %" PRIu64 " and %" PRIu64 "\n",
               p, q);
        return 1;
    }

    const unsigned width = bits_of(key.n);
    char private_path[512], public_path[512], rebuilt_path[512];
    (void)snprintf(private_path, sizeof private_path, "%s/private.pem", dir);
    (void)snprintf(public_path, sizeof public_path, "%s/public.pem", dir);
    (void)snprintf(rebuilt_path, sizeof rebuilt_path, "%s/recovered.pem", dir);

    /* -- 1. a key ---------------------------------------------------------- */

    say("\nWhat follows is a message being read by somebody who does not have "
        "the key to it - not by guessing the key, and not by exploiting a "
        "mistake, but by undoing the arithmetic the key was built from.\n\n"
        "The key here is eight bits, which is small enough to be absurd, and "
        "the last section is about the distance between it and a real one. The "
        "reason to watch it anyway is that nothing in the method depends on the "
        "size. Only the time does.\n");

    printf("\n=== 1. A key pair ===\n\n");

    say("Encryption of this kind uses two keys instead of one. Anybody may "
        "have the public key and use it to lock something; only the holder of "
        "the private key can unlock it. That asymmetry is what lets two parties "
        "who have never met exchange something in confidence, and it is the "
        "foundation of essentially every secure connection in use.\n\n"
        "The two keys are built from a pair of prime numbers multiplied "
        "together. The product is published; the primes are the secret. "
        "Multiplying two large primes is instant. Recovering them from the "
        "product - factoring - is the problem nobody has solved quickly on an "
        "ordinary computer in three hundred years of trying.\n\n"
        "Note what the security rests on: not a proof that factoring is "
        "impossible, but the absence of a known shortcut.\n\n");
    write_private_pem(private_path, &key);
    write_public_pem(public_path, &key);

    printf("  %s\n", private_path);
    show_file(private_path);
    printf("\n  It is a real PKCS#1 file, %u-bit modulus. Try it:\n", width);
    printf("      openssl rsa -in %s -text -noout\n", private_path);

    say("\nThat is not a mock-up. It is the format every server uses, and "
        "openssl reads it without complaint; the only unusual thing about it "
        "is how few characters sit between the two lines. A real key file is "
        "this, forty lines long.\n");

    pause_here(interactive, "encrypt something");

    /* -- 2. a message ------------------------------------------------------ */

    printf("\n=== 2. A message ===\n\n");

    say("One more thing has to be said about what follows, because it is the "
        "second shortcut in this program. The message is encrypted one "
        "character at a time, which real encryption never does: it means the "
        "same letter always produces the same number, so the result could be "
        "solved as a newspaper puzzle without any of this. It is done that way "
        "here because a key this small cannot hold anything bigger, and it "
        "changes nothing about the step being demonstrated - the key is still "
        "recovered from the public information alone.\n\n");

    char message[128];
    if (typed != NULL) {
        (void)snprintf(message, sizeof message, "%s", typed);
    } else {
        printf("  type a message (it will be encrypted one character at a\n");
        printf("  time, which is a thing you should never do): ");
        (void)fflush(stdout);
        if (fgets(message, sizeof message, stdin) == NULL) {
            message[0] = '\0';
        }
        message[strcspn(message, "\n")] = '\0';
    }
    if (message[0] == '\0') {
        (void)snprintf(message, sizeof message, "hola");
    }

    const size_t length = strlen(message);
    uint64_t cipher[128];

    printf("  plaintext   %s\n", message);
    printf("  ciphertext  ");
    for (size_t i = 0; i < length; ++i) {
        const unsigned char c = (unsigned char)message[i];
        if ((uint64_t)c >= key.n) {
            printf("\n  '%c' is %u, which does not fit under a modulus of %"
                   PRIu64 " - pick larger primes\n",
                   c, c, key.n);
            return 1;
        }
        cipher[i] = mod_pow(c, key.e, key.n);
        printf("%" PRIu64 " ", cipher[i]);
    }
    printf("\n");

    pause_here(interactive, "destroy the private key");

    /* -- 3. no key --------------------------------------------------------- */

    printf("\n=== 3. The private key is destroyed ===\n\n");
    (void)remove(private_path);
    printf("  rm %s\n", private_path);
    printf("  what is left in this room:\n\n");
    show_file(public_path);
    printf("\n  ...and the ciphertext. Nothing else.\n");

    pause_here(interactive, "run the quantum part");

    /* -- 4. the quantum part ----------------------------------------------- */

    say("\nThis is the situation the rest of the demonstration takes place "
        "in, and it is worth being precise about it. Nothing has been stolen. "
        "Nobody has been careless. The attacker has the ciphertext, which they "
        "may have copied off a wire, and the public key, which was published "
        "on purpose. That is all, and it is all they will get.\n");

    printf("\n=== 4. Factoring %" PRIu64 " ===\n\n", key.n);

    say("A quantum computer does not try every key quickly. That is the common "
        "explanation and it is wrong; against a plain search these machines "
        "offer little, which is why the encryption that protects a disk or a "
        "connection is not in serious trouble.\n\n"
        "What breaks is narrower. This kind of key is not protected by a search "
        "being long - it is protected by one specific piece of arithmetic "
        "having no known shortcut, and in 1994 Peter Shor found the shortcut. "
        "It needs a quantum machine, and it works only on problems with a "
        "hidden repeating structure. Factoring has one; a random search does "
        "not.\n\n"
        "The machine below puts a register into a state carrying every "
        "candidate at once and then arranges the arithmetic so the wrong ones "
        "cancel each other out, the way two waves meeting out of step leave "
        "flat water. What is left is a repeating pattern, and the factors come "
        "out of its spacing by school arithmetic afterwards.\n");
    printf("  %u qubits: %u counting, %u work.\n", 3u * width, 2u * width, width);
    printf("  %llu amplitudes, %.1f MB of state.\n\n",
           (unsigned long long)(UINT64_C(1) << (3u * width)),
           (double)(UINT64_C(1) << (3u * width)) * 2.0 * (double)sizeof(qs_real)
               / 1048576.0);

    uint64_t found_p = 0u, found_q = 0u;

    for (unsigned attempt = 1; attempt <= 12u && found_p == 0u; ++attempt) {
        uint64_t a = 2u + (uint64_t)attempt * 3u;
        while (a < key.n && gcd_u(a, key.n) != 1u) {
            a++;
        }
        if (a >= key.n) {
            break;
        }

        printf("  attempt %u, base a = %" PRIu64 "\n", attempt, a);

        const unsigned r = shor_period(key.n, a, width,
                                       20260815u + attempt * 7919u, 1);
        if (r < 2u || (r & 1u) != 0u) {
            printf("      unusable period, try another base\n\n");
            continue;
        }

        const uint64_t root = mod_pow(a, r / 2u, key.n);
        const uint64_t f1 = gcd_u(root + 1u, key.n);
        const uint64_t f2 = gcd_u(root > 0u ? root - 1u : 0u, key.n);

        if (f1 > 1u && f1 < key.n) {
            found_p = f1;
            found_q = key.n / f1;
        } else if (f2 > 1u && f2 < key.n) {
            found_p = f2;
            found_q = key.n / f2;
        } else {
            printf("      only trivial factors, try another base\n\n");
            continue;
        }
        printf("      %" PRIu64 " = %" PRIu64 " x %" PRIu64 "\n\n", key.n,
               found_p, found_q);
    }

    if (found_p == 0u) {
        printf("  no factors in twelve attempts - run it again\n");
        return 1;
    }

    pause_here(interactive, "rebuild the key");

    /* -- 5. the key, rebuilt ----------------------------------------------- */

    printf("\n=== 5. The key, rebuilt ===\n\n");

    rsa_key recovered;
    recovered.p = found_p < found_q ? found_p : found_q;
    recovered.q = found_p < found_q ? found_q : found_p;
    recovered.n = key.n;
    recovered.e = key.e;

    const uint64_t rec_lambda = (recovered.p - 1u) * (recovered.q - 1u)
                                / gcd_u(recovered.p - 1u, recovered.q - 1u);
    recovered.d = mod_inverse(key.e, rec_lambda);

    write_private_pem(rebuilt_path, &recovered);
    show_file(rebuilt_path);

    printf("\n  private exponent d = %" PRIu64 ", from the public key and the\n",
           recovered.d);
    printf("  two factors alone.\n");

    /* -- 6. the message ---------------------------------------------------- */

    printf("\n=== 6. The message ===\n\n  ");
    int ok = 1;
    for (size_t i = 0; i < length; ++i) {
        const uint64_t m = mod_pow(cipher[i], recovered.d, key.n);
        printf("%c", (int)m);
        if (m != (uint64_t)(unsigned char)message[i]) {
            ok = 0;
        }
    }
    printf("\n\n  %s\n", ok ? "which is what went in." : "which is NOT what went in.");

    /* Rewrite the original to compare against, since it was deleted. */
    char original_path[512];
    (void)snprintf(original_path, sizeof original_path, "%s/.original.pem", dir);
    write_private_pem(original_path, &key);
    const int same = files_identical(original_path, rebuilt_path);
    (void)remove(original_path);

    printf("  the rebuilt key file is %s the one that was deleted.\n",
           same ? "byte for byte" : "NOT identical to");

    pause_here(interactive, "the part that matters");

    /* -- 7. the part that matters ------------------------------------------ */

    note("What this does and does not mean",
         "The message was recovered without the key ever being present, from "
         "material that was public or interceptable. The mechanism that was "
         "supposed to make that impossible did not fail, was not "
         "misconfigured, and was not attacked in any sense a security team "
         "would recognise. It was computed around.\n\n"
         "For confidential data this has a consequence that signatures do not "
         "share, and it is the one worth taking away. An encrypted message "
         "copied today can be kept and opened on the day such a machine "
         "exists. So anything that must stay secret for ten or twenty years - "
         "medical records, legal files, state and commercial secrets - is "
         "exposed now, today, before any such machine is built, if somebody is "
         "willing to store it and wait. The practice has a name in the "
         "literature: harvest now, decrypt later.\n\n"
         "That is why the timeline for encryption is not the same as the "
         "timeline for the machine. The question is not when it arrives, it is "
         "how long the data has to stay secret - and if those two periods "
         "overlap, the problem is a present one.");

    printf("\n=== 7. Before anyone panics ===\n\n");
    printf("  That was a %u-bit key, and the oracle was a lookup table: the\n", width);
    printf("  multiplication was applied as a permutation instead of being built\n");
    printf("  from gates, which no real machine can do. Every compiled\n");
    printf("  demonstration of Shor since 2001 has taken the same shortcut.\n\n");
    printf("    key                        logical qubits    to simulate here\n");
    printf("    this demo (%3u bits)                  %3u          %6.1f MB\n",
           width, 3u * width,
           (double)(UINT64_C(1) << (3u * width)) * 8.0 / 1048576.0);
    printf("    RSA-2048                           ~4100        10^1226 GB\n");
    printf("    secp256k1 (bitcoin)                ~2330         10^693 GB\n\n");
    printf("  Logical qubits: with today's error rates each one needs a thousand\n");
    printf("  to ten thousand physical ones. And this simulator passes the count\n");
    printf("  of atoms in the Earth at 163 qubits.\n\n");

    return ok && same ? 0 : 1;
}
