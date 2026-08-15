/*
 * pem.h - the little of DER and base64 the demonstrations need.
 *
 * Shared by both of them because a key that is only described is not
 * convincing: an audience that has seen a PEM file on a server recognises the
 * shape of one, and the whole point of showing a toy key is that it is a toy in
 * its size and not in its format.
 */

#ifndef QSIM_DEMO_PEM_H
#define QSIM_DEMO_PEM_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

typedef struct {
    unsigned char b[512];
    size_t n;
} der_buffer;

void der_byte(der_buffer *out, unsigned char c);

/* A DER INTEGER, with the leading zero DER wants when the top bit is set. */
void der_integer(der_buffer *out, uint64_t v);

void der_octet_string(der_buffer *out, const unsigned char *data, size_t n);

/* A BIT STRING with no unused trailing bits, which is all these keys need. */
void der_bit_string(der_buffer *out, const unsigned char *data, size_t n);

void der_sequence(der_buffer *out, const der_buffer *body);

/* -----BEGIN label----- / base64 / -----END label-----, one line of base64.
 * Every line is prefixed with `indent`, which may be NULL for none. */
void pem_write(FILE *f, const char *indent, const char *label,
               const der_buffer *der);

#endif /* QSIM_DEMO_PEM_H */
