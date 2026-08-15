#include "pem.h"

void der_byte(der_buffer *out, unsigned char c)
{
    if (out->n < sizeof out->b) {
        out->b[out->n++] = c;
    }
}

void der_integer(der_buffer *out, uint64_t v)
{
    unsigned char digits[9];
    size_t n = 0u;

    do {
        digits[n++] = (unsigned char)(v & 0xFFu);
        v >>= 8;
    } while (v != 0u);

    const int pad = (digits[n - 1u] & 0x80u) != 0u;

    der_byte(out, 0x02);
    der_byte(out, (unsigned char)(n + (size_t)pad));
    if (pad) {
        der_byte(out, 0x00);
    }
    while (n-- > 0u) {
        der_byte(out, digits[n]);
    }
}

void der_octet_string(der_buffer *out, const unsigned char *data, size_t n)
{
    der_byte(out, 0x04);
    der_byte(out, (unsigned char)n);
    for (size_t i = 0; i < n; ++i) {
        der_byte(out, data[i]);
    }
}

void der_bit_string(der_buffer *out, const unsigned char *data, size_t n)
{
    der_byte(out, 0x03);
    der_byte(out, (unsigned char)(n + 1u));
    der_byte(out, 0x00); /* unused bits in the final octet */
    for (size_t i = 0; i < n; ++i) {
        der_byte(out, data[i]);
    }
}

void der_sequence(der_buffer *out, const der_buffer *body)
{
    der_byte(out, 0x30);
    der_byte(out, (unsigned char)body->n);
    for (size_t i = 0; i < body->n; ++i) {
        der_byte(out, body->b[i]);
    }
}

static void base64_line(FILE *f, const unsigned char *data, size_t n)
{
    static const char *ALPHABET =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

    for (size_t i = 0; i < n; i += 3u) {
        const unsigned char a = data[i];
        const unsigned char b = i + 1u < n ? data[i + 1u] : 0u;
        const unsigned char c = i + 2u < n ? data[i + 2u] : 0u;
        const uint32_t triple = ((uint32_t)a << 16) | ((uint32_t)b << 8) | c;

        fputc(ALPHABET[(triple >> 18) & 63u], f);
        fputc(ALPHABET[(triple >> 12) & 63u], f);
        fputc(i + 1u < n ? ALPHABET[(triple >> 6) & 63u] : '=', f);
        fputc(i + 2u < n ? ALPHABET[triple & 63u] : '=', f);
    }
    fputc('\n', f);
}

void pem_write(FILE *f, const char *indent, const char *label,
               const der_buffer *der)
{
    const char *pad = indent != NULL ? indent : "";

    fprintf(f, "%s-----BEGIN %s-----\n%s", pad, label, pad);
    base64_line(f, der->b, der->n);
    fprintf(f, "%s-----END %s-----\n", pad, label);
}
