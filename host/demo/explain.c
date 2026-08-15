#include "explain.h"

#include <stdio.h>
#include <string.h>

#define WIDTH 72u
#define INDENT "  "

static int enabled = 0;

void explain_enable(void)
{
    enabled = 1;
}

int explaining(void)
{
    return enabled;
}

/* One paragraph: words separated by any whitespace, wrapped at WIDTH. */
static void wrap(const char *text, size_t len)
{
    size_t column = 0u;
    size_t i = 0u;

    while (i < len) {
        while (i < len && (text[i] == ' ' || text[i] == '\n')) {
            i++;
        }
        size_t word = i;
        while (i < len && text[i] != ' ' && text[i] != '\n') {
            i++;
        }
        const size_t n = i - word;
        if (n == 0u) {
            break;
        }
        if (column == 0u) {
            (void)fputs(INDENT, stdout);
        } else if (column + 1u + n > WIDTH) {
            (void)fputs("\n" INDENT, stdout);
            column = 0u;
        } else {
            (void)fputc(' ', stdout);
            column++;
        }
        (void)fwrite(&text[word], 1u, n, stdout);
        column += n;
    }
    if (column != 0u) {
        (void)fputc('\n', stdout);
    }
}

void say(const char *text)
{
    if (!enabled) {
        return;
    }

    char para[4096];
    size_t held = 0u;
    const char *p = text;

    for (;;) {
        const char *end = strchr(p, '\n');
        const size_t n = end != NULL ? (size_t)(end - p) : strlen(p);

        /* A line indented by two spaces is preformatted - a table, a file, a
         * piece of arithmetic whose alignment carries the meaning. So is a
         * blank line, which ends the paragraph being gathered. */
        const int literal = n >= 2u && p[0] == ' ' && p[1] == ' ';

        if (literal || n == 0u) {
            if (held != 0u) {
                wrap(para, held);
                held = 0u;
            }
            if (literal) {
                (void)fputs(INDENT, stdout);
                (void)fwrite(p, 1u, n, stdout);
                (void)fputc('\n', stdout);
            } else if (end != NULL) {
                /* A blank line separates paragraphs; a trailing newline at the
                 * end of the text is not one. */
                (void)fputc('\n', stdout);
            }
        } else if (held + n + 1u < sizeof para) {
            if (held != 0u) {
                para[held++] = ' ';
            }
            memcpy(&para[held], p, n);
            held += n;
        }

        if (end == NULL) {
            break;
        }
        p = end + 1;
    }

    if (held != 0u) {
        wrap(para, held);
    }
}

void note(const char *heading, const char *text)
{
    if (!enabled) {
        return;
    }
    printf("\n" INDENT "-- %s --\n\n", heading);
    say(text);
}
