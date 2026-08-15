/*
 * qcl_check.c - run a .qcl file through the parser, and optionally the
 * interpreter, and say what happened.
 *
 * This exists to be pointed at somebody else's QCL. A language implementation
 * that has only ever seen its own test suite knows nothing about the language;
 * the useful question is what fraction of Bernhard Oemer's own library parses,
 * and where the first thing it does not understand is. So the output is one line
 * per file, with a line and column when it fails, and tools/qcl_coverage.sh
 * turns a directory of them into a table.
 *
 *   qcl_check [--run] [--quiet] FILE...
 *
 * --run also executes the program against a register, which most library files
 * will not survive, since they are libraries: they declare routines and expect a
 * caller. Parsing is the interesting measure.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qcl.h"
#include "qsim.h"

static void discard(void *ctx, const char *line)
{
    (void)ctx;
    (void)line;
}

static char *read_file(const char *path, size_t *len)
{
    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        return NULL;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        (void)fclose(f);
        return NULL;
    }
    const long size = ftell(f);
    rewind(f);
    if (size < 0) {
        (void)fclose(f);
        return NULL;
    }

    char *text = malloc((size_t)size + 1u);
    if (text == NULL) {
        (void)fclose(f);
        return NULL;
    }
    *len = fread(text, 1u, (size_t)size, f);
    (void)fclose(f);
    text[*len] = '\0';
    return text;
}

/* The offending line, trimmed, so a failure is readable without opening the
 * file. */
static void show_line(const char *text, size_t len, int line_no)
{
    if (line_no < 1) {
        return;
    }

    size_t start = 0u;
    int line = 1;
    while (start < len && line < line_no) {
        if (text[start] == '\n') {
            line++;
        }
        start++;
    }

    size_t end = start;
    while (end < len && text[end] != '\n') {
        end++;
    }
    while (start < end && (text[start] == ' ' || text[start] == '\t')) {
        start++;
    }

    size_t n = end - start;
    if (n > 68u) {
        n = 68u;
    }
    printf("        %.*s\n", (int)n, text + start);
}

int main(int argc, char **argv)
{
    int run = 0;
    int quiet = 0;
    int first = 1;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--run") == 0) {
            run = 1;
            first = i + 1;
        } else if (strcmp(argv[i], "--quiet") == 0) {
            quiet = 1;
            first = i + 1;
        } else {
            break;
        }
    }
    if (first >= argc) {
        printf("usage: qcl_check [--run] [--quiet] FILE...\n");
        return 2;
    }

    int failures = 0;

    for (int i = first; i < argc; ++i) {
        size_t len = 0u;
        char *text = read_file(argv[i], &len);
        if (text == NULL) {
            printf("  %-24s  cannot read\n", argv[i]);
            failures++;
            continue;
        }

        const char *slash = strrchr(argv[i], '/');
        const char *name = slash != NULL ? slash + 1 : argv[i];

        qcl_error err;
        memset(&err, 0, sizeof err);
        qcl_program *p = qcl_parse(text, len, &err);

        if (p == NULL) {
            printf("  %-24s  parse   %d:%d: %s\n", name, err.line, err.column,
                   err.message);
            if (!quiet) {
                show_line(text, len, err.line);
            }
            failures++;
            free(text);
            continue;
        }

        if (!run) {
            printf("  %-24s  parses\n", name);
            qcl_free(p);
            free(text);
            continue;
        }

        qsim_state *s = qsim_alloc(12u, QSIM_MEM_AUTO);
        const qcl_status status = qcl_run(p, s, discard, NULL, &err);

        if (status != QCL_OK) {
            printf("  %-24s  run     %d:%d: %s\n", name, err.line, err.column,
                   err.message);
            if (!quiet) {
                show_line(text, len, err.line);
            }
            failures++;
        } else {
            printf("  %-24s  runs\n", name);
        }

        qsim_free(s);
        qcl_free(p);
        free(text);
    }

    return failures == 0 ? 0 : 1;
}
