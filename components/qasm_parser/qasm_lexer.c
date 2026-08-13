/*
 * qasm_lexer.c - OpenQASM 2.0 tokeniser.
 *
 * Single pass, no lookahead beyond one character, no allocation: the caller
 * runs it once with out == NULL to learn the count and once to fill the array.
 * Running it twice is cheaper than growing a buffer and keeps the parser's
 * "allocate exactly what is needed" property, which matters on the target.
 *
 * Comments: two slashes to end of line, as the specification says, plus C-style
 * block comments, which the specification does not mention but which appear in
 * files written by hand and by some tools. Accepting them costs four lines, and
 * rejecting them would produce a baffling error about a stray '*'.
 */

#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "qasm_internal.h"

/* ASCII classification written out rather than taken from <ctype.h>: the ctype
 * functions are locale-dependent and take an int whose value must be
 * representable as unsigned char, which is a trap with a plain char. */
static int is_space(char c)
{
    return c == ' ' || c == '\t' || c == '\r' || c == '\v' || c == '\f';
}

static int is_digit(char c)
{
    return c >= '0' && c <= '9';
}

static int is_alpha(char c)
{
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
}

static int is_ident_start(char c)
{
    return is_alpha(c) || c == '_';
}

static int is_ident_char(char c)
{
    return is_ident_start(c) || is_digit(c);
}

typedef struct {
    const char *src;
    size_t len;
    size_t i;
    uint32_t line;
    uint32_t column;

    qasm_token *out; /* NULL while counting */
    size_t cap;
    size_t n;

    qasm_error *err;
} lexer;

static void emit(lexer *lx, int kind, size_t start, size_t len, uint32_t line,
                 uint32_t column)
{
    if (lx->out != NULL) {
        assert(lx->n < lx->cap); /* the counting pass sized this */
        qasm_token *t = &lx->out[lx->n];
        t->kind = (uint8_t)kind;
        t->line = line;
        t->column = column;
        t->start = (uint32_t)start;
        t->len = (uint32_t)len;
    }
    lx->n++;
}

/* Consumes `k` characters known to contain no newline. */
static void take(lexer *lx, size_t k)
{
    lx->i += k;
    lx->column += (uint32_t)k;
}

static void punct(lexer *lx, int kind, size_t k)
{
    emit(lx, kind, lx->i, k, lx->line, lx->column);
    take(lx, k);
}

size_t qasm_lex(const char *src, size_t len, qasm_token *out, size_t cap,
                qasm_error *err)
{
    assert(src != NULL || len == 0u);

    if (len > 0xFFFFFFFFu) {
        qasm_set_error(err, 0u, 0u, "source is larger than 4 GB");
        return 0u;
    }

    lexer lx;
    lx.src = src;
    lx.len = len;
    lx.i = 0u;
    lx.line = 1u;
    lx.column = 1u;
    lx.out = out;
    lx.cap = cap;
    lx.n = 0u;
    lx.err = err;

    while (lx.i < len) {
        const char c = src[lx.i];

        if (c == '\n') {
            lx.i++;
            lx.line++;
            lx.column = 1u;
            continue;
        }
        if (is_space(c)) {
            take(&lx, 1u);
            continue;
        }

        if (c == '/' && lx.i + 1u < len && src[lx.i + 1u] == '/') {
            while (lx.i < len && src[lx.i] != '\n') {
                take(&lx, 1u);
            }
            continue;
        }

        if (c == '/' && lx.i + 1u < len && src[lx.i + 1u] == '*') {
            const uint32_t open_line = lx.line;
            const uint32_t open_column = lx.column;
            take(&lx, 2u);
            int closed = 0;
            while (lx.i < len) {
                if (src[lx.i] == '\n') {
                    lx.i++;
                    lx.line++;
                    lx.column = 1u;
                } else if (src[lx.i] == '*' && lx.i + 1u < len
                           && src[lx.i + 1u] == '/') {
                    take(&lx, 2u);
                    closed = 1;
                    break;
                } else {
                    take(&lx, 1u);
                }
            }
            if (!closed) {
                qasm_set_error(err, open_line, open_column,
                               "unterminated block comment");
                return 0u;
            }
            continue;
        }

        if (is_ident_start(c)) {
            const size_t start = lx.i;
            size_t j = lx.i;
            while (j < len && is_ident_char(src[j])) {
                j++;
            }
            emit(&lx, QASM_T_ID, start, j - start, lx.line, lx.column);
            take(&lx, j - start);
            continue;
        }

        if (is_digit(c) || (c == '.' && lx.i + 1u < len && is_digit(src[lx.i + 1u]))) {
            const size_t start = lx.i;
            size_t j = lx.i;
            int real = 0;

            while (j < len && is_digit(src[j])) {
                j++;
            }
            if (j < len && src[j] == '.') {
                real = 1;
                j++;
                while (j < len && is_digit(src[j])) {
                    j++;
                }
            }
            if (j < len && (src[j] == 'e' || src[j] == 'E')) {
                /* Only an exponent if it is followed by digits; otherwise `2e`
                 * is the integer 2 next to the identifier e, and the parser
                 * gives a better message about that than the lexer could. */
                size_t k = j + 1u;
                if (k < len && (src[k] == '+' || src[k] == '-')) {
                    k++;
                }
                if (k < len && is_digit(src[k])) {
                    while (k < len && is_digit(src[k])) {
                        k++;
                    }
                    real = 1;
                    j = k;
                }
            }

            emit(&lx, real ? QASM_T_REAL : QASM_T_INT, start, j - start, lx.line,
                 lx.column);
            take(&lx, j - start);
            continue;
        }

        if (c == '"') {
            const uint32_t open_line = lx.line;
            const uint32_t open_column = lx.column;
            size_t j = lx.i + 1u;
            while (j < len && src[j] != '"' && src[j] != '\n') {
                j++;
            }
            if (j >= len || src[j] != '"') {
                qasm_set_error(err, open_line, open_column, "unterminated string");
                return 0u;
            }
            /* The token spans the quotes; the parser strips them. */
            emit(&lx, QASM_T_STRING, lx.i, j + 1u - lx.i, open_line, open_column);
            take(&lx, j + 1u - lx.i);
            continue;
        }

        switch (c) {
        case '(': punct(&lx, QASM_T_LPAREN, 1u); continue;
        case ')': punct(&lx, QASM_T_RPAREN, 1u); continue;
        case '[': punct(&lx, QASM_T_LBRACKET, 1u); continue;
        case ']': punct(&lx, QASM_T_RBRACKET, 1u); continue;
        case '{': punct(&lx, QASM_T_LBRACE, 1u); continue;
        case '}': punct(&lx, QASM_T_RBRACE, 1u); continue;
        case ';': punct(&lx, QASM_T_SEMI, 1u); continue;
        case ',': punct(&lx, QASM_T_COMMA, 1u); continue;
        case '+': punct(&lx, QASM_T_PLUS, 1u); continue;
        case '*': punct(&lx, QASM_T_STAR, 1u); continue;
        case '/': punct(&lx, QASM_T_SLASH, 1u); continue;
        case '^': punct(&lx, QASM_T_CARET, 1u); continue;
        case '-':
            if (lx.i + 1u < len && src[lx.i + 1u] == '>') {
                punct(&lx, QASM_T_ARROW, 2u);
            } else {
                punct(&lx, QASM_T_MINUS, 1u);
            }
            continue;
        case '=':
            if (lx.i + 1u < len && src[lx.i + 1u] == '=') {
                punct(&lx, QASM_T_EQEQ, 2u);
                continue;
            }
            qasm_set_error(err, lx.line, lx.column,
                           "'=' is not an operator here; a condition is written "
                           "if (c == 1)");
            return 0u;
        default:
            break;
        }

        qasm_set_error(err, lx.line, lx.column, "unexpected character '%c'", c);
        return 0u;
    }

    emit(&lx, QASM_T_EOF, lx.i, 0u, lx.line, lx.column);
    return lx.n;
}

int qasm_token_is(const char *src, const qasm_token *t, const char *word)
{
    assert(t != NULL && word != NULL);

    const size_t n = strlen(word);
    return t->kind == QASM_T_ID && (size_t)t->len == n
           && memcmp(src + t->start, word, n) == 0;
}

const char *qasm_token_kind_name(int kind)
{
    switch (kind) {
    case QASM_T_EOF:      return "end of file";
    case QASM_T_ID:       return "identifier";
    case QASM_T_INT:      return "integer";
    case QASM_T_REAL:     return "number";
    case QASM_T_STRING:   return "string";
    case QASM_T_LPAREN:   return "'('";
    case QASM_T_RPAREN:   return "')'";
    case QASM_T_LBRACKET: return "'['";
    case QASM_T_RBRACKET: return "']'";
    case QASM_T_LBRACE:   return "'{'";
    case QASM_T_RBRACE:   return "'}'";
    case QASM_T_SEMI:     return "';'";
    case QASM_T_COMMA:    return "','";
    case QASM_T_ARROW:    return "'->'";
    case QASM_T_EQEQ:     return "'=='";
    case QASM_T_PLUS:     return "'+'";
    case QASM_T_MINUS:    return "'-'";
    case QASM_T_STAR:     return "'*'";
    case QASM_T_SLASH:    return "'/'";
    case QASM_T_CARET:    return "'^'";
    default:              return "token";
    }
}

void qasm_set_error(qasm_error *err, uint32_t line, uint32_t column,
                    const char *fmt, ...)
{
    if (err == NULL) {
        return;
    }

    err->line = (int)line;
    err->column = (int)column;

    va_list ap;
    va_start(ap, fmt);
    (void)vsnprintf(err->message, sizeof err->message, fmt, ap);
    va_end(ap);
}
