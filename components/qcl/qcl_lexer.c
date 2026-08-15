/*
 * qcl_lexer.c - tokens, and the arena the whole front end allocates from.
 *
 * Same shape as the OpenQASM lexer: the source is tokenised once into an array,
 * counted first and filled second, and tokens carry offsets into the caller's
 * buffer rather than copies.
 *
 * One thing here is specific to QCL and worth naming. `!` is the inverse
 * operator - `!Fourier(q)` runs the inverse Fourier transform - and it is
 * *never* logical negation, which is spelled `not`. A language with both would
 * have to disambiguate `!f(x)` by what f is, which is a type question and not a
 * syntax one, so Oemer's choice avoids the problem rather than solving it. `&`
 * is likewise only register concatenation; boolean conjunction is `and`.
 */

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qcl_internal.h"
#include "qsim_platform.h"

/* -- error reporting ------------------------------------------------------- */

void qcl_set_error(qcl_error *err, uint32_t line, uint32_t column,
                   const char *fmt, ...);

void qcl_set_error(qcl_error *err, uint32_t line, uint32_t column,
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

/* -- arena ----------------------------------------------------------------- */

/*
 * A bump allocator over blocks from the platform. Nodes are never freed
 * individually, so allocation is a comparison and an addition, and releasing a
 * program is walking a short list. The block size is a compromise: large enough
 * that a program of a few thousand nodes needs one or two, small enough that a
 * one-line program at the console does not reserve a page it will not use.
 */
#define QCL_ARENA_BLOCK 65536u

struct qcl_arena_block {
    qcl_arena_block *next;
    size_t used;
    size_t capacity;
    unsigned char data[1];
};

void *qcl_arena_alloc(qcl_arena *a, size_t bytes)
{
    /* Everything in the tree is at most pointer-aligned. */
    const size_t align = sizeof(void *);
    const size_t rounded = (bytes + align - 1u) & ~(align - 1u);

    if (a->head == NULL || a->head->used + rounded > a->head->capacity) {
        size_t capacity = QCL_ARENA_BLOCK;
        if (rounded > capacity) {
            capacity = rounded;
        }

        qcl_arena_block *block = qsim_plat_alloc(
            sizeof *block + capacity, QSIM_MEM_FAST);
        if (block == NULL) {
            return NULL;
        }
        block->next = a->head;
        block->used = 0u;
        block->capacity = capacity;
        a->head = block;
    }

    unsigned char *p = a->head->data + a->head->used;
    a->head->used += rounded;
    memset(p, 0, rounded);
    return p;
}

char *qcl_arena_strndup(qcl_arena *a, const char *s, size_t n)
{
    char *copy = qcl_arena_alloc(a, n + 1u);
    if (copy != NULL) {
        memcpy(copy, s, n);
        copy[n] = '\0';
    }
    return copy;
}

void qcl_arena_release(qcl_arena *a)
{
    qcl_arena_block *block = a->head;

    while (block != NULL) {
        qcl_arena_block *next = block->next;
        qsim_plat_free(block);
        block = next;
    }
    a->head = NULL;
}

/* -- character classes ----------------------------------------------------- */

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
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_';
}

static int is_ident(char c)
{
    return is_alpha(c) || is_digit(c);
}

/* -- keywords -------------------------------------------------------------- */

static const struct {
    const char *word;
    uint8_t kind;
} KEYWORDS[] = {
    {"int", T_KW_INT},           {"real", T_KW_REAL},
    {"boolean", T_KW_BOOLEAN},   {"string", T_KW_STRING},
    {"qureg", T_KW_QUREG},       {"quvoid", T_KW_QUVOID},
    {"quconst", T_KW_QUCONST},   {"quscratch", T_KW_QUSCRATCH},
    {"const", T_KW_CONST},       {"if", T_KW_IF},
    {"else", T_KW_ELSE},         {"for", T_KW_FOR},
    {"to", T_KW_TO},             {"step", T_KW_STEP},
    {"while", T_KW_WHILE},       {"until", T_KW_UNTIL},
    {"procedure", T_KW_PROCEDURE}, {"operator", T_KW_OPERATOR},
    {"qufunct", T_KW_QUFUNCT},   {"function", T_KW_FUNCTION},
    {"return", T_KW_RETURN},     {"print", T_KW_PRINT},
    {"dump", T_KW_DUMP},         {"measure", T_KW_MEASURE},
    {"reset", T_KW_RESET},       {"and", T_KW_AND},
    {"or", T_KW_OR},             {"not", T_KW_NOT},
    {"true", T_KW_TRUE},         {"false", T_KW_FALSE},
    {"cond", T_KW_COND},         {"extern", T_KW_EXTERN},
    {"set", T_KW_SET},           {"include", T_KW_INCLUDE},
    {"complex", T_KW_COMPLEX},   {"vector", T_KW_VECTOR},
    {"matrix", T_KW_MATRIX},     {"tensor", T_KW_TENSOR},
    {"mod", T_KW_MOD},           {"xor", T_KW_XOR},
    {"exit", T_KW_EXIT},         {"break", T_KW_BREAK},
    {"input", T_KW_INPUT},       {"qucond", T_KW_QUCOND},
    /* Statements that drive the interpreter rather than the computation. They
     * are parsed and skipped, so a file using them still loads. */
    {"list", T_KW_DIRECTIVE},    {"plot", T_KW_DIRECTIVE},
    {"load", T_KW_DIRECTIVE},    {"save", T_KW_DIRECTIVE},
    {"shell", T_KW_DIRECTIVE}
};

#define N_KEYWORDS (sizeof KEYWORDS / sizeof KEYWORDS[0])

static uint8_t keyword_or_ident(const char *s, size_t n)
{
    for (size_t i = 0; i < N_KEYWORDS; ++i) {
        if (strlen(KEYWORDS[i].word) == n && memcmp(KEYWORDS[i].word, s, n) == 0) {
            return KEYWORDS[i].kind;
        }
    }
    return T_IDENT;
}

/* -- the lexer ------------------------------------------------------------- */

typedef struct {
    const char *src;
    size_t len;
    size_t i;
    uint32_t line;
    uint32_t column;

    qcl_token *out;
    size_t cap;
    size_t n;
} lexer;

static void emit(lexer *lx, int kind, size_t start, size_t len, uint32_t line,
                 uint32_t column)
{
    if (lx->out != NULL) {
        assert(lx->n < lx->cap);
        qcl_token *t = &lx->out[lx->n];
        t->kind = (uint8_t)kind;
        t->line = line;
        t->column = column;
        t->start = (uint32_t)start;
        t->len = (uint32_t)len;
    }
    lx->n++;
}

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

size_t qcl_lex(const char *src, size_t len, qcl_token *out, size_t cap,
               qcl_error *err)
{
    assert(src != NULL || len == 0u);

    if (len > 0xFFFFFFFFu) {
        qcl_set_error(err, 0u, 0u, "source is larger than 4 GB");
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
            const uint32_t open_line = lx.line, open_col = lx.column;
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
                qcl_set_error(err, open_line, open_col, "unterminated comment");
                return 0u;
            }
            continue;
        }

        if (is_alpha(c)) {
            size_t j = lx.i;
            while (j < len && is_ident(src[j])) {
                j++;
            }
            uint8_t kind = keyword_or_ident(src + lx.i, j - lx.i);

            /*
             * `set` is a keyword only when a space follows it, which is the
             * rule Oemer's own lexer uses - his is a start condition matching
             * "set"[ \t]+. It matters: his library declares `qufunct set(int
             * n, qureg q)`, and a language where a command name cannot also be
             * a routine name would reject its own standard library.
             */
            if (kind == T_KW_SET && !(j < len && (src[j] == ' ' || src[j] == '\t'))) {
                kind = T_IDENT;
            }

            emit(&lx, kind, lx.i, j - lx.i, lx.line, lx.column);
            take(&lx, j - lx.i);
            continue;
        }

        if (is_digit(c)) {
            size_t j = lx.i;
            int real = 0;

            while (j < len && is_digit(src[j])) {
                j++;
            }
            /* `1..3` is a range and not the real number 1. followed by .3, so a
             * dot only starts a fraction when the next character is not a dot. */
            if (j + 1u < len && src[j] == '.' && src[j + 1u] != '.') {
                real = 1;
                j++;
                while (j < len && is_digit(src[j])) {
                    j++;
                }
            } else if (j < len && src[j] == '.' && j + 1u >= len) {
                real = 1;
                j++;
            }
            if (j < len && (src[j] == 'e' || src[j] == 'E')) {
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

            emit(&lx, real ? T_REAL : T_INT, lx.i, j - lx.i, lx.line, lx.column);
            take(&lx, j - lx.i);
            continue;
        }

        if (c == '"') {
            const uint32_t open_line = lx.line, open_col = lx.column;
            size_t j = lx.i + 1u;
            while (j < len && src[j] != '"' && src[j] != '\n') {
                j++;
            }
            if (j >= len || src[j] != '"') {
                qcl_set_error(err, open_line, open_col, "unterminated string");
                return 0u;
            }
            emit(&lx, T_STRING, lx.i, j + 1u - lx.i, open_line, open_col);
            take(&lx, j + 1u - lx.i);
            continue;
        }

        switch (c) {
        case '+': punct(&lx, T_PLUS, 1u); continue;
        case '-': punct(&lx, T_MINUS, 1u); continue;
        case '*': punct(&lx, T_STAR, 1u); continue;
        case '/': punct(&lx, T_SLASH, 1u); continue;
        case '%': punct(&lx, T_PERCENT, 1u); continue;
        case '^': punct(&lx, T_CARET, 1u); continue;
        case '&': punct(&lx, T_AMP, 1u); continue;
        case '#': punct(&lx, T_HASH, 1u); continue;
        case '!':
            if (lx.i + 1u < len && src[lx.i + 1u] == '=') {
                punct(&lx, T_NE, 2u);
            } else {
                punct(&lx, T_BANG, 1u);
            }
            continue;
        case '=':
            punct(&lx, lx.i + 1u < len && src[lx.i + 1u] == '=' ? T_EQ : T_ASSIGN,
                  lx.i + 1u < len && src[lx.i + 1u] == '=' ? 2u : 1u);
            continue;
        case '<':
            punct(&lx, lx.i + 1u < len && src[lx.i + 1u] == '=' ? T_LE : T_LT,
                  lx.i + 1u < len && src[lx.i + 1u] == '=' ? 2u : 1u);
            continue;
        case '>':
            punct(&lx, lx.i + 1u < len && src[lx.i + 1u] == '=' ? T_GE : T_GT,
                  lx.i + 1u < len && src[lx.i + 1u] == '=' ? 2u : 1u);
            continue;
        case '(': punct(&lx, T_LPAREN, 1u); continue;
        case ')': punct(&lx, T_RPAREN, 1u); continue;
        case '[': punct(&lx, T_LBRACKET, 1u); continue;
        case ']': punct(&lx, T_RBRACKET, 1u); continue;
        case '{': punct(&lx, T_LBRACE, 1u); continue;
        case '}': punct(&lx, T_RBRACE, 1u); continue;
        case ',': punct(&lx, T_COMMA, 1u); continue;
        case ';': punct(&lx, T_SEMI, 1u); continue;
        /*
         * The four ways QCL writes a subregister, from its own lexer: `:` and
         * `..` give the first and the last, `::` and `\\` give the first and how
         * many. Two spellings each, and the pairs mean different things - which
         * is exactly the sort of detail that is invisible until somebody else's
         * code is run through the parser.
         */
        case ':':
            punct(&lx, lx.i + 1u < len && src[lx.i + 1u] == ':' ? T_RANGE_LEN
                                                                : T_RANGE_END,
                  lx.i + 1u < len && src[lx.i + 1u] == ':' ? 2u : 1u);
            continue;
        case '\\': punct(&lx, T_RANGE_LEN, 1u); continue;
        case '.':
            if (lx.i + 1u < len && src[lx.i + 1u] == '.') {
                punct(&lx, T_RANGE_END, 2u);
                continue;
            }
            break;
        default:
            break;
        }

        qcl_set_error(err, lx.line, lx.column, "unexpected character '%c'", c);
        return 0u;
    }

    emit(&lx, T_EOF, lx.i, 0u, lx.line, lx.column);
    return lx.n;
}

const char *qcl_token_name(int kind)
{
    switch (kind) {
    case T_EOF:      return "end of file";
    case T_IDENT:    return "a name";
    case T_INT:      return "an integer";
    case T_REAL:     return "a number";
    case T_STRING:   return "a string";
    case T_PLUS:     return "'+'";
    case T_MINUS:    return "'-'";
    case T_STAR:     return "'*'";
    case T_SLASH:    return "'/'";
    case T_PERCENT:  return "'%'";
    case T_CARET:    return "'^'";
    case T_ASSIGN:   return "'='";
    case T_EQ:       return "'=='";
    case T_NE:       return "'!='";
    case T_LT:       return "'<'";
    case T_LE:       return "'<='";
    case T_GT:       return "'>'";
    case T_GE:       return "'>='";
    case T_AMP:      return "'&'";
    case T_HASH:     return "'#'";
    case T_BANG:     return "'!'";
    case T_LPAREN:   return "'('";
    case T_RPAREN:   return "')'";
    case T_LBRACKET: return "'['";
    case T_RBRACKET: return "']'";
    case T_LBRACE:   return "'{'";
    case T_RBRACE:   return "'}'";
    case T_COMMA:    return "','";
    case T_SEMI:     return "';'";
    case T_RANGE_END: return "':' or '..'";
    case T_RANGE_LEN: return "'::' or '\\'";
    default:         return "a keyword";
    }
}
