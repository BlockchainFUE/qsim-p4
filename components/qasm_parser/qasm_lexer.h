/*
 * qasm_lexer.h - tokens of OpenQASM 2.0.
 *
 * Private to components/qasm_parser. The whole source is tokenised up front into
 * one array rather than being lexed on demand, for one reason: a `gate` body is
 * re-parsed once per call site, and a token index range is a far cheaper thing
 * to rewind to than a character position with its line and column state.
 *
 * Tokens carry an offset and a length into the caller's source buffer rather
 * than a copy, so the source must outlive the token array. Both live only for
 * the duration of qasm_parse().
 *
 * Keywords are not lexed as distinct kinds: `qreg`, `gate`, `pi`, `U`, `CX` and
 * the rest arrive as QASM_T_ID and the parser compares the text. OpenQASM has no
 * reserved-word rule strong enough to justify a keyword table, and the parser
 * needs the text anyway to look up register and gate names.
 */
#ifndef QASM_LEXER_H
#define QASM_LEXER_H

#include <stddef.h>
#include <stdint.h>

#include "qasm.h"

typedef enum qasm_token_kind {
    QASM_T_EOF = 0,
    QASM_T_ID,
    QASM_T_INT,    /* nninteger */
    QASM_T_REAL,   /* has a '.' or an exponent */
    QASM_T_STRING, /* "..." - only ever the argument of include */
    QASM_T_LPAREN,
    QASM_T_RPAREN,
    QASM_T_LBRACKET,
    QASM_T_RBRACKET,
    QASM_T_LBRACE,
    QASM_T_RBRACE,
    QASM_T_SEMI,
    QASM_T_COMMA,
    QASM_T_ARROW, /* -> */
    QASM_T_EQEQ,  /* == */
    QASM_T_PLUS,
    QASM_T_MINUS,
    QASM_T_STAR,
    QASM_T_SLASH,
    QASM_T_CARET
} qasm_token_kind;

typedef struct qasm_token {
    uint32_t line;   /* 1-based */
    uint32_t column; /* 1-based */
    uint32_t start;  /* byte offset into the source */
    uint32_t len;
    uint8_t kind;
} qasm_token;

/*
 * Tokenises [src, src + len). With `out` NULL nothing is written and the call
 * only counts, which is how the caller sizes the array; otherwise `cap` entries
 * are available and must be at least the counted number.
 *
 * Returns the number of tokens, always including one trailing QASM_T_EOF, or 0
 * on a lexical error with *err filled. A source that is empty apart from
 * whitespace still yields 1.
 */
size_t qasm_lex(const char *src, size_t len, qasm_token *out, size_t cap,
                qasm_error *err);

/* Text of a token compared against a NUL-terminated word. */
int qasm_token_is(const char *src, const qasm_token *t, const char *word);

/* Human-readable name of a token kind, for error messages. Never NULL. */
const char *qasm_token_kind_name(int kind);

#endif /* QASM_LEXER_H */
