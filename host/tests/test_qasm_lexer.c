/*
 * test_qasm_lexer.c - tokenisation, positions and lexical errors.
 *
 * The lexer is tested on its own rather than only through the parser for two
 * reasons: it is the only place that knows about lines and columns, and every
 * parse error the user ever sees quotes a position this file produces. A
 * position that is off by one line is invisible in a passing parser test and
 * extremely annoying in practice.
 */

#include <stdio.h>
#include <string.h>

#include "qasm.h"
#include "qasm_lexer.h"
#include "qtest.h"

#define MAX_TOKENS 256

static qasm_token toks[MAX_TOKENS];

/* Lexes a NUL-terminated literal, returning the token count (0 on error). */
static size_t lex(const char *src, qasm_error *err)
{
    const size_t len = strlen(src);
    const size_t n = qasm_lex(src, len, NULL, 0u, err);

    if (n == 0u || n > MAX_TOKENS) {
        return n;
    }
    const size_t m = qasm_lex(src, len, toks, MAX_TOKENS, err);
    if (m != n) {
        qt_fail(__FILE__, __LINE__, "counting pass said %zu tokens, filling pass %zu",
                n, m);
        return 0u;
    }
    return n;
}

static void test_kinds(void)
{
    static const char src[] = "OPENQASM 2.0;\n"
                              "qreg q[2];\n"
                              "rx(pi/2) q[0];\n";
    static const int want[] = {
        QASM_T_ID, QASM_T_REAL, QASM_T_SEMI,
        QASM_T_ID, QASM_T_ID, QASM_T_LBRACKET, QASM_T_INT, QASM_T_RBRACKET,
        QASM_T_SEMI,
        QASM_T_ID, QASM_T_LPAREN, QASM_T_ID, QASM_T_SLASH, QASM_T_INT,
        QASM_T_RPAREN, QASM_T_ID, QASM_T_LBRACKET, QASM_T_INT, QASM_T_RBRACKET,
        QASM_T_SEMI,
        QASM_T_EOF
    };

    qasm_error err;
    const size_t n = lex(src, &err);
    QT_ASSERT_EQ_U64(n, sizeof want / sizeof want[0]);

    for (size_t i = 0; i < n; ++i) {
        if (toks[i].kind != want[i]) {
            qt_fail(__FILE__, __LINE__, "token %zu: got %s, want %s", i,
                    qasm_token_kind_name(toks[i].kind),
                    qasm_token_kind_name(want[i]));
        }
    }
}

static void test_operators(void)
{
    static const char src[] = "-> == - + * / ^ , { }";
    static const int want[] = {
        QASM_T_ARROW, QASM_T_EQEQ, QASM_T_MINUS, QASM_T_PLUS, QASM_T_STAR,
        QASM_T_SLASH, QASM_T_CARET, QASM_T_COMMA, QASM_T_LBRACE, QASM_T_RBRACE,
        QASM_T_EOF
    };

    qasm_error err;
    const size_t n = lex(src, &err);
    QT_ASSERT_EQ_U64(n, sizeof want / sizeof want[0]);

    for (size_t i = 0; i < n; ++i) {
        QT_EXPECT_EQ_U64(toks[i].kind, (uint64_t)want[i]);
    }
}

/* Line and column of every token, since this is what error messages quote. */
static void test_positions(void)
{
    static const char src[] = "a\n"
                              "  bb ccc\n"
                              "\n"
                              "d;\n";
    static const struct {
        uint32_t line;
        uint32_t column;
        uint32_t len;
    } want[] = {
        {1u, 1u, 1u}, {2u, 3u, 2u}, {2u, 6u, 3u}, {4u, 1u, 1u}, {4u, 2u, 1u}
    };

    qasm_error err;
    const size_t n = lex(src, &err);
    QT_ASSERT_EQ_U64(n, (sizeof want / sizeof want[0]) + 1u); /* plus EOF */

    for (size_t i = 0; i < sizeof want / sizeof want[0]; ++i) {
        QT_EXPECT_EQ_U64(toks[i].line, want[i].line);
        QT_EXPECT_EQ_U64(toks[i].column, want[i].column);
        QT_EXPECT_EQ_U64(toks[i].len, want[i].len);
    }
}

/* A comment must not shift the position of what follows it. */
static void test_comments(void)
{
    static const char src[] = "a // trailing comment\n"
                              "/* block\n"
                              "   comment */ b\n"
                              "c\n";

    qasm_error err;
    const size_t n = lex(src, &err);
    QT_ASSERT_EQ_U64(n, 4u); /* a, b, c, EOF */

    QT_EXPECT_EQ_U64(toks[0].line, 1u);
    QT_EXPECT_EQ_U64(toks[1].line, 3u);
    QT_EXPECT_EQ_U64(toks[1].column, 15u);
    QT_EXPECT_EQ_U64(toks[2].line, 4u);
}

static void test_numbers(void)
{
    static const char src[] = "2 2.0 .5 1e3 1.5e-2 0.25E+1 7";
    static const int want[] = {
        QASM_T_INT, QASM_T_REAL, QASM_T_REAL, QASM_T_REAL, QASM_T_REAL,
        QASM_T_REAL, QASM_T_INT, QASM_T_EOF
    };

    qasm_error err;
    const size_t n = lex(src, &err);
    QT_ASSERT_EQ_U64(n, sizeof want / sizeof want[0]);

    for (size_t i = 0; i < n; ++i) {
        QT_EXPECT_EQ_U64(toks[i].kind, (uint64_t)want[i]);
    }
}

/*
 * `2e` is not a malformed number, it is the integer 2 followed by the
 * identifier e. Deciding that in the lexer would produce a worse message than
 * the parser's "unknown name 'e' in a parameter expression".
 */
static void test_bare_exponent(void)
{
    qasm_error err;
    const size_t n = lex("2e", &err);

    QT_ASSERT_EQ_U64(n, 3u);
    QT_EXPECT_EQ_U64(toks[0].kind, QASM_T_INT);
    QT_EXPECT_EQ_U64(toks[1].kind, QASM_T_ID);
}

static void test_string(void)
{
    qasm_error err;
    const size_t n = lex("include \"qelib1.inc\";", &err);

    QT_ASSERT_EQ_U64(n, 4u);
    QT_EXPECT_EQ_U64(toks[1].kind, QASM_T_STRING);
    QT_EXPECT_EQ_U64(toks[1].len, 12u); /* the quotes are part of the token */
}

static void test_empty(void)
{
    qasm_error err;

    QT_EXPECT_EQ_U64(lex("", &err), 1u); /* EOF alone */
    QT_EXPECT_EQ_U64(lex("   \n\t\n", &err), 1u);
    QT_EXPECT_EQ_U64(lex("// nothing but a comment\n", &err), 1u);
}

/* Every rejection reports a position, and none of them crashes. */
static void test_errors(void)
{
    static const struct {
        const char *src;
        uint32_t line;
        uint32_t column;
        const char *fragment;
    } cases[] = {
        {"x @ y", 1u, 3u, "unexpected character"},
        {"a\nb $", 2u, 3u, "unexpected character"},
        {"if (c = 1)", 1u, 7u, "'='"},
        {"include \"unterminated;\n", 1u, 9u, "unterminated string"},
        {"a /* open\n\n", 1u, 3u, "unterminated block comment"}
    };

    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        qasm_error err;
        memset(&err, 0, sizeof err);

        const size_t n = qasm_lex(cases[i].src, strlen(cases[i].src), NULL, 0u, &err);
        if (n != 0u) {
            qt_fail(__FILE__, __LINE__, "case %zu: expected a lexical error", i);
            continue;
        }
        QT_EXPECT_EQ_U64((uint64_t)err.line, cases[i].line);
        QT_EXPECT_EQ_U64((uint64_t)err.column, cases[i].column);
        if (strstr(err.message, cases[i].fragment) == NULL) {
            qt_fail(__FILE__, __LINE__, "case %zu: message \"%s\" lacks \"%s\"", i,
                    err.message, cases[i].fragment);
        }
    }
}

/* qasm_lex must accept a NULL error pointer: the parser passes one through. */
static void test_null_error(void)
{
    QT_EXPECT_EQ_U64(qasm_lex("@", 1u, NULL, 0u, NULL), 0u);
    QT_EXPECT_EQ_U64(qasm_lex("a", 1u, NULL, 0u, NULL), 2u);
}

int main(void)
{
    QT_RUN(test_kinds);
    QT_RUN(test_operators);
    QT_RUN(test_positions);
    QT_RUN(test_comments);
    QT_RUN(test_numbers);
    QT_RUN(test_bare_exponent);
    QT_RUN(test_string);
    QT_RUN(test_empty);
    QT_RUN(test_errors);
    QT_RUN(test_null_error);
    return qt_summary("test_qasm_lexer");
}
