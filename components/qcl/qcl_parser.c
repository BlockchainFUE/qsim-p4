/*
 * qcl_parser.c - recursive descent from tokens to a syntax tree.
 *
 * The grammar is Oemer's, minus what CLAUDE.md records as left out. Precedence,
 * from loosest to tightest:
 *
 *     or
 *     and
 *     not                       (prefix)
 *     == != < <= > >=
 *     &                         register concatenation
 *     + -
 *     * / %
 *     ^                         right associative
 *     -                         (prefix)
 *     f(x)  q[i]  q[i..j]       (postfix)
 *
 * Concatenation sits between comparison and addition because its operands are
 * registers and its result is a register: it never mixes with arithmetic, and
 * putting it there means `a & b` needs no parentheses in a gate argument while
 * `x + y` still binds tighter than anything that could take a register.
 *
 * The tree is built in an arena and never rewritten, so nothing here frees
 * anything; a failed parse releases the arena in one call. Errors carry a line
 * and a column and never abort - the input is a program someone wrote.
 */

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qcl_internal.h"
#include "qsim_platform.h"

void qcl_set_error(qcl_error *err, uint32_t line, uint32_t column,
                   const char *fmt, ...);

/* The whole program: the arena that owns the tree, and the tree. */
struct qcl_program {
    qcl_arena arena;
    qcl_node *body;     /* top-level statements, in order */
    qcl_node *routines; /* declarations, hoisted so order of definition is free */
    unsigned peak_qubits;
};

#define QCL_MAX_INCLUDES 32
#define QCL_MAX_INCLUDE_DEPTH 8

typedef struct {
    const char *src;
    const qcl_token *tok;
    size_t n_tok;
    size_t pos;
    qcl_program *prog;
    qcl_error *err;
    int failed;

    /*
     * Where the tree is being appended. These live here rather than in
     * parse_program because an include parses another file with the same
     * parser, and two nested loops each holding their own tail would have the
     * inner one overwrite the outer one's list.
     */
    qcl_node **body_tail;
    qcl_node **routine_tail;

    /* Include resolution: the directory of the file being parsed, and the ones
     * already pulled in, so a diamond does not declare anything twice. */
    const char *dir;
    const char *file; /* its name, for error messages */
    const char *included[QCL_MAX_INCLUDES];
    unsigned n_included;
    unsigned include_depth;
} parser;

/* -- helpers --------------------------------------------------------------- */

static const qcl_token *cur(const parser *p)
{
    return &p->tok[p->pos];
}

static const qcl_token *bump(parser *p)
{
    const qcl_token *t = &p->tok[p->pos];
    if (p->pos + 1u < p->n_tok) {
        p->pos++;
    }
    return t;
}

static int at(const parser *p, int kind)
{
    return p->tok[p->pos].kind == kind;
}

static int accept(parser *p, int kind)
{
    if (at(p, kind)) {
        (void)bump(p);
        return 1;
    }
    return 0;
}

static void *fail(parser *p, const qcl_token *t, const char *fmt, ...)
{
    char buf[QCL_ERROR_LEN];
    va_list ap;

    va_start(ap, fmt);
    (void)vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);

    if (!p->failed) { /* the first error is the informative one */
        if (p->file != NULL) {
            qcl_set_error(p->err, t != NULL ? t->line : 0u,
                          t != NULL ? t->column : 0u, "%s: %s", p->file, buf);
        } else {
            qcl_set_error(p->err, t != NULL ? t->line : 0u,
                          t != NULL ? t->column : 0u, "%s", buf);
        }
        p->failed = 1;
    }
    return NULL;
}

static int expect(parser *p, int kind, const char *context)
{
    if (accept(p, kind)) {
        return 1;
    }
    (void)fail(p, cur(p), "expected %s %s, found %s", qcl_token_name(kind),
               context, qcl_token_name(cur(p)->kind));
    return 0;
}

static qcl_node *node(parser *p, int kind, const qcl_token *at_tok)
{
    qcl_node *n = qcl_arena_alloc(&p->prog->arena, sizeof *n);
    if (n == NULL) {
        return fail(p, at_tok, "out of memory");
    }
    n->kind = (uint8_t)kind;
    n->line = at_tok != NULL ? at_tok->line : 0u;
    n->column = at_tok != NULL ? at_tok->column : 0u;
    n->file = p->file;
    return n;
}

static const char *intern(parser *p, const qcl_token *t)
{
    if ((size_t)t->len + 1u > QCL_MAX_NAME) {
        (void)fail(p, t, "name is longer than %d characters", QCL_MAX_NAME - 1);
        return NULL;
    }
    return qcl_arena_strndup(&p->prog->arena, p->src + t->start, t->len);
}

/* -- types ----------------------------------------------------------------- */

static int type_of_token(int kind, qcl_type *out)
{
    switch (kind) {
    case T_KW_INT:       *out = TY_INT;       return 1;
    case T_KW_REAL:      *out = TY_REAL;      return 1;
    case T_KW_BOOLEAN:   *out = TY_BOOLEAN;   return 1;
    case T_KW_STRING:    *out = TY_STRING;    return 1;
    case T_KW_QUREG:     *out = TY_QUREG;     return 1;
    case T_KW_QUVOID:    *out = TY_QUVOID;    return 1;
    case T_KW_QUCONST:   *out = TY_QUCONST;   return 1;
    case T_KW_QUSCRATCH: *out = TY_QUSCRATCH; return 1;
    case T_KW_QUCOND:    *out = TY_QUCOND;    return 1;
    case T_KW_COMPLEX:   *out = TY_COMPLEX;   return 1;
    default:             return 0;
    }
}

/*
 * `int vector p` and `complex matrix u` are one type each in QCL. They are
 * parsed so that a file using them gets past its declarations; using one is
 * refused at run time, which is a better failure than a syntax error twenty
 * lines earlier.
 */
static void skip_shape(parser *p)
{
    (void)(accept(p, T_KW_VECTOR) || accept(p, T_KW_MATRIX)
           || accept(p, T_KW_TENSOR));
}

/* -- expressions ----------------------------------------------------------- */

static qcl_node *parse_expr(parser *p);
static qcl_node *parse_statement(parser *p);

/* An identifier node from a token whose text is its name, whatever kind the
 * lexer gave it. */
static qcl_node *parse_primary_name(parser *p, const qcl_token *t)
{
    (void)bump(p);
    qcl_node *n = node(p, N_IDENT, t);
    if (n == NULL) {
        return NULL;
    }
    n->text = qcl_arena_strndup(&p->prog->arena, p->src + t->start, t->len);
    return n->text == NULL ? NULL : n;
}

static qcl_node *parse_primary(parser *p)
{
    const qcl_token *t = cur(p);

    switch (t->kind) {
    case T_INT: {
        (void)bump(p);
        qcl_node *n = node(p, N_INT, t);
        if (n == NULL) {
            return NULL;
        }
        char buf[32];
        if ((size_t)t->len >= sizeof buf) {
            return fail(p, t, "integer literal is too long");
        }
        memcpy(buf, p->src + t->start, t->len);
        buf[t->len] = '\0';
        n->ival = strtoll(buf, NULL, 10);
        return n;
    }
    case T_REAL: {
        (void)bump(p);
        qcl_node *n = node(p, N_REAL, t);
        if (n == NULL) {
            return NULL;
        }
        char buf[64];
        if ((size_t)t->len >= sizeof buf) {
            return fail(p, t, "numeric literal is too long");
        }
        memcpy(buf, p->src + t->start, t->len);
        buf[t->len] = '\0';
        n->rval = QS_STRTOR(buf, NULL);
        return n;
    }
    case T_STRING: {
        (void)bump(p);
        qcl_node *n = node(p, N_STRING, t);
        if (n == NULL) {
            return NULL;
        }
        /* The token spans the quotes. */
        n->text = qcl_arena_strndup(&p->prog->arena, p->src + t->start + 1u,
                                    t->len - 2u);
        return n;
    }
    case T_KW_TRUE:
    case T_KW_FALSE: {
        (void)bump(p);
        qcl_node *n = node(p, N_BOOL, t);
        if (n != NULL) {
            n->ival = t->kind == T_KW_TRUE ? 1 : 0;
        }
        return n;
    }
    case T_LPAREN: {
        (void)bump(p);
        qcl_node *inner = parse_expr(p);
        if (inner == NULL) {
            return NULL;
        }
        /* `(0,1)` is how QCL writes a complex constant. It is parsed so that a
         * file declaring one loads, and refused where it is used, since the
         * kernel has no complex arithmetic to evaluate it with. */
        if (accept(p, T_COMMA)) {
            qcl_node *pair = node(p, N_BINARY, t);
            if (pair == NULL) {
                return NULL;
            }
            pair->subkind = T_COMMA;
            pair->a = inner;
            pair->b = parse_expr(p);
            if (pair->b == NULL) {
                return NULL;
            }
            inner = pair;
        }
        if (!expect(p, T_RPAREN, "after a parenthesised expression")) {
            return NULL;
        }
        return inner;
    }
    case T_KW_INT:
    case T_KW_REAL:
    case T_KW_BOOLEAN:
    case T_KW_STRING:
        /* A type name followed by a parenthesis is a conversion: `int(x>=y)`
         * turns a boolean into 0 or 1, which is how QCL writes it. */
        if (p->tok[p->pos + 1u].kind != T_LPAREN) {
            break;
        }
        return parse_primary_name(p, t);

    case T_KW_COND:
        /* `cond` is a keyword where a routine is declared and a value inside
         * one: `quconst e = cond;` names the qubits the call is conditioned on.
         * It reaches the evaluator as an ordinary name. */
    case T_IDENT: {
        (void)bump(p);
        qcl_node *n = node(p, N_IDENT, t);
        if (n == NULL) {
            return NULL;
        }
        n->text = t->kind == T_KW_COND
                      ? qcl_arena_strndup(&p->prog->arena, "cond", 4u)
                      : intern(p, t);
        return n->text == NULL ? NULL : n;
    }
    default:
        break;
    }

    return fail(p, t, "expected a value, found %s", qcl_token_name(t->kind));
}

/* Calls and register slicing, both of which bind tighter than any operator. */
static qcl_node *parse_postfix(parser *p)
{
    qcl_node *n = parse_primary(p);

    while (n != NULL) {
        const qcl_token *t = cur(p);

        if (at(p, T_LPAREN) && n->kind == N_IDENT) {
            (void)bump(p);
            qcl_node *call = node(p, N_CALL, t);
            if (call == NULL) {
                return NULL;
            }
            call->text = n->text;

            qcl_node **tail = &call->list;
            if (!at(p, T_RPAREN)) {
                do {
                    qcl_node *arg = parse_expr(p);
                    if (arg == NULL) {
                        return NULL;
                    }
                    *tail = arg;
                    tail = &arg->next;
                } while (accept(p, T_COMMA));
            }
            if (!expect(p, T_RPAREN, "after the arguments")) {
                return NULL;
            }
            n = call;
            continue;
        }

        if (at(p, T_LBRACKET)) {
            (void)bump(p);
            qcl_node *index = node(p, N_INDEX, t);
            if (index == NULL) {
                return NULL;
            }
            index->a = n;
            index->b = parse_expr(p);
            if (index->b == NULL) {
                return NULL;
            }
            /* `q[a..b]` and `q[a:b]` give first and last; `q[a::n]` and
             * `q[a\\n]` give first and how many; `m[i,j]` subscripts a matrix,
             * which is parsed and refused at run time. */
            while (accept(p, T_COMMA)) {
                qcl_node *extra = parse_expr(p);
                if (extra == NULL) {
                    return NULL;
                }
                index->subkind = T_COMMA;
            }
            if (accept(p, T_RANGE_END)) {
                index->subkind = T_RANGE_END;
                index->c = parse_expr(p);
                if (index->c == NULL) {
                    return NULL;
                }
            } else if (accept(p, T_RANGE_LEN)) {
                index->subkind = T_RANGE_LEN;
                index->c = parse_expr(p);
                if (index->c == NULL) {
                    return NULL;
                }
            }
            if (!expect(p, T_RBRACKET, "after an index")) {
                return NULL;
            }
            n = index;
            continue;
        }

        break;
    }
    return n;
}

static qcl_node *parse_unary_power(parser *p);

/* Right associative, and tighter than unary minus, so -2^2 is -(2^2). */
static qcl_node *parse_power(parser *p)
{
    qcl_node *base = parse_postfix(p);
    if (base == NULL) {
        return NULL;
    }

    const qcl_token *t = cur(p);
    if (accept(p, T_CARET)) {
        qcl_node *n = node(p, N_BINARY, t);
        if (n == NULL) {
            return NULL;
        }
        n->subkind = T_CARET;
        n->a = base;
        /* The exponent is parsed by the level *above* this one, which is what
         * makes ^ right associative: 2^3^2 is 2^(3^2), and -2^2 is -(2^2). */
        n->b = parse_unary_power(p);
        return n->b == NULL ? NULL : n;
    }
    return base;
}

static qcl_node *parse_unary_power(parser *p)
{
    const qcl_token *t = cur(p);

    /* `#q` is the length of a register, and it binds tighter than any operator:
     * #q/2-1 is (#q)/2-1, which is how every loop over a register in Oemer's
     * library is written. */
    if (accept(p, T_HASH)) {
        qcl_node *n = node(p, N_UNARY, t);
        if (n == NULL) {
            return NULL;
        }
        n->subkind = T_HASH;
        n->a = parse_unary_power(p);
        return n->a == NULL ? NULL : n;
    }
    if (accept(p, T_MINUS)) {
        qcl_node *n = node(p, N_UNARY, t);
        if (n == NULL) {
            return NULL;
        }
        n->subkind = T_MINUS;
        n->a = parse_unary_power(p);
        return n->a == NULL ? NULL : n;
    }
    if (accept(p, T_PLUS)) {
        return parse_unary_power(p);
    }
    return parse_power(p);
}

/* One level of left-associative binary operators, given the set that binds at
 * this level and the parser for the level below. */
static qcl_node *parse_binary_level(parser *p, const int *ops, unsigned n_ops,
                                    qcl_node *(*below)(parser *))
{
    qcl_node *lhs = below(p);

    while (lhs != NULL) {
        const qcl_token *t = cur(p);
        unsigned matched = n_ops;

        for (unsigned i = 0; i < n_ops; ++i) {
            if (t->kind == ops[i]) {
                matched = i;
                break;
            }
        }
        if (matched == n_ops) {
            break;
        }
        (void)bump(p);

        qcl_node *n = node(p, N_BINARY, t);
        if (n == NULL) {
            return NULL;
        }
        n->subkind = (uint8_t)t->kind;
        n->a = lhs;
        n->b = below(p);
        if (n->b == NULL) {
            return NULL;
        }
        lhs = n;
    }
    return lhs;
}

static qcl_node *parse_mul(parser *p)
{
    static const int ops[] = {T_STAR, T_SLASH, T_PERCENT, T_KW_MOD};
    return parse_binary_level(p, ops, 4u, parse_unary_power);
}

static qcl_node *parse_add(parser *p)
{
    static const int ops[] = {T_PLUS, T_MINUS};
    return parse_binary_level(p, ops, 2u, parse_mul);
}

static qcl_node *parse_concat(parser *p)
{
    static const int ops[] = {T_AMP};
    return parse_binary_level(p, ops, 1u, parse_add);
}

static qcl_node *parse_compare(parser *p)
{
    static const int ops[] = {T_EQ, T_NE, T_LT, T_LE, T_GT, T_GE};
    return parse_binary_level(p, ops, 6u, parse_concat);
}

static qcl_node *parse_not(parser *p)
{
    const qcl_token *t = cur(p);

    if (accept(p, T_KW_NOT)) {
        qcl_node *n = node(p, N_UNARY, t);
        if (n == NULL) {
            return NULL;
        }
        n->subkind = T_KW_NOT;
        n->a = parse_not(p);
        return n->a == NULL ? NULL : n;
    }
    return parse_compare(p);
}

static qcl_node *parse_and(parser *p)
{
    static const int ops[] = {T_KW_AND};
    return parse_binary_level(p, ops, 1u, parse_not);
}

static qcl_node *parse_expr(parser *p)
{
    static const int ops[] = {T_KW_OR, T_KW_XOR};
    return parse_binary_level(p, ops, 2u, parse_and);
}

/* -- statements ------------------------------------------------------------ */

static qcl_node *parse_block(parser *p)
{
    const qcl_token *open = cur(p);
    if (!expect(p, T_LBRACE, "to open a block")) {
        return NULL;
    }

    qcl_node *block = node(p, N_BLOCK, open);
    if (block == NULL) {
        return NULL;
    }

    qcl_node **tail = &block->list;
    while (!at(p, T_RBRACE)) {
        if (at(p, T_EOF)) {
            return fail(p, open, "block is never closed");
        }
        qcl_node *stmt = parse_statement(p);
        if (stmt == NULL) {
            return NULL;
        }
        *tail = stmt;
        tail = &stmt->next;
    }
    (void)bump(p); /* '}' */
    return block;
}

/* A block, or a single statement where the grammar allows one. */
static qcl_node *parse_body(parser *p)
{
    return at(p, T_LBRACE) ? parse_block(p) : parse_statement(p);
}

static qcl_node *parse_declaration(parser *p, qcl_type type, int is_const)
{
    const qcl_token *name = cur(p);
    if (!at(p, T_IDENT)) {
        return fail(p, name, "expected a name after a type, found %s",
                    qcl_token_name(name->kind));
    }
    (void)bump(p);

    qcl_node *n = node(p, N_DECL, name);
    if (n == NULL) {
        return NULL;
    }
    n->subkind = (uint8_t)type;
    n->ival = is_const;
    n->text = intern(p, name);
    if (n->text == NULL) {
        return NULL;
    }

    /* `qureg q[4]` allocates; the size is an expression so that a routine can
     * size a scratch register from its arguments. */
    if (accept(p, T_LBRACKET)) {
        n->a = parse_expr(p);
        if (n->a == NULL || !expect(p, T_RBRACKET, "after a register size")) {
            return NULL;
        }
    }
    if (accept(p, T_ASSIGN)) {
        n->b = parse_expr(p);
        if (n->b == NULL) {
            return NULL;
        }
    }
    if (n->a == NULL && n->b == NULL && type == TY_QUREG) {
        return fail(p, name, "a quantum register needs either a size or a value "
                             "to alias");
    }
    return expect(p, T_SEMI, "after a declaration") ? n : NULL;
}

static qcl_node *parse_call_statement(parser *p, int inverse)
{
    const qcl_token *t = cur(p);
    qcl_node *call = parse_postfix(p);

    if (call == NULL) {
        return NULL;
    }
    if (call->kind != N_CALL) {
        return fail(p, t, "expected a call");
    }

    qcl_node *stmt = node(p, inverse ? N_INVERSE : N_CALL_STMT, t);
    if (stmt == NULL) {
        return NULL;
    }
    stmt->a = call;
    return expect(p, T_SEMI, "after a call") ? stmt : NULL;
}

static qcl_node *parse_statement(parser *p)
{
    const qcl_token *t = cur(p);
    qcl_type type;

    if (at(p, T_LBRACE)) {
        qcl_node *block = parse_block(p);
        if (block == NULL) {
            return NULL;
        }

        /*
         * QCL's do-until is written with the block first: `{ ... } until c;`.
         * Reading it as a block followed by a loop with an empty body is a
         * parse that succeeds and then spins forever, which is how this was
         * found - the interpreter's runaway-loop guard fired on Oemer's own
         * Shor, whose retry loop is exactly this shape.
         */
        const qcl_token *u = cur(p);
        if (accept(p, T_KW_UNTIL)) {
            qcl_node *loop = node(p, N_UNTIL, u);
            if (loop == NULL) {
                return NULL;
            }
            loop->a = parse_expr(p);
            if (loop->a == NULL) {
                return NULL;
            }
            loop->list = block;
            return expect(p, T_SEMI, "after an 'until' condition") ? loop : NULL;
        }
        return block;
    }
    if (accept(p, T_SEMI)) {
        qcl_node *n = node(p, N_BLOCK, t); /* an empty statement */
        return n;
    }

    if (type_of_token(t->kind, &type)) {
        (void)bump(p);
        skip_shape(p);
        return parse_declaration(p, type, 0);
    }
    if (accept(p, T_KW_CONST)) {
        /* QCL allows the type to be left out - `const n = #q;` - and takes it
         * from the value. */
        if (type_of_token(cur(p)->kind, &type)) {
            (void)bump(p);
            skip_shape(p);
            return parse_declaration(p, type, 1);
        }
        return parse_declaration(p, TY_INFER, 1);
    }

    if (accept(p, T_KW_IF)) {
        /*
         * QCL writes no parentheses around a condition, and a leading one is
         * therefore part of the expression rather than a delimiter - which
         * matters, because `if (a or b) and c {` is a condition that starts
         * with a parenthesis and does not end with one. Parsing the expression
         * and stopping where the block begins handles both, and needs no
         * special case for the parenthesised form this parser used to require.
         */
        qcl_node *n = node(p, N_IF, t);
        if (n == NULL) {
            return NULL;
        }
        n->a = parse_expr(p);
        if (n->a == NULL) {
            return NULL;
        }
        n->b = parse_body(p);
        if (n->b == NULL) {
            return NULL;
        }
        if (accept(p, T_KW_ELSE)) {
            n->c = parse_body(p);
            if (n->c == NULL) {
                return NULL;
            }
        }
        return n;
    }

    if (accept(p, T_KW_FOR)) {
        qcl_node *n = node(p, N_FOR, t);
        if (n == NULL) {
            return NULL;
        }
        const qcl_token *var = cur(p);
        if (!at(p, T_IDENT)) {
            return fail(p, var, "expected a loop variable after 'for'");
        }
        (void)bump(p);
        n->text = intern(p, var);
        if (n->text == NULL || !expect(p, T_ASSIGN, "after the loop variable")) {
            return NULL;
        }
        n->a = parse_expr(p);
        if (n->a == NULL || !expect(p, T_KW_TO, "after the initial value")) {
            return NULL;
        }
        n->b = parse_expr(p);
        if (n->b == NULL) {
            return NULL;
        }
        if (accept(p, T_KW_STEP)) {
            n->c = parse_expr(p);
            if (n->c == NULL) {
                return NULL;
            }
        }
        n->list = parse_body(p);
        return n->list == NULL ? NULL : n;
    }

    if (accept(p, T_KW_WHILE) || accept(p, T_KW_UNTIL)) {
        const int until = t->kind == T_KW_UNTIL;
        qcl_node *n = node(p, until ? N_UNTIL : N_WHILE, t);
        if (n == NULL) {
            return NULL;
        }
        n->a = parse_expr(p);
        if (n->a == NULL) {
            return NULL;
        }
        n->list = parse_body(p);
        return n->list == NULL ? NULL : n;
    }

    if (accept(p, T_KW_PRINT) || accept(p, T_KW_DUMP)) {
        qcl_node *n = node(p, t->kind == T_KW_PRINT ? N_PRINT : N_DUMP, t);
        if (n == NULL) {
            return NULL;
        }
        if (!at(p, T_SEMI)) {
            qcl_node **tail = &n->list;
            do {
                qcl_node *e = parse_expr(p);
                if (e == NULL) {
                    return NULL;
                }
                *tail = e;
                tail = &e->next;
            } while (accept(p, T_COMMA));
        }
        return expect(p, T_SEMI, "after the statement") ? n : NULL;
    }

    if (accept(p, T_KW_MEASURE)) {
        qcl_node *n = node(p, N_MEASURE, t);
        if (n == NULL) {
            return NULL;
        }
        n->a = parse_expr(p);
        if (n->a == NULL) {
            return NULL;
        }
        if (accept(p, T_COMMA)) {
            const qcl_token *var = cur(p);
            if (!at(p, T_IDENT)) {
                return fail(p, var, "expected a variable to measure into");
            }
            (void)bump(p);
            n->text = intern(p, var);
            if (n->text == NULL) {
                return NULL;
            }
        }
        return expect(p, T_SEMI, "after a measurement") ? n : NULL;
    }

    if (accept(p, T_KW_RESET)) {
        qcl_node *n = node(p, N_RESET, t);
        if (n == NULL) {
            return NULL;
        }
        if (!at(p, T_SEMI)) {
            n->a = parse_expr(p);
            if (n->a == NULL) {
                return NULL;
            }
        }
        return expect(p, T_SEMI, "after 'reset'") ? n : NULL;
    }

    /*
     * `exit "message";` stops the program with a message, and `break` leaves a
     * loop. Both are statements in QCL rather than functions.
     */
    if (accept(p, T_KW_EXIT)) {
        qcl_node *n = node(p, N_EXIT, t);
        if (n == NULL) {
            return NULL;
        }
        if (!at(p, T_SEMI)) {
            n->a = parse_expr(p);
            if (n->a == NULL) {
                return NULL;
            }
        }
        return expect(p, T_SEMI, "after 'exit'") ? n : NULL;
    }

    if (accept(p, T_KW_BREAK)) {
        qcl_node *n = node(p, N_BREAK, t);
        return n != NULL && expect(p, T_SEMI, "after 'break'") ? n : NULL;
    }

    /* `set seed 0;` is an interpreter option, and appears inside bodies as well
     * as at the top level. Parsed and skipped: none of the options it sets
     * exist here. */
    if (accept(p, T_KW_SET)) {
        while (!at(p, T_SEMI) && !at(p, T_EOF)) {
            (void)bump(p);
        }
        qcl_node *n = node(p, N_BLOCK, t);
        return n != NULL && expect(p, T_SEMI, "after a 'set'") ? n : NULL;
    }

    if (accept(p, T_KW_RETURN)) {
        qcl_node *n = node(p, N_RETURN, t);
        if (n == NULL) {
            return NULL;
        }
        if (!at(p, T_SEMI)) {
            n->a = parse_expr(p);
            if (n->a == NULL) {
                return NULL;
            }
        }
        return expect(p, T_SEMI, "after 'return'") ? n : NULL;
    }

    if (accept(p, T_BANG)) {
        return parse_call_statement(p, 1);
    }

    /* `list tf1;`, `plot`, `save` and friends drive the interpreter rather
     * than the computation, and are skipped whole. */
    if (accept(p, T_KW_DIRECTIVE) || accept(p, T_KW_INPUT)) {
        while (!at(p, T_SEMI) && !at(p, T_EOF)) {
            (void)bump(p);
        }
        qcl_node *n = node(p, N_BLOCK, t);
        return n != NULL && expect(p, T_SEMI, "after the statement") ? n : NULL;
    }

    /* What is left starts with a name: an assignment or a call. */
    if (at(p, T_IDENT)) {
        /* `m[i,j] = v;` assigns through a subscript. Parsed, and refused at run
         * time along with the matrices it exists for. */
        if (p->tok[p->pos + 1u].kind == T_LBRACKET) {
            const qcl_token *name = cur(p);
            qcl_node *target = parse_postfix(p);
            if (target == NULL) {
                return NULL;
            }
            if (accept(p, T_ASSIGN)) {
                qcl_node *n = node(p, N_ASSIGN, name);
                if (n == NULL) {
                    return NULL;
                }
                n->b = target; /* an indexed target, which eval refuses */
                n->a = parse_expr(p);
                if (n->a == NULL) {
                    return NULL;
                }
                return expect(p, T_SEMI, "after an assignment") ? n : NULL;
            }
            return fail(p, name, "expected an assignment");
        }
        if (p->tok[p->pos + 1u].kind == T_ASSIGN) {
            const qcl_token *name = bump(p);
            (void)bump(p); /* '=' */

            qcl_node *n = node(p, N_ASSIGN, name);
            if (n == NULL) {
                return NULL;
            }
            n->text = intern(p, name);
            if (n->text == NULL) {
                return NULL;
            }
            n->a = parse_expr(p);
            if (n->a == NULL) {
                return NULL;
            }
            return expect(p, T_SEMI, "after an assignment") ? n : NULL;
        }
        return parse_call_statement(p, 0);
    }

    return fail(p, t, "expected a statement, found %s", qcl_token_name(t->kind));
}

/* -- routines -------------------------------------------------------------- */

static qcl_node *parse_routine(parser *p, qcl_routine_kind kind,
                               qcl_type return_type, int has_return)
{
    const qcl_token *name = cur(p);
    if (!at(p, T_IDENT)) {
        return fail(p, name, "expected a routine name");
    }
    (void)bump(p);

    qcl_node *n = node(p, N_ROUTINE, name);
    if (n == NULL) {
        return NULL;
    }
    n->subkind = (uint8_t)kind;
    n->ival = has_return ? (int64_t)return_type : -1;
    n->text = intern(p, name);
    if (n->text == NULL || !expect(p, T_LPAREN, "after the routine name")) {
        return NULL;
    }

    qcl_node **tail = &n->list;
    if (!at(p, T_RPAREN)) {
        do {
            qcl_type type;
            if (!type_of_token(cur(p)->kind, &type)) {
                return fail(p, cur(p), "expected a parameter type, found %s",
                            qcl_token_name(cur(p)->kind));
            }
            (void)bump(p);
            skip_shape(p);

            const qcl_token *pname = cur(p);
            if (!at(p, T_IDENT)) {
                return fail(p, pname, "expected a parameter name");
            }
            (void)bump(p);

            qcl_node *param = node(p, N_DECL, pname);
            if (param == NULL) {
                return NULL;
            }
            param->subkind = (uint8_t)type;
            param->text = intern(p, pname);
            if (param->text == NULL) {
                return NULL;
            }
            *tail = param;
            tail = &param->next;
        } while (accept(p, T_COMMA));
    }
    if (!expect(p, T_RPAREN, "after the parameters")) {
        return NULL;
    }

    n->a = parse_block(p);
    return n->a == NULL ? NULL : n;
}

/* -- the driver ------------------------------------------------------------ */

static int parse_program(parser *p);

/*
 * Parses another file into the same program. The parser's position, source and
 * token array are swapped out and back, and the included file's text lives only
 * as long as its parse: everything that survives - names, strings - was copied
 * into the arena on the way through.
 */
static int parse_included(parser *p, const char *path, const qcl_token *site)
{
    if (p->include_depth >= QCL_MAX_INCLUDE_DEPTH) {
        (void)fail(p, site, "includes nested more than %d deep",
                   QCL_MAX_INCLUDE_DEPTH);
        return 0;
    }
    for (unsigned i = 0; i < p->n_included; ++i) {
        if (strcmp(p->included[i], path) == 0) {
            return 1; /* already in, and once is what was meant */
        }
    }
    if (p->n_included >= QCL_MAX_INCLUDES) {
        (void)fail(p, site, "more than %d included files", QCL_MAX_INCLUDES);
        return 0;
    }

    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        return 0; /* the caller tries the other spelling before giving up */
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        (void)fclose(f);
        return 0;
    }
    const long size = ftell(f);
    rewind(f);
    if (size < 0) {
        (void)fclose(f);
        return 0;
    }

    char *text = qsim_plat_alloc((size_t)size + 1u, QSIM_MEM_AUTO);
    if (text == NULL) {
        (void)fclose(f);
        (void)fail(p, site, "out of memory reading %s", path);
        return 0;
    }
    const size_t len = fread(text, 1u, (size_t)size, f);
    (void)fclose(f);
    text[len] = '\0';

    const size_t n_tok = qcl_lex(text, len, NULL, 0u, p->err);
    qcl_token *tok = n_tok > 0u
                         ? qsim_plat_alloc(n_tok * sizeof *tok, QSIM_MEM_AUTO)
                         : NULL;
    if (tok == NULL) {
        qsim_plat_free(text);
        p->failed = 1;
        return 0;
    }
    (void)qcl_lex(text, len, tok, n_tok, p->err);

    p->included[p->n_included++] = qcl_arena_strndup(&p->prog->arena, path,
                                                     strlen(path));

    /* The directory of the included file, so that its own includes resolve
     * against it rather than against whoever pulled it in. */
    const char *slash = strrchr(path, '/');
    const char *saved_dir = p->dir;
    const char *saved_file = p->file;
    if (slash != NULL) {
        p->dir = qcl_arena_strndup(&p->prog->arena, path,
                                   (size_t)(slash - path));
    }
    p->file = qcl_arena_strndup(&p->prog->arena, slash != NULL ? slash + 1 : path,
                                strlen(slash != NULL ? slash + 1 : path));

    const char *saved_src = p->src;
    const qcl_token *saved_tok = p->tok;
    const size_t saved_n = p->n_tok;
    const size_t saved_pos = p->pos;

    p->src = text;
    p->tok = tok;
    p->n_tok = n_tok;
    p->pos = 0u;
    p->include_depth++;

    const int ok = parse_program(p);

    p->include_depth--;
    p->src = saved_src;
    p->tok = saved_tok;
    p->n_tok = saved_n;
    p->pos = saved_pos;
    p->dir = saved_dir;
    p->file = saved_file;

    qsim_plat_free(tok);
    qsim_plat_free(text);
    return ok;
}

/* `include "shor";` and `include "dft.qcl";` are both written in the reference
 * library, so both spellings are tried. */
static int resolve_include(parser *p, const char *name, const qcl_token *site)
{
    char path[512];

    for (unsigned attempt = 0; attempt < 4u; ++attempt) {
        const char *dir = (attempt & 1u) == 0u && p->dir != NULL ? p->dir : ".";
        const char *suffix = attempt < 2u ? "" : ".qcl";

        /* An absolute name is taken as written, so a program kept anywhere can
         * include a library kept somewhere else. */
        if (name[0] == '/') {
            (void)snprintf(path, sizeof path, "%s%s", name, suffix);
        } else {
            (void)snprintf(path, sizeof path, "%s/%s%s", dir, name, suffix);
        }
        if (parse_included(p, path, site)) {
            return 1;
        }
        if (p->failed) {
            return 0;
        }
    }

    (void)fail(p, site, "cannot find '%s' to include", name);
    return 0;
}

static int parse_program(parser *p)
{
    qcl_node **body_tail = p->body_tail;
    qcl_node **routine_tail = p->routine_tail;

    while (!at(p, T_EOF)) {
        const qcl_token *t = cur(p);
        qcl_node *n = NULL;
        qcl_type type;

        /*
         * `set library 1;` and `include "file";` are directives to the
         * interpreter rather than statements. They are parsed and skipped: the
         * options do not apply here, and inclusion is left to whoever assembles
         * the source, which qcl_check does by being pointed at several files.
         */
        if (accept(p, T_KW_SET)) {
            while (!at(p, T_SEMI) && !at(p, T_EOF)) {
                (void)bump(p);
            }
            if (!expect(p, T_SEMI, "after a 'set'")) {
                return 0;
            }
            continue;
        }
        if (accept(p, T_KW_INCLUDE)) {
            const qcl_token *site = cur(p);
            if (!at(p, T_STRING)) {
                (void)fail(p, site, "expected a file name in quotes");
                return 0;
            }
            (void)bump(p);
            if (!expect(p, T_SEMI, "after an include")) {
                return 0;
            }

            char name[256];
            const size_t name_len = site->len >= 2u ? (size_t)site->len - 2u : 0u;
            if (name_len + 1u > sizeof name) {
                (void)fail(p, site, "file name is too long");
                return 0;
            }
            memcpy(name, p->src + site->start + 1u, name_len);
            name[name_len] = '\0';

            /* The tails are shared through the parser, so the included file
             * appends where this one left off. */
            p->body_tail = body_tail;
            p->routine_tail = routine_tail;
            if (!resolve_include(p, name, site)) {
                return 0;
            }
            body_tail = p->body_tail;
            routine_tail = p->routine_tail;
            continue;
        }

        /*
         * `extern` declares a routine the interpreter is expected to provide.
         * The declaration is skipped rather than recorded: calling one we do
         * not implement should say the name is unknown, which is true and
         * useful, rather than that it has no body.
         */
        if (accept(p, T_KW_EXTERN)) {
            while (!at(p, T_SEMI) && !at(p, T_EOF)) {
                (void)bump(p);
            }
            if (!expect(p, T_SEMI, "after an extern declaration")) {
                return 0;
            }
            continue;
        }

        /* `cond` marks a routine as conditionable. Every routine here already
         * is, since a quantum condition folds its controls into whatever the
         * body emits, so the qualifier is accepted and carries no information. */
        (void)accept(p, T_KW_COND);

        if (accept(p, T_KW_PROCEDURE)) {
            n = parse_routine(p, R_PROCEDURE, TY_INT, 0);
        } else if (accept(p, T_KW_OPERATOR)) {
            n = parse_routine(p, R_OPERATOR, TY_INT, 0);
        } else if (accept(p, T_KW_QUFUNCT)) {
            /* `qufunct operator f(...)` declares a routine that is both, which
             * for us is a qufunct: the stricter of the two. */
            (void)accept(p, T_KW_OPERATOR);
            n = parse_routine(p, R_QUFUNCT, TY_INT, 0);
        } else if (type_of_token(t->kind, &type)
                   && p->tok[p->pos + 1u].kind == T_KW_FUNCTION) {
            /* `int function f(...)`: not QCL, which has no such keyword, but
             * this parser accepted it before Oemer's library was run through
             * it and programs written against it still work. */
            (void)bump(p);
            (void)bump(p);
            n = parse_routine(p, R_FUNCTION, type, 1);
        } else if (type_of_token(t->kind, &type)
                   && (p->tok[p->pos + 1u].kind == T_KW_VECTOR
                       || p->tok[p->pos + 1u].kind == T_KW_MATRIX
                       || p->tok[p->pos + 1u].kind == T_KW_TENSOR)
                   && p->tok[p->pos + 2u].kind == T_IDENT
                   && p->tok[p->pos + 3u].kind == T_LPAREN) {
            /* `complex matrix diag(complex vector v) { ... }` */
            (void)bump(p);
            (void)bump(p);
            n = parse_routine(p, R_FUNCTION, type, 1);
        } else if (type_of_token(t->kind, &type)
                   && p->tok[p->pos + 1u].kind == T_IDENT
                   && p->tok[p->pos + 2u].kind == T_LPAREN) {
            /* `int findfactor(int n) { ... }` - the real form: a type, a name
             * and an argument list, with nothing to mark it as a routine but
             * the parenthesis. */
            (void)bump(p);
            n = parse_routine(p, R_FUNCTION, type, 1);
        } else {
            n = parse_statement(p);
            if (n == NULL) {
                return 0;
            }
            *body_tail = n;
            body_tail = &n->next;
            p->body_tail = body_tail;
            continue;
        }

        if (n == NULL) {
            return 0;
        }
        *routine_tail = n;
        routine_tail = &n->next;
        p->routine_tail = routine_tail;
    }
    p->body_tail = body_tail;
    p->routine_tail = routine_tail;
    return 1;
}

static qcl_program *parse_text(const char *text, size_t len, const char *dir,
                               const char *file, qcl_error *err)
{
    assert(text != NULL || len == 0u);

    if (err != NULL) {
        err->line = 0;
        err->column = 0;
        err->message[0] = '\0';
    }

    const size_t n_tok = qcl_lex(text, len, NULL, 0u, err);
    if (n_tok == 0u) {
        return NULL;
    }

    qcl_token *tok = qsim_plat_alloc(n_tok * sizeof *tok, QSIM_MEM_AUTO);
    qcl_program *prog = qsim_plat_alloc(sizeof *prog, QSIM_MEM_FAST);
    if (tok == NULL || prog == NULL) {
        qsim_plat_free(tok);
        qsim_plat_free(prog);
        qcl_set_error(err, 0u, 0u, "out of memory");
        return NULL;
    }
    memset(prog, 0, sizeof *prog);
    (void)qcl_lex(text, len, tok, n_tok, err);

    parser p;
    memset(&p, 0, sizeof p);
    p.src = text;
    p.tok = tok;
    p.n_tok = n_tok;
    p.prog = prog;
    p.err = err;
    p.body_tail = &prog->body;
    p.routine_tail = &prog->routines;
    p.dir = dir;
    p.file = file != NULL ? qcl_arena_strndup(&prog->arena, file, strlen(file))
                          : NULL;

    const int ok = parse_program(&p);
    qsim_plat_free(tok);

    if (!ok) {
        qcl_arena_release(&prog->arena);
        qsim_plat_free(prog);
        return NULL;
    }
    return prog;
}

qcl_program *qcl_parse(const char *text, size_t len, qcl_error *err)
{
    return parse_text(text, len, NULL, NULL, err);
}

qcl_program *qcl_parse_file(const char *path, qcl_error *err)
{
    assert(path != NULL);

    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        qcl_set_error(err, 0u, 0u, "cannot open %s", path);
        return NULL;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        (void)fclose(f);
        qcl_set_error(err, 0u, 0u, "cannot read %s", path);
        return NULL;
    }
    const long size = ftell(f);
    rewind(f);
    if (size < 0) {
        (void)fclose(f);
        qcl_set_error(err, 0u, 0u, "cannot size %s", path);
        return NULL;
    }

    char *text = qsim_plat_alloc((size_t)size + 1u, QSIM_MEM_AUTO);
    if (text == NULL) {
        (void)fclose(f);
        qcl_set_error(err, 0u, 0u, "out of memory");
        return NULL;
    }
    const size_t len = fread(text, 1u, (size_t)size, f);
    (void)fclose(f);
    text[len] = '\0';

    /* Includes resolve against this file's directory. */
    char dir[512];
    const char *slash = strrchr(path, '/');
    if (slash != NULL && (size_t)(slash - path) < sizeof dir) {
        memcpy(dir, path, (size_t)(slash - path));
        dir[slash - path] = '\0';
    } else {
        (void)snprintf(dir, sizeof dir, ".");
    }

    const char *base = strrchr(path, '/');
    qcl_program *prog = parse_text(text, len, dir,
                                   base != NULL ? base + 1 : path, err);
    qsim_plat_free(text);
    return prog;
}

void qcl_free(qcl_program *p)
{
    if (p == NULL) {
        return;
    }
    qcl_arena_release(&p->arena);
    qsim_plat_free(p);
}

unsigned qcl_peak_qubits(const qcl_program *p)
{
    assert(p != NULL);
    return p->peak_qubits;
}
