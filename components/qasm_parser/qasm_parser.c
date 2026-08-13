/*
 * qasm_parser.c - recursive descent over the OpenQASM 2.0 subset of qasm.h.
 *
 * Shape of the thing
 * ------------------
 * The source is tokenised once into an array, then parsed *twice* over that
 * array: the first pass counts the instructions it would emit, the second one
 * writes them into an array allocated to exactly that size. Parsing is a few
 * microseconds and cannot fail differently between the passes, since nothing
 * about the input changes; the alternative is a doubling buffer, which means
 * repeatedly reallocating and copying the largest object the parser owns on a
 * target whose scarce resource is contiguous memory.
 *
 * Everything is resolved at parse time. Register names become absolute qubit
 * indices, parameter expressions become qs_real values, whole-register
 * broadcasts become one instruction per qubit, and user-defined gates are
 * expanded at each call site by re-parsing the body's token range with the
 * formals bound. Nothing symbolic survives into qasm_inst, so the runner is a
 * switch over opcodes with no lookups.
 *
 * Gate bodies are also parsed once at their declaration, with dummy arguments
 * and with emission suppressed, so that a syntax error or an unknown gate inside
 * a gate that is never called is still reported. The only checks skipped in that
 * mode are the value-domain ones (division by zero, ln of a non-positive
 * number), because in a body those depend on the arguments a call will supply.
 *
 * Errors never abort. Every function below returns 1 on success and 0 after
 * calling fail(), which records the offending token's line and column.
 */

#include <inttypes.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "qasm_internal.h"
#include "qsim_platform.h"

/* -- built-in gates ------------------------------------------------------- */

/*
 * How a call's parameter list maps onto the opcode's parameters. Only two gates
 * need anything but a straight copy.
 */
typedef enum {
    SHAPE_DIRECT = 0, /* parameters copied as written */
    SHAPE_U2,         /* u2(phi, lambda) is U(pi/2, phi, lambda) */
    SHAPE_DROP        /* u0(gamma): an idle gate, the parameter is a duration */
} param_shape;

typedef struct {
    const char *name;
    uint8_t op;
    uint8_t n_params;
    uint8_t n_qubits;
    uint8_t shape;
} builtin;

/*
 * U and CX are defined by the language itself; everything else here is defined
 * by qelib1.inc, which `include "qelib1.inc";` selects. Each entry maps to the
 * kernel matching the *textual* qelib1 definition rather than to a lowering
 * through U and CX, so `x q;` stays an exact permutation instead of picking up
 * cos(pi/2) = -4.4e-08. host/tests/test_qasm_qelib1.c checks every row against
 * the qelib1 text.
 *
 * Note rz -> QASM_OP_P: qelib1 defines rz(phi) as u1(phi). See the header for
 * why that matters and what it costs.
 */
static const builtin BUILTINS[] = {
    {"U",     QASM_OP_U,     3u, 1u, SHAPE_DIRECT},
    {"CX",    QASM_OP_CX,    0u, 2u, SHAPE_DIRECT},

    {"u3",    QASM_OP_U,     3u, 1u, SHAPE_DIRECT},
    {"u2",    QASM_OP_U,     2u, 1u, SHAPE_U2},
    {"u1",    QASM_OP_P,     1u, 1u, SHAPE_DIRECT},
    {"u0",    QASM_OP_ID,    1u, 1u, SHAPE_DROP},
    {"u",     QASM_OP_U,     3u, 1u, SHAPE_DIRECT}, /* Qiskit's spelling of u3 */
    {"id",    QASM_OP_ID,    0u, 1u, SHAPE_DIRECT},
    {"x",     QASM_OP_X,     0u, 1u, SHAPE_DIRECT},
    {"y",     QASM_OP_Y,     0u, 1u, SHAPE_DIRECT},
    {"z",     QASM_OP_Z,     0u, 1u, SHAPE_DIRECT},
    {"h",     QASM_OP_H,     0u, 1u, SHAPE_DIRECT},
    {"s",     QASM_OP_S,     0u, 1u, SHAPE_DIRECT},
    {"sdg",   QASM_OP_SDG,   0u, 1u, SHAPE_DIRECT},
    {"t",     QASM_OP_T,     0u, 1u, SHAPE_DIRECT},
    {"tdg",   QASM_OP_TDG,   0u, 1u, SHAPE_DIRECT},
    {"rx",    QASM_OP_RX,    1u, 1u, SHAPE_DIRECT},
    {"ry",    QASM_OP_RY,    1u, 1u, SHAPE_DIRECT},
    {"rz",    QASM_OP_P,     1u, 1u, SHAPE_DIRECT},
    {"p",     QASM_OP_P,     1u, 1u, SHAPE_DIRECT}, /* Qiskit's spelling of u1 */

    {"cx",    QASM_OP_CX,    0u, 2u, SHAPE_DIRECT},
    {"cy",    QASM_OP_CY,    0u, 2u, SHAPE_DIRECT},
    {"cz",    QASM_OP_CZ,    0u, 2u, SHAPE_DIRECT},
    {"ch",    QASM_OP_CH,    0u, 2u, SHAPE_DIRECT},
    {"crx",   QASM_OP_CRX,   1u, 2u, SHAPE_DIRECT},
    {"cry",   QASM_OP_CRY,   1u, 2u, SHAPE_DIRECT},
    {"crz",   QASM_OP_CRZ,   1u, 2u, SHAPE_DIRECT},
    {"cu1",   QASM_OP_CP,    1u, 2u, SHAPE_DIRECT},
    {"cp",    QASM_OP_CP,    1u, 2u, SHAPE_DIRECT}, /* Qiskit's spelling of cu1 */
    {"cu3",   QASM_OP_CU,    3u, 2u, SHAPE_DIRECT},
    {"swap",  QASM_OP_SWAP,  0u, 2u, SHAPE_DIRECT},

    {"ccx",   QASM_OP_CCX,   0u, 3u, SHAPE_DIRECT},
    {"cswap", QASM_OP_CSWAP, 0u, 3u, SHAPE_DIRECT}
};

#define N_BUILTINS (sizeof BUILTINS / sizeof BUILTINS[0])

/* Functions allowed in a parameter expression, per the OpenQASM 2.0 grammar. */
typedef enum { FN_SIN, FN_COS, FN_TAN, FN_EXP, FN_LN, FN_SQRT } fn_id;

static const struct {
    const char *name;
    uint8_t id;
} FUNCTIONS[] = {
    {"sin", FN_SIN}, {"cos", FN_COS}, {"tan", FN_TAN},
    {"exp", FN_EXP}, {"ln", FN_LN},   {"sqrt", FN_SQRT}
};

#define N_FUNCTIONS (sizeof FUNCTIONS / sizeof FUNCTIONS[0])

/* -- parser state --------------------------------------------------------- */

typedef enum {
    EMIT_DRY = 0, /* validating a gate body: check everything, emit nothing */
    EMIT_COUNT,   /* pass 1 */
    EMIT_STORE    /* pass 2 */
} emit_mode;

/* A user-defined gate, held as token indices into the source's token array. */
typedef struct {
    uint32_t name_tok;
    uint32_t params[QASM_MAX_GATE_FORMALS];
    uint32_t qargs[QASM_MAX_GATE_FORMALS];
    uint32_t body_begin; /* first token of the body */
    uint32_t body_end;   /* the closing brace */
    uint8_t n_params;
    uint8_t n_qargs;
    uint8_t opaque;
} gate_decl;

/* One level of gate expansion: the formals bound to what the call site passed. */
typedef struct {
    const gate_decl *decl;
    qs_real params[QASM_MAX_GATE_FORMALS];
    unsigned qubits[QASM_MAX_GATE_FORMALS];
} gate_frame;

typedef struct {
    const char *src;
    const qasm_token *tok;
    size_t n_tok;
    size_t pos;

    qasm_program *prog;

    gate_decl decls[QASM_MAX_GATE_DECLS];
    unsigned n_decls;

    int mode;
    size_t n_emitted;

    const gate_frame *frame; /* NULL at top level */
    unsigned depth;

    unsigned cond_creg; /* QASM_NO_CREG unless inside an if */
    uint64_t cond_value;

    qasm_error *err;
} parser;

/* A qubit or bit operand: one bit, or a whole register to broadcast over. */
typedef struct {
    unsigned base; /* absolute index of the register's bit 0, or of the bit */
    unsigned size; /* register size, or 1 */
    int whole;
    const qasm_token *tok;
} arg_ref;

/* -- token helpers -------------------------------------------------------- */

static const qasm_token *cur(const parser *p)
{
    return &p->tok[p->pos];
}

static const qasm_token *bump(parser *p)
{
    const qasm_token *t = &p->tok[p->pos];
    if (p->pos + 1u < p->n_tok) {
        p->pos++; /* the EOF token repeats, so the parser cannot run off the end */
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

/* Token text against a literal, without the identifier-kind requirement of
 * qasm_token_is: the version number "2.0" is a QASM_T_REAL. */
static int text_eq(const parser *p, const qasm_token *t, const char *word)
{
    const size_t n = strlen(word);
    return (size_t)t->len == n && memcmp(p->src + t->start, word, n) == 0;
}

static int tokens_eq(const parser *p, const qasm_token *a, const qasm_token *b)
{
    return a->len == b->len
           && memcmp(p->src + a->start, p->src + b->start, (size_t)a->len) == 0;
}

/* "identifier 'q'", or "end of file". For error messages only. */
static void describe(const parser *p, const qasm_token *t, char *buf, size_t n)
{
    if (t->kind == QASM_T_EOF) {
        (void)snprintf(buf, n, "end of file");
    } else {
        (void)snprintf(buf, n, "%s '%.*s'", qasm_token_kind_name(t->kind),
                       (int)t->len, p->src + t->start);
    }
}

static int fail(parser *p, const qasm_token *t, const char *fmt, ...)
{
    char buf[QASM_ERROR_LEN];
    va_list ap;

    va_start(ap, fmt);
    (void)vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);

    qasm_set_error(p->err, t != NULL ? t->line : 0u, t != NULL ? t->column : 0u,
                   "%s", buf);
    return 0;
}

static int expect(parser *p, int kind, const char *context)
{
    if (accept(p, kind)) {
        return 1;
    }

    char found[64];
    describe(p, cur(p), found, sizeof found);
    return fail(p, cur(p), "expected %s %s, found %s", qasm_token_kind_name(kind),
                context, found);
}

/* nninteger, with overflow detected rather than wrapped. */
static int parse_uint(parser *p, const qasm_token *t, uint64_t *out)
{
    uint64_t v = 0u;

    for (uint32_t i = 0; i < t->len; ++i) {
        const uint64_t d = (uint64_t)(p->src[t->start + i] - '0');
        if (v > (UINT64_MAX - d) / 10u) {
            return fail(p, t, "integer literal is too large");
        }
        v = v * 10u + d;
    }
    *out = v;
    return 1;
}

/* -- parameter expressions ------------------------------------------------ */

static int parse_expr(parser *p, qs_real *out);

static int parse_number(parser *p, const qasm_token *t, qs_real *out)
{
    char buf[64];

    if ((size_t)t->len >= sizeof buf) {
        return fail(p, t, "numeric literal is too long");
    }
    memcpy(buf, p->src + t->start, (size_t)t->len);
    buf[t->len] = '\0';

    /* The lexer already validated the shape, so strto* cannot fail here; the
     * end pointer is checked anyway rather than trusted. */
    char *end = NULL;
    const qs_real v = QS_STRTOR(buf, &end);
    if (end == buf) {
        return fail(p, t, "malformed numeric literal '%s'", buf);
    }
    *out = v;
    return 1;
}

static int apply_function(parser *p, const qasm_token *t, unsigned id, qs_real v,
                          qs_real *out)
{
    switch ((fn_id)id) {
    case FN_SIN:  *out = QS_SIN(v); return 1;
    case FN_COS:  *out = QS_COS(v); return 1;
    case FN_TAN:  *out = QS_TAN(v); return 1;
    case FN_EXP:  *out = QS_EXP(v); return 1;
    case FN_LN:
        /* Domain errors are real errors at a call site, but inside a gate body
         * being validated the argument is a dummy, so they are not diagnosed
         * there - see the file header. */
        if (v <= QS_C(0.0)) {
            if (p->mode == EMIT_DRY) {
                *out = QS_C(0.0);
                return 1;
            }
            return fail(p, t, "ln of a non-positive value");
        }
        *out = QS_LOG(v);
        return 1;
    case FN_SQRT:
        if (v < QS_C(0.0)) {
            if (p->mode == EMIT_DRY) {
                *out = QS_C(0.0);
                return 1;
            }
            return fail(p, t, "sqrt of a negative value");
        }
        *out = QS_SQRT(v);
        return 1;
    }
    return fail(p, t, "unknown function");
}

static int parse_atom(parser *p, qs_real *out)
{
    const qasm_token *t = cur(p);

    if (t->kind == QASM_T_INT || t->kind == QASM_T_REAL) {
        (void)bump(p);
        return parse_number(p, t, out);
    }

    if (t->kind == QASM_T_LPAREN) {
        (void)bump(p);
        if (!parse_expr(p, out)) {
            return 0;
        }
        return expect(p, QASM_T_RPAREN, "after a parenthesised expression");
    }

    if (t->kind != QASM_T_ID) {
        char found[64];
        describe(p, t, found, sizeof found);
        return fail(p, t, "expected a number or a parameter, found %s", found);
    }

    if (qasm_token_is(p->src, t, "pi")) {
        (void)bump(p);
        *out = QS_PI;
        return 1;
    }

    for (size_t i = 0; i < N_FUNCTIONS; ++i) {
        if (qasm_token_is(p->src, t, FUNCTIONS[i].name)) {
            (void)bump(p);
            if (!expect(p, QASM_T_LPAREN, "after a function name")) {
                return 0;
            }
            qs_real v = QS_C(0.0);
            if (!parse_expr(p, &v)) {
                return 0;
            }
            if (!expect(p, QASM_T_RPAREN, "after a function argument")) {
                return 0;
            }
            return apply_function(p, t, FUNCTIONS[i].id, v, out);
        }
    }

    /* The only other name an expression may use is a formal parameter of the
     * gate whose body we are in. OpenQASM 2.0 gate bodies have no other scope. */
    if (p->frame != NULL) {
        const gate_decl *d = p->frame->decl;
        for (unsigned i = 0; i < d->n_params; ++i) {
            if (tokens_eq(p, t, &p->tok[d->params[i]])) {
                (void)bump(p);
                *out = p->frame->params[i];
                return 1;
            }
        }
    }

    return fail(p, t, "unknown name '%.*s' in a parameter expression", (int)t->len,
                p->src + t->start);
}

static int parse_unary(parser *p, qs_real *out);

/* Right-associative, and binding tighter than unary minus: -2^2 is -(2^2). */
static int parse_power(parser *p, qs_real *out)
{
    qs_real base = QS_C(0.0);
    if (!parse_atom(p, &base)) {
        return 0;
    }
    if (accept(p, QASM_T_CARET)) {
        qs_real e = QS_C(0.0);
        if (!parse_unary(p, &e)) {
            return 0;
        }
        base = QS_POW(base, e);
    }
    *out = base;
    return 1;
}

static int parse_unary(parser *p, qs_real *out)
{
    if (accept(p, QASM_T_MINUS)) {
        qs_real v = QS_C(0.0);
        if (!parse_unary(p, &v)) {
            return 0;
        }
        *out = -v;
        return 1;
    }
    if (accept(p, QASM_T_PLUS)) {
        return parse_unary(p, out);
    }
    return parse_power(p, out);
}

static int parse_term(parser *p, qs_real *out)
{
    qs_real acc = QS_C(0.0);
    if (!parse_unary(p, &acc)) {
        return 0;
    }

    for (;;) {
        const qasm_token *op = cur(p);
        if (accept(p, QASM_T_STAR)) {
            qs_real rhs = QS_C(0.0);
            if (!parse_unary(p, &rhs)) {
                return 0;
            }
            acc *= rhs;
        } else if (accept(p, QASM_T_SLASH)) {
            qs_real rhs = QS_C(0.0);
            if (!parse_unary(p, &rhs)) {
                return 0;
            }
            if (rhs == QS_C(0.0)) {
                if (p->mode != EMIT_DRY) {
                    return fail(p, op, "division by zero in a parameter expression");
                }
                rhs = QS_C(1.0); /* dummy arguments; see the file header */
            }
            acc /= rhs;
        } else {
            break;
        }
    }
    *out = acc;
    return 1;
}

static int parse_expr(parser *p, qs_real *out)
{
    qs_real acc = QS_C(0.0);
    if (!parse_term(p, &acc)) {
        return 0;
    }

    for (;;) {
        if (accept(p, QASM_T_PLUS)) {
            qs_real rhs = QS_C(0.0);
            if (!parse_term(p, &rhs)) {
                return 0;
            }
            acc += rhs;
        } else if (accept(p, QASM_T_MINUS)) {
            qs_real rhs = QS_C(0.0);
            if (!parse_term(p, &rhs)) {
                return 0;
            }
            acc -= rhs;
        } else {
            break;
        }
    }
    *out = acc;
    return 1;
}

/* -- registers and operands ----------------------------------------------- */

static const qasm_reg *find_reg(const parser *p, const qasm_reg *regs, unsigned n,
                                const qasm_token *t)
{
    for (unsigned i = 0; i < n; ++i) {
        if (qasm_token_is(p->src, t, regs[i].name)) {
            return &regs[i];
        }
    }
    return NULL;
}

/*
 * A quantum operand. At top level that is `name` or `name[k]`; inside a gate
 * body it is one of the gate's formal qubits, which may not be indexed.
 */
static int parse_qarg(parser *p, arg_ref *out)
{
    const qasm_token *name = cur(p);

    if (!at(p, QASM_T_ID)) {
        char found[64];
        describe(p, name, found, sizeof found);
        return fail(p, name, "expected a qubit, found %s", found);
    }
    (void)bump(p);

    out->tok = name;

    if (p->frame != NULL) {
        const gate_decl *d = p->frame->decl;
        for (unsigned i = 0; i < d->n_qargs; ++i) {
            if (tokens_eq(p, name, &p->tok[d->qargs[i]])) {
                if (at(p, QASM_T_LBRACKET)) {
                    return fail(p, cur(p),
                                "'%.*s' is a single qubit inside a gate body and "
                                "cannot be indexed",
                                (int)name->len, p->src + name->start);
                }
                out->base = p->frame->qubits[i];
                out->size = 1u;
                out->whole = 0;
                return 1;
            }
        }
        return fail(p, name, "unknown qubit '%.*s' in gate '%.*s'", (int)name->len,
                    p->src + name->start, (int)p->tok[d->name_tok].len,
                    p->src + p->tok[d->name_tok].start);
    }

    const qasm_reg *reg = find_reg(p, p->prog->qregs, p->prog->n_qregs, name);
    if (reg == NULL) {
        if (find_reg(p, p->prog->cregs, p->prog->n_cregs, name) != NULL) {
            return fail(p, name, "'%.*s' is a classical register, a qubit is "
                                 "required here",
                        (int)name->len, p->src + name->start);
        }
        return fail(p, name, "unknown quantum register '%.*s'", (int)name->len,
                    p->src + name->start);
    }

    if (accept(p, QASM_T_LBRACKET)) {
        const qasm_token *idx = cur(p);
        if (!at(p, QASM_T_INT)) {
            char found[64];
            describe(p, idx, found, sizeof found);
            return fail(p, idx, "expected an index, found %s", found);
        }
        (void)bump(p);

        uint64_t k = 0u;
        if (!parse_uint(p, idx, &k)) {
            return 0;
        }
        if (k >= (uint64_t)reg->size) {
            return fail(p, idx, "index %" PRIu64 " is out of range for '%s[%u]'", k,
                        reg->name, reg->size);
        }
        if (!expect(p, QASM_T_RBRACKET, "after a register index")) {
            return 0;
        }
        out->base = reg->offset + (unsigned)k;
        out->size = 1u;
        out->whole = 0;
        return 1;
    }

    out->base = reg->offset;
    out->size = reg->size;
    out->whole = 1;
    return 1;
}

/* The classical half of a measure, and the register of a condition. */
static int parse_carg(parser *p, arg_ref *out)
{
    const qasm_token *name = cur(p);

    if (!at(p, QASM_T_ID)) {
        char found[64];
        describe(p, name, found, sizeof found);
        return fail(p, name, "expected a classical bit, found %s", found);
    }
    (void)bump(p);

    out->tok = name;

    const qasm_reg *reg = find_reg(p, p->prog->cregs, p->prog->n_cregs, name);
    if (reg == NULL) {
        return fail(p, name, "unknown classical register '%.*s'", (int)name->len,
                    p->src + name->start);
    }

    if (accept(p, QASM_T_LBRACKET)) {
        const qasm_token *idx = cur(p);
        if (!at(p, QASM_T_INT)) {
            char found[64];
            describe(p, idx, found, sizeof found);
            return fail(p, idx, "expected an index, found %s", found);
        }
        (void)bump(p);

        uint64_t k = 0u;
        if (!parse_uint(p, idx, &k)) {
            return 0;
        }
        if (k >= (uint64_t)reg->size) {
            return fail(p, idx, "index %" PRIu64 " is out of range for '%s[%u]'", k,
                        reg->name, reg->size);
        }
        if (!expect(p, QASM_T_RBRACKET, "after a register index")) {
            return 0;
        }
        out->base = reg->offset + (unsigned)k;
        out->size = 1u;
        out->whole = 0;
        return 1;
    }

    out->base = reg->offset;
    out->size = reg->size;
    out->whole = 1;
    return 1;
}

/* -- emission ------------------------------------------------------------- */

static void emit_inst(parser *p, const qasm_inst *in)
{
    if (p->mode == EMIT_DRY) {
        return;
    }
    if (p->mode == EMIT_STORE) {
        assert(p->n_emitted < p->prog->n_inst);
        p->prog->inst[p->n_emitted] = *in;
    }
    p->n_emitted++;
}

static void emit_builtin(parser *p, const builtin *b, const qs_real *params,
                         const unsigned *qubits)
{
    qasm_inst in;
    memset(&in, 0, sizeof in);

    in.op = b->op;
    in.n_qubits = b->n_qubits;
    in.cond_creg = (uint8_t)p->cond_creg;
    in.cond_value = p->cond_value;

    for (unsigned i = 0; i < b->n_qubits; ++i) {
        in.qubits[i] = qubits[i];
    }

    switch ((param_shape)b->shape) {
    case SHAPE_DIRECT:
        in.n_params = b->n_params;
        for (unsigned i = 0; i < b->n_params; ++i) {
            in.params[i] = params[i];
        }
        break;
    case SHAPE_U2:
        in.n_params = 3u;
        in.params[0] = QS_PI / QS_C(2.0);
        in.params[1] = params[0];
        in.params[2] = params[1];
        break;
    case SHAPE_DROP:
        in.n_params = 0u;
        break;
    }

    emit_inst(p, &in);
}

/* -- gate calls ----------------------------------------------------------- */

static const gate_decl *find_decl(const parser *p, const qasm_token *name)
{
    for (unsigned i = 0; i < p->n_decls; ++i) {
        if (tokens_eq(p, name, &p->tok[p->decls[i].name_tok])) {
            return &p->decls[i];
        }
    }
    return NULL;
}

static const builtin *find_builtin(const parser *p, const qasm_token *name)
{
    for (size_t i = 0; i < N_BUILTINS; ++i) {
        if (qasm_token_is(p->src, name, BUILTINS[i].name)) {
            return &BUILTINS[i];
        }
    }
    return NULL;
}

static int expand_decl(parser *p, const gate_decl *d, const qs_real *params,
                       const unsigned *qubits, const qasm_token *where);

/*
 * One gate call, already parsed: run the broadcast and emit or expand once per
 * instance. Exactly one of `d` and `b` is non-NULL.
 */
static int apply_gate(parser *p, const qasm_token *name, const gate_decl *d,
                      const builtin *b, const qs_real *params,
                      const arg_ref *args, unsigned n_args)
{
    unsigned len = 1u;
    int have_register = 0;

    for (unsigned i = 0; i < n_args; ++i) {
        if (!args[i].whole) {
            continue;
        }
        if (have_register && args[i].size != len) {
            return fail(p, args[i].tok,
                        "registers in one gate call must have the same size "
                        "(%u here, %u earlier)",
                        args[i].size, len);
        }
        len = args[i].size;
        have_register = 1;
    }

    for (unsigned k = 0; k < len; ++k) {
        unsigned qubits[QASM_MAX_GATE_FORMALS];

        for (unsigned i = 0; i < n_args; ++i) {
            qubits[i] = args[i].whole ? args[i].base + k : args[i].base;
        }
        for (unsigned i = 0; i < n_args; ++i) {
            for (unsigned j = 0; j < i; ++j) {
                if (qubits[i] == qubits[j]) {
                    return fail(p, name,
                                "qubit %u appears twice in one gate call",
                                qubits[i]);
                }
            }
        }

        if (d != NULL) {
            if (!expand_decl(p, d, params, qubits, name)) {
                return 0;
            }
        } else {
            emit_builtin(p, b, params, qubits);
        }
    }
    return 1;
}

static int parse_gate_call(parser *p)
{
    const qasm_token *name = bump(p);

    qs_real params[QASM_MAX_GATE_FORMALS];
    unsigned n_params = 0u;

    if (accept(p, QASM_T_LPAREN)) {
        if (!at(p, QASM_T_RPAREN)) {
            do {
                if (n_params >= QASM_MAX_GATE_FORMALS) {
                    return fail(p, cur(p), "a gate takes at most %d parameters",
                                QASM_MAX_GATE_FORMALS);
                }
                if (!parse_expr(p, &params[n_params])) {
                    return 0;
                }
                n_params++;
            } while (accept(p, QASM_T_COMMA));
        }
        if (!expect(p, QASM_T_RPAREN, "after the parameter list")) {
            return 0;
        }
    }

    arg_ref args[QASM_MAX_GATE_FORMALS];
    unsigned n_args = 0u;

    do {
        if (n_args >= QASM_MAX_GATE_FORMALS) {
            return fail(p, cur(p), "a gate takes at most %d qubits",
                        QASM_MAX_GATE_FORMALS);
        }
        if (!parse_qarg(p, &args[n_args])) {
            return 0;
        }
        n_args++;
    } while (accept(p, QASM_T_COMMA));

    if (!expect(p, QASM_T_SEMI, "after a gate call")) {
        return 0;
    }

    /* A user declaration shadows a built-in of the same name: the file spells
     * out what it means, so there is nothing to guess. */
    const gate_decl *d = find_decl(p, name);
    if (d != NULL) {
        if (n_params != d->n_params || n_args != d->n_qargs) {
            return fail(p, name,
                        "gate '%.*s' takes %u parameter(s) and %u qubit(s), "
                        "%u and %u given",
                        (int)name->len, p->src + name->start, d->n_params,
                        d->n_qargs, n_params, n_args);
        }
        return apply_gate(p, name, d, NULL, params, args, n_args);
    }

    const builtin *b = find_builtin(p, name);
    if (b != NULL) {
        if (n_params != b->n_params || n_args != b->n_qubits) {
            return fail(p, name,
                        "gate '%s' takes %u parameter(s) and %u qubit(s), "
                        "%u and %u given",
                        b->name, b->n_params, b->n_qubits, n_params, n_args);
        }
        return apply_gate(p, name, NULL, b, params, args, n_args);
    }

    return fail(p, name,
                "unknown gate '%.*s'; it is neither built in nor declared with "
                "'gate' above",
                (int)name->len, p->src + name->start);
}

/* barrier, in a gate body or at the top level: validated, then discarded. */
static int parse_barrier(parser *p)
{
    (void)bump(p); /* barrier */

    do {
        arg_ref a;
        if (!parse_qarg(p, &a)) {
            return 0;
        }
    } while (accept(p, QASM_T_COMMA));

    return expect(p, QASM_T_SEMI, "after a barrier");
}

/* Inside a gate body only gate calls and barriers are legal. */
static int parse_body_statement(parser *p)
{
    const qasm_token *t = cur(p);

    if (t->kind != QASM_T_ID) {
        char found[64];
        describe(p, t, found, sizeof found);
        return fail(p, t, "expected a gate call inside a gate body, found %s",
                    found);
    }
    if (qasm_token_is(p->src, t, "barrier")) {
        return parse_barrier(p);
    }
    if (qasm_token_is(p->src, t, "measure") || qasm_token_is(p->src, t, "reset")
        || qasm_token_is(p->src, t, "if") || qasm_token_is(p->src, t, "gate")
        || qasm_token_is(p->src, t, "qreg") || qasm_token_is(p->src, t, "creg")) {
        return fail(p, t,
                    "'%.*s' is not allowed inside a gate body; a body may only "
                    "contain gate calls and barriers",
                    (int)t->len, p->src + t->start);
    }
    return parse_gate_call(p);
}

static int expand_decl(parser *p, const gate_decl *d, const qs_real *params,
                       const unsigned *qubits, const qasm_token *where)
{
    if (d->opaque) {
        const qasm_token *n = &p->tok[d->name_tok];
        return fail(p, where,
                    "gate '%.*s' is opaque: it is declared but has no body to run",
                    (int)n->len, p->src + n->start);
    }
    if (p->depth >= QASM_MAX_GATE_DEPTH) {
        return fail(p, where, "gate expansion nested deeper than %d levels",
                    QASM_MAX_GATE_DEPTH);
    }

    gate_frame frame;
    frame.decl = d;
    for (unsigned i = 0; i < d->n_params; ++i) {
        frame.params[i] = params[i];
    }
    for (unsigned i = 0; i < d->n_qargs; ++i) {
        frame.qubits[i] = qubits[i];
    }

    const gate_frame *saved_frame = p->frame;
    const size_t saved_pos = p->pos;

    p->frame = &frame;
    p->depth++;
    p->pos = d->body_begin;

    int ok = 1;
    while (ok && p->pos < (size_t)d->body_end) {
        ok = parse_body_statement(p);
    }

    p->frame = saved_frame;
    p->depth--;
    p->pos = saved_pos;
    return ok;
}

/*
 * Parses a body once at its declaration with dummy arguments and emission
 * suppressed, so a gate that is declared and never called is still checked.
 * Dummy parameters are 1, 2, 3, ... rather than all equal, so that an expression
 * like 1/(a-b) does not look like a division by zero.
 */
static int validate_decl(parser *p, const gate_decl *d)
{
    qs_real params[QASM_MAX_GATE_FORMALS];
    unsigned qubits[QASM_MAX_GATE_FORMALS];

    for (unsigned i = 0; i < d->n_params; ++i) {
        params[i] = QS_C(1.0) + (qs_real)i;
    }
    for (unsigned i = 0; i < d->n_qargs; ++i) {
        qubits[i] = i;
    }

    const int saved_mode = p->mode;
    p->mode = EMIT_DRY;
    const int ok = expand_decl(p, d, params, qubits, &p->tok[d->name_tok]);
    p->mode = saved_mode;
    return ok;
}

/* -- declarations --------------------------------------------------------- */

static int parse_reg_decl(parser *p, int quantum)
{
    const qasm_token *kw = bump(p);
    const qasm_token *name = cur(p);

    if (!at(p, QASM_T_ID)) {
        char found[64];
        describe(p, name, found, sizeof found);
        return fail(p, name, "expected a register name, found %s", found);
    }
    (void)bump(p);

    if ((size_t)name->len + 1u > QASM_MAX_NAME) {
        return fail(p, name, "register name is longer than %d characters",
                    QASM_MAX_NAME - 1);
    }
    if (find_reg(p, p->prog->qregs, p->prog->n_qregs, name) != NULL
        || find_reg(p, p->prog->cregs, p->prog->n_cregs, name) != NULL) {
        return fail(p, name, "'%.*s' is already declared", (int)name->len,
                    p->src + name->start);
    }

    if (!expect(p, QASM_T_LBRACKET, "after a register name")) {
        return 0;
    }
    const qasm_token *size_tok = cur(p);
    if (!at(p, QASM_T_INT)) {
        char found[64];
        describe(p, size_tok, found, sizeof found);
        return fail(p, size_tok, "expected a register size, found %s", found);
    }
    (void)bump(p);

    uint64_t size = 0u;
    if (!parse_uint(p, size_tok, &size)) {
        return 0;
    }
    if (size == 0u) {
        return fail(p, size_tok, "a register must have at least one bit");
    }
    if (!expect(p, QASM_T_RBRACKET, "after a register size")) {
        return 0;
    }
    if (!expect(p, QASM_T_SEMI, "after a register declaration")) {
        return 0;
    }

    qasm_reg *regs = quantum ? p->prog->qregs : p->prog->cregs;
    unsigned *n_regs = quantum ? &p->prog->n_qregs : &p->prog->n_cregs;
    unsigned *total = quantum ? &p->prog->n_qubits : &p->prog->n_clbits;

    if (*n_regs >= QASM_MAX_REGS) {
        return fail(p, kw, "more than %d %s registers", QASM_MAX_REGS,
                    quantum ? "quantum" : "classical");
    }
    if (quantum && (uint64_t)*total + size > (uint64_t)QSIM_MAX_QUBITS) {
        return fail(p, size_tok,
                    "the program would need %" PRIu64 " qubits, more than the "
                    "%d this simulator supports",
                    (uint64_t)*total + size, QSIM_MAX_QUBITS);
    }
    if (!quantum && size > (uint64_t)QASM_MAX_CREG_BITS) {
        return fail(p, size_tok,
                    "a classical register may have at most %d bits, so that "
                    "'if (c == n)' fits in 64 bits",
                    QASM_MAX_CREG_BITS);
    }

    qasm_reg *reg = &regs[*n_regs];
    memcpy(reg->name, p->src + name->start, (size_t)name->len);
    reg->name[name->len] = '\0';
    reg->size = (unsigned)size;
    reg->offset = *total;

    *n_regs += 1u;
    *total += (unsigned)size;
    return 1;
}

static int parse_gate_decl(parser *p, int opaque)
{
    const qasm_token *kw = bump(p); /* gate | opaque */
    const qasm_token *name = cur(p);

    if (!at(p, QASM_T_ID)) {
        char found[64];
        describe(p, name, found, sizeof found);
        return fail(p, name, "expected a gate name, found %s", found);
    }
    (void)bump(p);

    if (find_decl(p, name) != NULL) {
        return fail(p, name, "gate '%.*s' is declared twice", (int)name->len,
                    p->src + name->start);
    }
    if (p->n_decls >= QASM_MAX_GATE_DECLS) {
        return fail(p, kw, "more than %d gate declarations", QASM_MAX_GATE_DECLS);
    }

    gate_decl d;
    memset(&d, 0, sizeof d);
    d.name_tok = (uint32_t)(size_t)(name - p->tok);
    d.opaque = (uint8_t)(opaque ? 1 : 0);

    if (accept(p, QASM_T_LPAREN)) {
        if (!at(p, QASM_T_RPAREN)) {
            do {
                if (d.n_params >= QASM_MAX_GATE_FORMALS) {
                    return fail(p, cur(p), "a gate takes at most %d parameters",
                                QASM_MAX_GATE_FORMALS);
                }
                if (!at(p, QASM_T_ID)) {
                    char found[64];
                    describe(p, cur(p), found, sizeof found);
                    return fail(p, cur(p), "expected a parameter name, found %s",
                                found);
                }
                d.params[d.n_params++] = (uint32_t)(size_t)(cur(p) - p->tok);
                (void)bump(p);
            } while (accept(p, QASM_T_COMMA));
        }
        if (!expect(p, QASM_T_RPAREN, "after the parameter list")) {
            return 0;
        }
    }

    do {
        if (d.n_qargs >= QASM_MAX_GATE_FORMALS) {
            return fail(p, cur(p), "a gate takes at most %d qubits",
                        QASM_MAX_GATE_FORMALS);
        }
        if (!at(p, QASM_T_ID)) {
            char found[64];
            describe(p, cur(p), found, sizeof found);
            return fail(p, cur(p), "expected a qubit name, found %s", found);
        }
        d.qargs[d.n_qargs++] = (uint32_t)(size_t)(cur(p) - p->tok);
        (void)bump(p);
    } while (accept(p, QASM_T_COMMA));

    /* Formals share one namespace, and a repeated name would make the body
     * ambiguous rather than merely odd. */
    const unsigned n_formals = (unsigned)d.n_params + (unsigned)d.n_qargs;
    for (unsigned i = 0; i < n_formals; ++i) {
        const uint32_t a = i < d.n_params ? d.params[i] : d.qargs[i - d.n_params];
        for (unsigned j = 0; j < i; ++j) {
            const uint32_t b = j < d.n_params ? d.params[j] : d.qargs[j - d.n_params];
            if (tokens_eq(p, &p->tok[a], &p->tok[b])) {
                return fail(p, &p->tok[a], "'%.*s' is declared twice in gate '%.*s'",
                            (int)p->tok[a].len, p->src + p->tok[a].start,
                            (int)name->len, p->src + name->start);
            }
        }
    }

    if (opaque) {
        if (!expect(p, QASM_T_SEMI, "after an opaque declaration")) {
            return 0;
        }
    } else {
        if (!expect(p, QASM_T_LBRACE, "before a gate body")) {
            return 0;
        }
        d.body_begin = (uint32_t)p->pos;

        unsigned depth = 1u;
        while (depth != 0u) {
            if (at(p, QASM_T_EOF)) {
                return fail(p, kw, "gate body is never closed");
            }
            if (at(p, QASM_T_LBRACE)) {
                depth++;
            } else if (at(p, QASM_T_RBRACE)) {
                depth--;
                if (depth == 0u) {
                    break;
                }
            }
            (void)bump(p);
        }
        d.body_end = (uint32_t)p->pos; /* the closing brace */
        (void)bump(p);

        /* Validated before it is registered, so a body that calls the gate
         * being declared reports an unknown gate rather than recursing. */
        if (!validate_decl(p, &d)) {
            return 0;
        }
    }

    p->decls[p->n_decls++] = d;
    return 1;
}

/* -- statements ----------------------------------------------------------- */

static int parse_measure(parser *p)
{
    (void)bump(p); /* measure */

    arg_ref q;
    if (!parse_qarg(p, &q)) {
        return 0;
    }
    if (!expect(p, QASM_T_ARROW, "in a measure")) {
        return 0;
    }
    arg_ref c;
    if (!parse_carg(p, &c)) {
        return 0;
    }
    if (!expect(p, QASM_T_SEMI, "after a measure")) {
        return 0;
    }

    if (q.whole != c.whole || (q.whole && q.size != c.size)) {
        return fail(p, q.tok,
                    "measure needs one qubit and one bit, or two registers of "
                    "the same size");
    }

    const unsigned len = q.whole ? q.size : 1u;
    for (unsigned k = 0; k < len; ++k) {
        qasm_inst in;
        memset(&in, 0, sizeof in);
        in.op = (uint8_t)QASM_OP_MEASURE;
        in.n_qubits = 1u;
        in.qubits[0] = q.base + (q.whole ? k : 0u);
        in.clbit = c.base + (c.whole ? k : 0u);
        in.cond_creg = (uint8_t)p->cond_creg;
        in.cond_value = p->cond_value;
        emit_inst(p, &in);
    }
    return 1;
}

static int parse_reset(parser *p)
{
    (void)bump(p); /* reset */

    arg_ref q;
    if (!parse_qarg(p, &q)) {
        return 0;
    }
    if (!expect(p, QASM_T_SEMI, "after a reset")) {
        return 0;
    }

    const unsigned len = q.whole ? q.size : 1u;
    for (unsigned k = 0; k < len; ++k) {
        qasm_inst in;
        memset(&in, 0, sizeof in);
        in.op = (uint8_t)QASM_OP_RESET;
        in.n_qubits = 1u;
        in.qubits[0] = q.base + (q.whole ? k : 0u);
        in.cond_creg = (uint8_t)p->cond_creg;
        in.cond_value = p->cond_value;
        emit_inst(p, &in);
    }
    return 1;
}

static int parse_statement(parser *p);

static int parse_if(parser *p)
{
    (void)bump(p); /* if */

    if (!expect(p, QASM_T_LPAREN, "after 'if'")) {
        return 0;
    }
    const qasm_token *name = cur(p);
    if (!at(p, QASM_T_ID)) {
        char found[64];
        describe(p, name, found, sizeof found);
        return fail(p, name, "expected a classical register, found %s", found);
    }
    (void)bump(p);

    const qasm_reg *reg = find_reg(p, p->prog->cregs, p->prog->n_cregs, name);
    if (reg == NULL) {
        return fail(p, name, "unknown classical register '%.*s'", (int)name->len,
                    p->src + name->start);
    }
    if (!expect(p, QASM_T_EQEQ, "in a condition")) {
        return 0;
    }
    const qasm_token *value_tok = cur(p);
    if (!at(p, QASM_T_INT)) {
        char found[64];
        describe(p, value_tok, found, sizeof found);
        return fail(p, value_tok, "expected an integer, found %s", found);
    }
    (void)bump(p);

    uint64_t value = 0u;
    if (!parse_uint(p, value_tok, &value)) {
        return 0;
    }
    if (!expect(p, QASM_T_RPAREN, "after a condition")) {
        return 0;
    }

    const qasm_token *body = cur(p);
    if (qasm_token_is(p->src, body, "if")) {
        return fail(p, body, "conditions cannot be nested");
    }
    if (body->kind != QASM_T_ID || qasm_token_is(p->src, body, "gate")
        || qasm_token_is(p->src, body, "qreg") || qasm_token_is(p->src, body, "creg")
        || qasm_token_is(p->src, body, "barrier")
        || qasm_token_is(p->src, body, "opaque")
        || qasm_token_is(p->src, body, "include")) {
        char found[64];
        describe(p, body, found, sizeof found);
        return fail(p, body,
                    "only a gate call, a measure or a reset can be conditional, "
                    "found %s",
                    found);
    }

    p->cond_creg = (unsigned)(reg - p->prog->cregs);
    p->cond_value = value;

    const int ok = parse_statement(p);

    p->cond_creg = QASM_NO_CREG;
    p->cond_value = 0u;
    return ok;
}

static int parse_include(parser *p)
{
    (void)bump(p); /* include */

    const qasm_token *file = cur(p);
    if (!at(p, QASM_T_STRING)) {
        char found[64];
        describe(p, file, found, sizeof found);
        return fail(p, file, "expected a file name in quotes, found %s", found);
    }
    (void)bump(p);

    /* The token spans the quotes, so they are part of the comparison. */
    if (!text_eq(p, file, "\"qelib1.inc\"")) {
        return fail(p, file,
                    "only include \"qelib1.inc\" is supported, and its gates are "
                    "built in");
    }
    return expect(p, QASM_T_SEMI, "after an include");
}

static int parse_statement(parser *p)
{
    const qasm_token *t = cur(p);

    if (t->kind != QASM_T_ID) {
        char found[64];
        describe(p, t, found, sizeof found);
        return fail(p, t, "expected a statement, found %s", found);
    }

    if (qasm_token_is(p->src, t, "include")) {
        return parse_include(p);
    }
    if (qasm_token_is(p->src, t, "qreg")) {
        return parse_reg_decl(p, 1);
    }
    if (qasm_token_is(p->src, t, "creg")) {
        return parse_reg_decl(p, 0);
    }
    if (qasm_token_is(p->src, t, "gate")) {
        return parse_gate_decl(p, 0);
    }
    if (qasm_token_is(p->src, t, "opaque")) {
        return parse_gate_decl(p, 1);
    }
    if (qasm_token_is(p->src, t, "barrier")) {
        return parse_barrier(p);
    }
    if (qasm_token_is(p->src, t, "if")) {
        return parse_if(p);
    }
    if (qasm_token_is(p->src, t, "measure")) {
        return parse_measure(p);
    }
    if (qasm_token_is(p->src, t, "reset")) {
        return parse_reset(p);
    }
    if (qasm_token_is(p->src, t, "OPENQASM")) {
        return fail(p, t, "the OPENQASM header may only appear once, first");
    }
    return parse_gate_call(p);
}

static int parse_program(parser *p)
{
    const qasm_token *t = cur(p);

    if (!qasm_token_is(p->src, t, "OPENQASM")) {
        char found[64];
        describe(p, t, found, sizeof found);
        return fail(p, t, "a program must begin with 'OPENQASM 2.0;', found %s",
                    found);
    }
    (void)bump(p);

    const qasm_token *version = cur(p);
    if ((version->kind != QASM_T_REAL && version->kind != QASM_T_INT)
        || !(text_eq(p, version, "2.0") || text_eq(p, version, "2"))) {
        char found[64];
        describe(p, version, found, sizeof found);
        return fail(p, version,
                    "this parser implements OpenQASM 2.0, found version %s", found);
    }
    (void)bump(p);

    if (!expect(p, QASM_T_SEMI, "after the version")) {
        return 0;
    }

    while (!at(p, QASM_T_EOF)) {
        if (!parse_statement(p)) {
            return 0;
        }
    }
    return 1;
}

/* -- driver --------------------------------------------------------------- */

static void parser_init(parser *p, const char *src, const qasm_token *tok,
                        size_t n_tok, qasm_program *prog, int mode,
                        qasm_error *err)
{
    memset(p, 0, sizeof *p);
    p->src = src;
    p->tok = tok;
    p->n_tok = n_tok;
    p->pos = 0u;
    p->prog = prog;
    p->mode = mode;
    p->cond_creg = QASM_NO_CREG;
    p->err = err;
}

/* Registers are rebuilt from scratch by each pass; the instruction array is not. */
static void program_reset_registers(qasm_program *prog)
{
    prog->n_qubits = 0u;
    prog->n_clbits = 0u;
    prog->n_qregs = 0u;
    prog->n_cregs = 0u;
}

qasm_program *qasm_parse(const char *text, size_t len, qasm_error *err)
{
    assert(text != NULL || len == 0u);

    if (err != NULL) {
        err->line = 0;
        err->column = 0;
        err->message[0] = '\0';
    }

    const size_t n_tok = qasm_lex(text, len, NULL, 0u, err);
    if (n_tok == 0u) {
        return NULL;
    }

    qasm_token *tok = qsim_plat_alloc(n_tok * sizeof *tok, QSIM_MEM_AUTO);
    parser *p = qsim_plat_alloc(sizeof *p, QSIM_MEM_FAST);
    qasm_program *prog = qsim_plat_alloc(sizeof *prog, QSIM_MEM_FAST);

    if (tok == NULL || p == NULL || prog == NULL) {
        qsim_plat_free(tok);
        qsim_plat_free(p);
        qsim_plat_free(prog);
        qasm_set_error(err, 0u, 0u, "out of memory");
        return NULL;
    }
    memset(prog, 0, sizeof *prog);
    (void)qasm_lex(text, len, tok, n_tok, err);

    /* Pass 1: count. */
    parser_init(p, text, tok, n_tok, prog, EMIT_COUNT, err);
    if (!parse_program(p)) {
        goto failed;
    }
    prog->n_inst = p->n_emitted;

    if (prog->n_inst > 0u) {
        prog->inst = qsim_plat_alloc(prog->n_inst * sizeof *prog->inst,
                                     QSIM_MEM_AUTO);
        if (prog->inst == NULL) {
            qasm_set_error(err, 0u, 0u, "out of memory");
            goto failed;
        }
    }

    /* Pass 2: fill. Same input and same code, so this cannot fail; if it ever
     * does, it is a parser bug and the program is discarded rather than
     * returned half-built. */
    program_reset_registers(prog);
    parser_init(p, text, tok, n_tok, prog, EMIT_STORE, err);
    if (!parse_program(p)) {
        goto failed;
    }
    assert(p->n_emitted == prog->n_inst);

    qsim_plat_free(p);
    qsim_plat_free(tok);
    return prog;

failed:
    qsim_plat_free(prog->inst);
    qsim_plat_free(prog);
    qsim_plat_free(p);
    qsim_plat_free(tok);
    return NULL;
}

void qasm_free(qasm_program *p)
{
    if (p == NULL) {
        return;
    }
    qsim_plat_free(p->inst);
    qsim_plat_free(p);
}

/* -- inspection ----------------------------------------------------------- */

unsigned qasm_n_qubits(const qasm_program *p)
{
    assert(p != NULL);
    return p->n_qubits;
}

unsigned qasm_n_clbits(const qasm_program *p)
{
    assert(p != NULL);
    return p->n_clbits;
}

size_t qasm_n_inst(const qasm_program *p)
{
    assert(p != NULL);
    return p->n_inst;
}

const qasm_inst *qasm_inst_list(const qasm_program *p)
{
    assert(p != NULL);
    return p->inst;
}

const qasm_reg *qasm_qregs(const qasm_program *p, unsigned *n)
{
    assert(p != NULL && n != NULL);
    *n = p->n_qregs;
    return p->qregs;
}

const qasm_reg *qasm_cregs(const qasm_program *p, unsigned *n)
{
    assert(p != NULL && n != NULL);
    *n = p->n_cregs;
    return p->cregs;
}

const char *qasm_op_name(qasm_op op)
{
    static const char *const NAMES[QASM_OP_COUNT] = {
        "id", "h", "x", "y", "z", "s", "sdg", "t", "tdg",
        "rx", "ry", "rz", "p", "u",
        "cx", "cy", "cz", "ch", "crx", "cry", "crz", "cp", "cu",
        "swap", "ccx", "cswap",
        "measure", "reset"
    };

    if ((unsigned)op >= (unsigned)QASM_OP_COUNT) {
        return "?";
    }
    return NAMES[op];
}
