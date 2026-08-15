/*
 * qcl_eval.c - walking the tree.
 *
 * A tree-walking interpreter rather than a compiler to bytecode: the programs
 * this runs are tens to thousands of statements and every one of them is dwarfed
 * by the gate it applies, so the interpreter's own speed is not a quantity worth
 * optimising. What is worth having is that a failure points at a line.
 *
 * Quantum registers
 * -----------------
 * A register is a list of qubit indices, so `q[2..5]` and `a & b` are ordinary
 * values rather than special forms, and a gate applies to whatever list it is
 * handed. Qubits come from a bitmap allocator over the qsim_state; a declaration
 * with a size allocates and one with an initialiser aliases, and leaving a scope
 * frees exactly what was allocated in it.
 *
 * Single-qubit gates apply to every qubit of their argument, which is QCL's rule
 * and the reason `H(q)` prepares a uniform superposition in one line. Two-qubit
 * gates broadcast the way the OpenQASM parser broadcasts: equal sizes pair up
 * elementwise, and a single qubit repeats.
 *
 * Emission
 * --------
 * Gates are not applied directly. Everything goes through emit(), which takes
 * the triple qsim_apply_masked_1q takes - matrix, target, control mask - and
 * currently applies it. That indirection is the whole point of the phase: the
 * next increment makes emit() able to record instead, and `!op`, invocation
 * under controls and scratch uncomputation all become transformations on what it
 * recorded.
 */

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qcl_internal.h"
#include "qsim_rng.h"
#include "qsim_platform.h"

void qcl_set_error(qcl_error *err, uint32_t line, uint32_t column,
                   const char *fmt, ...);

struct qcl_program {
    qcl_arena arena;
    qcl_node *body;
    qcl_node *routines;
    unsigned peak_qubits;
};

/* -- the operation trace --------------------------------------------------- */

/*
 * Every quantum operation the interpreter performs, in the one shape the kernel
 * takes: a 2x2 matrix, a target, and a control mask. Both hard features are
 * transformations on a list of these - inverse walks it backwards conjugating
 * each matrix, and a controlled invocation ORs into each mask - so neither
 * needs to know what gate anything was.
 */
typedef struct {
    qs_real m[8];
    uint64_t mask;
    uint32_t target;
} qcl_op;

typedef struct {
    qcl_op *ops;
    size_t n;
    size_t cap;
} qcl_trace;

static int trace_push(qcl_trace *tr, const qs_real m[8], unsigned target,
                      uint64_t mask)
{
    if (tr->n == tr->cap) {
        const size_t cap = tr->cap == 0u ? 64u : tr->cap * 2u;
        qcl_op *grown = qsim_plat_alloc(cap * sizeof *grown, QSIM_MEM_AUTO);
        if (grown == NULL) {
            return 0;
        }
        if (tr->ops != NULL) {
            memcpy(grown, tr->ops, tr->n * sizeof *grown);
            qsim_plat_free(tr->ops);
        }
        tr->ops = grown;
        tr->cap = cap;
    }

    qcl_op *op = &tr->ops[tr->n++];
    memcpy(op->m, m, 8u * sizeof *m);
    op->target = target;
    op->mask = mask;
    return 1;
}

static void trace_release(qcl_trace *tr)
{
    qsim_plat_free(tr->ops);
    tr->ops = NULL;
    tr->n = 0u;
    tr->cap = 0u;
}

/*
 * The inverse of a unitary 2x2 is its conjugate transpose, which is why the
 * trace stores matrices rather than gate names: there is no table to keep in
 * step with the gate set, and a gate the language gains tomorrow is invertible
 * the day it is added.
 */
static void dagger(const qs_real m[8], qs_real out[8])
{
    out[QSIM_M00_RE] = m[QSIM_M00_RE];
    out[QSIM_M00_IM] = -m[QSIM_M00_IM];
    out[QSIM_M01_RE] = m[QSIM_M10_RE];
    out[QSIM_M01_IM] = -m[QSIM_M10_IM];
    out[QSIM_M10_RE] = m[QSIM_M01_RE];
    out[QSIM_M10_IM] = -m[QSIM_M01_IM];
    out[QSIM_M11_RE] = m[QSIM_M11_RE];
    out[QSIM_M11_IM] = -m[QSIM_M11_IM];
}

/* -- interpreter state ----------------------------------------------------- */

typedef struct {
    const char *name;
    qcl_value value;
    unsigned scope;
    int is_const;

    /* For a quscratch register: where the log stood when it was declared, so
     * that dying it knows which operations are its own to undo. */
    int is_scratch;
    size_t log_mark;
} symbol;

typedef enum { FLOW_NORMAL, FLOW_RETURN, FLOW_BREAK, FLOW_ERROR } flow;

typedef struct {
    qcl_program *prog;
    qsim_state *state;
    qcl_output_fn out;
    void *out_ctx;
    qcl_error *err;

    symbol *symbols;
    unsigned n_symbols;
    unsigned cap_symbols;
    unsigned scope;

    /* One bit per qubit of the register, set while it is allocated. */
    uint64_t used;
    unsigned n_qubits;
    unsigned live_peak;

    unsigned depth;
    qcl_value return_value;
    int failed;

    /*
     * The three features that make this QCL rather than a quantum-flavoured
     * BASIC, and the state each needs.
     *
     * `capture` is set while an operation sequence is being collected instead
     * of applied, which is what `!` does before replaying it backwards.
     *
     * `log` records operations *as they are applied*, so that a scratch
     * register can undo its own computation when it dies. Recording is only on
     * while some scratch is live, since otherwise a long program would keep
     * every gate it ever ran.
     *
     * `controls` is OR'd into every operation emitted, which is how a routine
     * invoked under a quantum condition becomes a controlled routine.
     */
    qcl_trace *capture;
    qcl_trace log;
    int logging;
    uint64_t controls;

    /* Qubits a quconst parameter named: usable as controls, never as targets. */
    uint64_t constant;

    /* The kind of routine being run, so that an operator can be stopped from
     * measuring rather than silently becoming non-unitary. */
    int routine_kind;

    /* random() draws from here rather than from the register's stream, so that
     * a program's classical coin flips do not depend on how many qubits it
     * measured. Seeded fixed, because a simulator that is irreproducible by
     * default is hard to debug - qcl_run's caller can reseed the register but
     * this one is the language's own. */
    qsim_rng rng;
    int rng_ready;
} interp;

static flow fail_at(interp *in, const qcl_node *n, const char *fmt, ...)
{
    char buf[QCL_ERROR_LEN];
    va_list ap;

    va_start(ap, fmt);
    (void)vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);

    if (!in->failed) {
        if (n != NULL && n->file != NULL) {
            qcl_set_error(in->err, n->line, n->column, "%s: %s", n->file, buf);
        } else {
            qcl_set_error(in->err, n != NULL ? n->line : 0u,
                          n != NULL ? n->column : 0u, "%s", buf);
        }
        in->failed = 1;
    }
    return FLOW_ERROR;
}

/* -- output ---------------------------------------------------------------- */

static void emit_line(interp *in, const char *text)
{
    if (in->out != NULL) {
        in->out(in->out_ctx, text);
    }
}

/* -- values ---------------------------------------------------------------- */

static qcl_value value_int(int64_t v)
{
    qcl_value out;
    memset(&out, 0, sizeof out);
    out.kind = V_INT;
    out.i = v;
    return out;
}

static qcl_value value_real(qs_real v)
{
    qcl_value out;
    memset(&out, 0, sizeof out);
    out.kind = V_REAL;
    out.r = v;
    return out;
}

static qcl_value value_bool(int v)
{
    qcl_value out;
    memset(&out, 0, sizeof out);
    out.kind = V_BOOLEAN;
    out.i = v != 0;
    return out;
}

static qcl_value value_string(const char *s)
{
    qcl_value out;
    memset(&out, 0, sizeof out);
    out.kind = V_STRING;
    out.s = s;
    return out;
}

static int is_number(const qcl_value *v)
{
    return v->kind == V_INT || v->kind == V_REAL;
}

static qs_real as_real(const qcl_value *v)
{
    return v->kind == V_INT ? (qs_real)v->i : v->r;
}

static int truthy(const qcl_value *v)
{
    switch (v->kind) {
    case V_BOOLEAN:
    case V_INT:      return v->i != 0;
    case V_REAL:     return v->r != QS_C(0.0);
    default:         return 0;
    }
}

/* -- symbols --------------------------------------------------------------- */

static int symbols_grow(interp *in)
{
    const unsigned cap = in->cap_symbols == 0u ? 32u : in->cap_symbols * 2u;
    symbol *grown = qsim_plat_alloc(cap * sizeof *grown, QSIM_MEM_FAST);

    if (grown == NULL) {
        return 0;
    }
    if (in->symbols != NULL) {
        memcpy(grown, in->symbols, in->n_symbols * sizeof *grown);
        qsim_plat_free(in->symbols);
    }
    in->symbols = grown;
    in->cap_symbols = cap;
    return 1;
}

static symbol *symbol_find(interp *in, const char *name)
{
    /* Backwards, so an inner declaration shadows an outer one. */
    for (unsigned i = in->n_symbols; i-- > 0u;) {
        if (strcmp(in->symbols[i].name, name) == 0) {
            return &in->symbols[i];
        }
    }
    return NULL;
}

static symbol *symbol_define(interp *in, const char *name, qcl_value value,
                             int is_const)
{
    if (in->n_symbols == in->cap_symbols && !symbols_grow(in)) {
        return NULL;
    }
    symbol *s = &in->symbols[in->n_symbols++];
    s->name = name;
    s->value = value;
    s->scope = in->scope;
    s->is_const = is_const;
    return s;
}

/* -- the qubit allocator --------------------------------------------------- */

/*
 * The lowest free indices, contiguously where possible. Nothing in the
 * simulator cares whether a register's qubits are adjacent - a register is a
 * list - but keeping allocations low and packed means a program that uses four
 * qubits needs a four-qubit state vector rather than a sixteen-qubit one.
 */
static int qubits_allocate(interp *in, unsigned n, uint32_t **out)
{
    if (n == 0u) {
        *out = NULL;
        return 1;
    }

    uint32_t *list = qsim_plat_alloc(n * sizeof *list, QSIM_MEM_FAST);
    if (list == NULL) {
        return 0;
    }

    unsigned found = 0u;
    for (unsigned q = 0; q < in->n_qubits && found < n; ++q) {
        if ((in->used & (UINT64_C(1) << q)) == 0u) {
            list[found++] = q;
        }
    }
    if (found < n) {
        qsim_plat_free(list);
        return 0;
    }

    unsigned live = 0u;
    for (unsigned i = 0; i < n; ++i) {
        in->used |= UINT64_C(1) << list[i];
    }
    for (unsigned q = 0; q < in->n_qubits; ++q) {
        if ((in->used & (UINT64_C(1) << q)) != 0u) {
            live++;
        }
    }
    if (live > in->live_peak) {
        in->live_peak = live;
    }

    *out = list;
    return 1;
}

static void qubits_release(interp *in, const qcl_qureg *q)
{
    for (unsigned i = 0; i < q->n; ++i) {
        in->used &= ~(UINT64_C(1) << q->qubits[i]);
    }
    qsim_plat_free(q->qubits);
}

static void scope_enter(interp *in)
{
    in->scope++;
}

static int emit_raw(interp *in, const qs_real m[8], unsigned target,
                    uint64_t mask);

/*
 * Undo what a scratch register had done to it, and only that.
 *
 * Everything emitted since the register was declared is in the log. The
 * operations whose *target* was a scratch qubit are the computation; the ones
 * that targeted something else are the result being copied out, controlled by
 * the scratch. Replaying the first group backwards, inverted, returns the
 * scratch to the state it was found in and leaves the second group standing -
 * which is compute, copy, uncompute, written once here instead of by hand in
 * every routine that needs a temporary.
 *
 * The caveat is the one the idiom always has, and it is why quconst exists: an
 * operation is only undone correctly if the qubits that controlled it still
 * hold what they held. A routine that computes into scratch from an input and
 * then changes that input has broken its own uncomputation, and the quconst
 * check is what catches the common way of doing that by accident.
 */
static void scratch_uncompute(interp *in, size_t from, const qcl_qureg *s)
{
    uint64_t smask = 0u;
    for (unsigned i = 0; i < s->n; ++i) {
        smask |= UINT64_C(1) << s->qubits[i];
    }

    /* Newest first. The inverses are not themselves logged: they cancel the
     * operations they undo, and recording both would leave an enclosing scratch
     * to undo a pair that already sums to nothing. */
    const int saved_logging = in->logging;
    in->logging = 0;

    for (size_t i = in->log.n; i-- > from;) {
        if (((smask >> in->log.ops[i].target) & 1u) == 0u) {
            continue;
        }
        qs_real inverse[8];
        dagger(in->log.ops[i].m, inverse);
        (void)emit_raw(in, inverse, in->log.ops[i].target, in->log.ops[i].mask);
    }
    in->logging = saved_logging;

    /* Keep what wrote elsewhere, drop what has just been undone, so that an
     * enclosing scratch sees exactly the operations that still stand. */
    size_t write = from;
    for (size_t i = from; i < in->log.n; ++i) {
        if (((smask >> in->log.ops[i].target) & 1u) == 0u) {
            in->log.ops[write++] = in->log.ops[i];
        }
    }
    in->log.n = write;
}

static void scope_leave(interp *in)
{
    while (in->n_symbols > 0u && in->symbols[in->n_symbols - 1u].scope >= in->scope) {
        symbol *s = &in->symbols[in->n_symbols - 1u];

        if (s->is_scratch && in->state != NULL) {
            scratch_uncompute(in, s->log_mark, &s->value.q);
            if (in->logging > 0) {
                in->logging--;
            }
            if (in->logging == 0) {
                in->log.n = 0u;
            }
        }
        if (s->value.kind == V_QUREG && s->value.q.owned) {
            qubits_release(in, &s->value.q);
        }
        in->n_symbols--;
    }
    in->scope--;
}

/* -- gate emission --------------------------------------------------------- */

/*
 * The one place a gate reaches the simulator - or does not. While an inverse is
 * being collected the operation is recorded and not applied; while a scratch
 * register is live it is both. Nothing above this level knows which.
 */
static int emit_raw(interp *in, const qs_real m[8], unsigned target, uint64_t mask)
{
    if (in->capture != NULL) {
        return trace_push(in->capture, m, target, mask);
    }
    if (in->logging && !trace_push(&in->log, m, target, mask)) {
        return 0;
    }
    qsim_apply_masked_1q(in->state, mask, target, m);
    return 1;
}

/*
 * The ambient control mask is OR'd in here, which is the whole of "invoke this
 * routine under a quantum condition": the body does not know it is controlled,
 * and neither does any gate in it.
 */
static int emit(interp *in, const qs_real m[8], unsigned target, uint64_t mask)
{
    return emit_raw(in, m, target, mask | in->controls);
}

static void mat_set(qs_real m[8], qs_real a_re, qs_real a_im, qs_real b_re,
                    qs_real b_im, qs_real c_re, qs_real c_im, qs_real d_re,
                    qs_real d_im)
{
    m[0] = a_re; m[1] = a_im;
    m[2] = b_re; m[3] = b_im;
    m[4] = c_re; m[5] = c_im;
    m[6] = d_re; m[7] = d_im;
}

typedef enum {
    G_H, G_NOT, G_Y, G_Z, G_S, G_SDG, G_T, G_TDG,
    G_RX, G_RY, G_RZ, G_PHASE,
    G_CNOT, G_CPHASE, G_SWAP, G_TOFFOLI,
    G_V /* a phase on the all-ones state of a register */
} builtin_gate;

static void gate_matrix(builtin_gate g, qs_real theta, qs_real m[8])
{
    const qs_real z = QS_C(0.0), one = QS_C(1.0);
    const qs_real h = QS_SQRT1_2;

    switch (g) {
    case G_H:   mat_set(m, h, z, h, z, h, z, -h, z); return;
    case G_NOT:
    case G_CNOT:
    case G_TOFFOLI: mat_set(m, z, z, one, z, one, z, z, z); return;
    case G_Y:   mat_set(m, z, z, z, -one, z, one, z, z); return;
    case G_Z:   mat_set(m, one, z, z, z, z, z, -one, z); return;
    case G_S:   mat_set(m, one, z, z, z, z, z, z, one); return;
    case G_SDG: mat_set(m, one, z, z, z, z, z, z, -one); return;
    case G_T:   mat_set(m, one, z, z, z, z, z, h, h); return;
    case G_TDG: mat_set(m, one, z, z, z, z, z, h, -h); return;
    case G_RX: {
        const qs_real c = QS_COS(theta * QS_C(0.5));
        const qs_real s = QS_SIN(theta * QS_C(0.5));
        mat_set(m, c, z, z, -s, z, -s, c, z);
        return;
    }
    case G_RY: {
        const qs_real c = QS_COS(theta * QS_C(0.5));
        const qs_real s = QS_SIN(theta * QS_C(0.5));
        mat_set(m, c, z, -s, z, s, z, c, z);
        return;
    }
    case G_RZ: {
        const qs_real c = QS_COS(theta * QS_C(0.5));
        const qs_real s = QS_SIN(theta * QS_C(0.5));
        mat_set(m, c, -s, z, z, z, z, c, s);
        return;
    }
    case G_PHASE:
    case G_CPHASE:
    case G_V:
        mat_set(m, one, z, z, z, z, z, QS_COS(theta), QS_SIN(theta));
        return;
    case G_SWAP:
        mat_set(m, z, z, one, z, one, z, z, z); /* built from CNOTs below */
        return;
    }
}

/* -- expression evaluation ------------------------------------------------- */

static flow eval_expr(interp *in, const qcl_node *n, qcl_value *out);
static flow exec_statement(interp *in, const qcl_node *n);

static flow eval_index(interp *in, const qcl_node *n, qcl_value *out)
{
    qcl_value base;
    if (eval_expr(in, n->a, &base) == FLOW_ERROR) {
        return FLOW_ERROR;
    }
    if (base.kind != V_QUREG) {
        return fail_at(in, n, "only a quantum register can be indexed");
    }

    qcl_value from, to;
    if (eval_expr(in, n->b, &from) == FLOW_ERROR) {
        return FLOW_ERROR;
    }
    to = from;
    if (n->c != NULL && eval_expr(in, n->c, &to) == FLOW_ERROR) {
        return FLOW_ERROR;
    }
    if (from.kind != V_INT || to.kind != V_INT) {
        return fail_at(in, n, "a register index must be an integer");
    }

    /* `q[a::n]` and `q[a\\n]` say how many rather than where it ends. */
    if (n->subkind == T_RANGE_LEN) {
        if (to.i < 1) {
            return fail_at(in, n, "a subregister of %lld qubits is empty",
                           (long long)to.i);
        }
        to.i = from.i + to.i - 1;
    }

    if (from.i < 0 || to.i < from.i || (unsigned)to.i >= base.q.n) {
        return fail_at(in, n,
                       "index %lld..%lld is outside a register of %u qubits",
                       (long long)from.i, (long long)to.i, base.q.n);
    }

    const unsigned count = (unsigned)(to.i - from.i) + 1u;
    uint32_t *list = qsim_plat_alloc(count * sizeof *list, QSIM_MEM_FAST);
    if (list == NULL) {
        return fail_at(in, n, "out of memory");
    }
    for (unsigned i = 0; i < count; ++i) {
        list[i] = base.q.qubits[from.i + (int64_t)i];
    }

    memset(out, 0, sizeof *out);
    out->kind = V_QUREG;
    out->q.qubits = list;
    out->q.n = count;
    out->q.owned = 0; /* a slice names someone else's qubits */
    return FLOW_NORMAL;
}

/*
 * A slice or a concatenation produces a list nobody owns, and it is a temporary:
 * whoever evaluated it frees the list without touching the qubits. Only a
 * declaration's own register is `owned`, and only scope_leave frees those.
 */
static void value_dispose(qcl_value *v)
{
    if (v->kind == V_QUREG && !v->q.owned) {
        qsim_plat_free(v->q.qubits);
        v->q.qubits = NULL;
        v->q.n = 0u;
    }
}

static flow eval_binary(interp *in, const qcl_node *n, qcl_value *out)
{
    qcl_value a, b;

    if (eval_expr(in, n->a, &a) == FLOW_ERROR) {
        return FLOW_ERROR;
    }

    /* `and` and `or` short-circuit, which is worth having for `if (n > 0 and
     * v[n] == 1)` to be writable at all. */
    if (n->subkind == T_COMMA) {
        value_dispose(&a);
        return fail_at(in, n, "complex values are not supported: the kernel has "
                              "no complex arithmetic to back them");
    }

    /* xor is a boolean operator like and and or, and unlike them it cannot
     * short-circuit - both sides are always needed. Evaluating it here rather
     * than with the arithmetic is what lets it take booleans, which is what
     * Oemer's modular adder passes it. */
    if (n->subkind == T_KW_XOR) {
        qcl_value rhs;
        const int left = truthy(&a);
        value_dispose(&a);
        if (eval_expr(in, n->b, &rhs) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        *out = value_bool(left != truthy(&rhs));
        value_dispose(&rhs);
        return FLOW_NORMAL;
    }

    if (n->subkind == T_KW_AND || n->subkind == T_KW_OR) {
        const int left = truthy(&a);
        value_dispose(&a);
        if ((n->subkind == T_KW_AND && !left) || (n->subkind == T_KW_OR && left)) {
            *out = value_bool(left);
            return FLOW_NORMAL;
        }
        if (eval_expr(in, n->b, &b) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        *out = value_bool(truthy(&b));
        value_dispose(&b);
        return FLOW_NORMAL;
    }

    if (eval_expr(in, n->b, &b) == FLOW_ERROR) {
        value_dispose(&a);
        return FLOW_ERROR;
    }

    /* Concatenation is the one operator whose operands are registers. */
    if (n->subkind == T_AMP) {
        if (a.kind != V_QUREG || b.kind != V_QUREG) {
            value_dispose(&a);
            value_dispose(&b);
            return fail_at(in, n, "'&' joins two quantum registers");
        }
        const unsigned total = a.q.n + b.q.n;
        uint32_t *list = qsim_plat_alloc(total * sizeof *list, QSIM_MEM_FAST);
        if (list == NULL) {
            value_dispose(&a);
            value_dispose(&b);
            return fail_at(in, n, "out of memory");
        }
        memcpy(list, a.q.qubits, a.q.n * sizeof *list);
        memcpy(list + a.q.n, b.q.qubits, b.q.n * sizeof *list);

        memset(out, 0, sizeof *out);
        out->kind = V_QUREG;
        out->q.qubits = list;
        out->q.n = total;
        out->q.owned = 0;

        value_dispose(&a);
        value_dispose(&b);
        return FLOW_NORMAL;
    }

    if (a.kind == V_STRING || b.kind == V_STRING) {
        if (n->subkind == T_EQ || n->subkind == T_NE) {
            const int same = a.kind == b.kind && strcmp(a.s, b.s) == 0;
            *out = value_bool(n->subkind == T_EQ ? same : !same);
            return FLOW_NORMAL;
        }
        return fail_at(in, n, "strings support only == and !=");
    }

    if (!is_number(&a) || !is_number(&b)) {
        if (n->subkind == T_EQ || n->subkind == T_NE) {
            const int same = a.kind == b.kind && a.i == b.i;
            *out = value_bool(n->subkind == T_EQ ? same : !same);
            return FLOW_NORMAL;
        }
        value_dispose(&a);
        value_dispose(&b);
        return fail_at(in, n, "this operator needs numbers");
    }

    const int both_int = a.kind == V_INT && b.kind == V_INT;
    const qs_real x = as_real(&a), y = as_real(&b);

    switch (n->subkind) {
    case T_PLUS:
        *out = both_int ? value_int(a.i + b.i) : value_real(x + y);
        return FLOW_NORMAL;
    case T_MINUS:
        *out = both_int ? value_int(a.i - b.i) : value_real(x - y);
        return FLOW_NORMAL;
    case T_STAR:
        *out = both_int ? value_int(a.i * b.i) : value_real(x * y);
        return FLOW_NORMAL;
    case T_SLASH:
        if (both_int) {
            if (b.i == 0) {
                return fail_at(in, n, "division by zero");
            }
            *out = value_int(a.i / b.i);
        } else {
            if (y == QS_C(0.0)) {
                return fail_at(in, n, "division by zero");
            }
            *out = value_real(x / y);
        }
        return FLOW_NORMAL;
    case T_KW_MOD:
    case T_PERCENT:
        if (!both_int) {
            return fail_at(in, n, "'mod' needs two integers");
        }
        if (b.i == 0) {
            return fail_at(in, n, "division by zero");
        }
        *out = value_int(a.i % b.i);
        return FLOW_NORMAL;
    case T_CARET:
        /*
         * An integer raised to a non-negative integer stays an integer, which
         * QCL relies on constantly: `a/2^i mod 2` walks the bits of a number,
         * and a real 2^i turns that into real division and then a mod on a
         * real. A real base or a negative exponent gives a real, as it must.
         */
        if (both_int && b.i >= 0) {
            int64_t acc = 1;
            int64_t base = a.i;
            int64_t e = b.i;
            int overflow = 0;

            while (e > 0 && !overflow) {
                if ((e & 1) != 0) {
                    if (base != 0 && (acc > INT64_MAX / (base < 0 ? -base : base)
                                      || acc < INT64_MIN / (base < 0 ? -base : base))) {
                        overflow = 1;
                    } else {
                        acc *= base;
                    }
                }
                e >>= 1;
                if (e > 0 && base != 0
                    && (base > INT64_MAX / (base < 0 ? -base : base)
                        || base < INT64_MIN / (base < 0 ? -base : base))) {
                    overflow = 1;
                } else if (e > 0) {
                    base *= base;
                }
            }
            if (!overflow) {
                *out = value_int(acc);
                return FLOW_NORMAL;
            }
        }
        *out = value_real(QS_POW(x, y));
        return FLOW_NORMAL;
    case T_EQ: *out = value_bool(x == y); return FLOW_NORMAL;
    case T_NE: *out = value_bool(x != y); return FLOW_NORMAL;
    case T_LT: *out = value_bool(x < y);  return FLOW_NORMAL;
    case T_LE: *out = value_bool(x <= y); return FLOW_NORMAL;
    case T_GT: *out = value_bool(x > y);  return FLOW_NORMAL;
    case T_GE: *out = value_bool(x >= y); return FLOW_NORMAL;
    default:
        return fail_at(in, n, "unknown operator");
    }
}

/* -- builtin functions and gates ------------------------------------------- */

static const struct {
    const char *name;
    uint8_t gate;
    uint8_t n_params; /* leading classical parameters */
    uint8_t n_regs;
} GATES[] = {
    {"H", G_H, 0u, 1u},         {"Not", G_NOT, 0u, 1u},
    {"NOT", G_NOT, 0u, 1u},     {"X", G_NOT, 0u, 1u},
    {"Y", G_Y, 0u, 1u},         {"Z", G_Z, 0u, 1u},
    {"S", G_S, 0u, 1u},         {"Sdg", G_SDG, 0u, 1u},
    {"T", G_T, 0u, 1u},         {"Tdg", G_TDG, 0u, 1u},
    {"Rx", G_RX, 1u, 1u},       {"RotX", G_RX, 1u, 1u},
    {"Ry", G_RY, 1u, 1u},       {"RotY", G_RY, 1u, 1u},
    {"Rz", G_RZ, 1u, 1u},       {"RotZ", G_RZ, 1u, 1u},
    {"Swap", G_SWAP, 0u, 2u},   {"Toffoli", G_TOFFOLI, 0u, 3u},

    /*
     * The two whose signatures come from Oemer's default.qcl rather than from
     * anywhere else, and which this interpreter had wrong until his library was
     * run through it:
     *
     *   CNot(target, control) controls on *every* qubit of the control
     *     register at once - `CNot(f,x)` in grover.qcl means "flip f if x is
     *     all ones" - and not elementwise as the OpenQASM broadcast does.
     *   V(phi, q) puts a phase on the all-ones state of q, which is the only
     *     phase gate QCL needs as a builtin: default.qcl defines Phase and
     *     CPhase on top of it, using `cond` to read the enable register.
     */
    {"CNot", G_CNOT, 0u, 2u},   {"CNOT", G_CNOT, 0u, 2u},
    {"V", G_V, 1u, 1u},         {"CPhase", G_CPHASE, 1u, 1u},
    {"Phase", G_PHASE, 1u, 0u}
};

#define N_GATES (sizeof GATES / sizeof GATES[0])

/*
 * Classical builtins. Each carries an identifier rather than being found by its
 * position in the table: a switch over indices is a bug waiting for the next
 * function to be inserted in the middle, which is exactly what happened.
 */
typedef enum {
    FN_SIN, FN_COS, FN_TAN, FN_EXP, FN_LOG, FN_SQRT, FN_ABS,
    FN_FLOOR, FN_CEIL, FN_MAX, FN_MIN, FN_POW,
    FN_INT, FN_REAL, FN_BOOLEAN, FN_BIT, FN_RANDOM, FN_GCD
} builtin_fn;

static const struct {
    const char *name;
    uint8_t arity;
    uint8_t id;
} FUNCTIONS[] = {
    {"sin", 1u, FN_SIN},   {"cos", 1u, FN_COS},   {"tan", 1u, FN_TAN},
    {"exp", 1u, FN_EXP},
    /* QCL's log takes a base: log(n, 2) is how every file in the reference
     * library sizes a register. One argument is the natural logarithm. */
    {"log", 2u, FN_LOG},
    {"sqrt", 1u, FN_SQRT}, {"abs", 1u, FN_ABS},   {"floor", 1u, FN_FLOOR},
    {"ceil", 1u, FN_CEIL}, {"max", 2u, FN_MAX},   {"min", 2u, FN_MIN},
    {"pow", 2u, FN_POW},
    /* Conversions, which QCL writes as the type applied to a value. */
    {"int", 1u, FN_INT},   {"real", 1u, FN_REAL}, {"boolean", 1u, FN_BOOLEAN},
    {"bit", 2u, FN_BIT},   {"random", 0u, FN_RANDOM},
    /* gcd turns a period into a factor, which is the classical half of Shor
     * and the reason the quantum half is worth running. */
    {"gcd", 2u, FN_GCD}
};

#define N_FUNCTIONS (sizeof FUNCTIONS / sizeof FUNCTIONS[0])

static int64_t as_int(const qcl_value *v)
{
    return v->kind == V_INT ? v->i : (int64_t)v->r;
}

static flow call_builtin_function(interp *in, const qcl_node *n, unsigned which,
                                  const qcl_value *args, unsigned n_args,
                                  qcl_value *out)
{
    const builtin_fn id = (builtin_fn)FUNCTIONS[which].id;

    /* log is the one that takes either one argument or two. */
    if (n_args != FUNCTIONS[which].arity && !(id == FN_LOG && n_args == 1u)) {
        return fail_at(in, n, "%s takes %u argument(s), %u given",
                       FUNCTIONS[which].name, FUNCTIONS[which].arity, n_args);
    }

    if (id == FN_RANDOM) {
        if (!in->rng_ready) {
            qsim_rng_seed(&in->rng, UINT64_C(0x9e3779b97f4a7c15),
                          QSIM_RNG_DEFAULT_STREAM);
            in->rng_ready = 1;
        }
        *out = value_real(qsim_rng_next_unit(&in->rng));
        return FLOW_NORMAL;
    }

    /* boolean() takes anything truthy; everything else needs numbers. */
    if (id != FN_BOOLEAN) {
        for (unsigned i = 0; i < n_args; ++i) {
            if (!is_number(&args[i])) {
                return fail_at(in, n, "%s needs numbers", FUNCTIONS[which].name);
            }
        }
    }

    const qs_real x = n_args > 0u ? as_real(&args[0]) : QS_C(0.0);
    const qs_real y = n_args > 1u ? as_real(&args[1]) : QS_C(0.0);

    switch (id) {
    case FN_SIN: *out = value_real(QS_SIN(x)); return FLOW_NORMAL;
    case FN_COS: *out = value_real(QS_COS(x)); return FLOW_NORMAL;
    case FN_TAN: *out = value_real(QS_TAN(x)); return FLOW_NORMAL;
    case FN_EXP: *out = value_real(QS_EXP(x)); return FLOW_NORMAL;
    case FN_LOG:
        if (x <= QS_C(0.0)) {
            return fail_at(in, n, "log of a non-positive value");
        }
        if (n_args == 1u) {
            *out = value_real(QS_LOG(x));
            return FLOW_NORMAL;
        }
        if (y <= QS_C(0.0) || y == QS_C(1.0)) {
            return fail_at(in, n, "log to that base is not defined");
        }
        *out = value_real(QS_LOG(x) / QS_LOG(y));
        return FLOW_NORMAL;
    case FN_SQRT:
        if (x < QS_C(0.0)) {
            return fail_at(in, n, "sqrt of a negative value");
        }
        *out = value_real(QS_SQRT(x));
        return FLOW_NORMAL;
    case FN_ABS:
        *out = args[0].kind == V_INT
                   ? value_int(args[0].i < 0 ? -args[0].i : args[0].i)
                   : value_real(QS_FABS(x));
        return FLOW_NORMAL;
    case FN_FLOOR:
        *out = value_int((int64_t)x
                         - (x < QS_C(0.0) && (qs_real)(int64_t)x != x ? 1 : 0));
        return FLOW_NORMAL;
    case FN_CEIL:
        *out = value_int((int64_t)x
                         + (x > QS_C(0.0) && (qs_real)(int64_t)x != x ? 1 : 0));
        return FLOW_NORMAL;
    case FN_MAX:
        *out = args[0].kind == V_INT && args[1].kind == V_INT
                   ? value_int(args[0].i > args[1].i ? args[0].i : args[1].i)
                   : value_real(x > y ? x : y);
        return FLOW_NORMAL;
    case FN_MIN:
        *out = args[0].kind == V_INT && args[1].kind == V_INT
                   ? value_int(args[0].i < args[1].i ? args[0].i : args[1].i)
                   : value_real(x < y ? x : y);
        return FLOW_NORMAL;
    case FN_POW: *out = value_real(QS_POW(x, y)); return FLOW_NORMAL;
    case FN_INT: *out = value_int(as_int(&args[0])); return FLOW_NORMAL;
    case FN_REAL: *out = value_real(x); return FLOW_NORMAL;
    case FN_BOOLEAN: *out = value_bool(truthy(&args[0])); return FLOW_NORMAL;
    case FN_BIT: {
        const int64_t index = as_int(&args[1]);
        if (index < 0 || index > 62) {
            return fail_at(in, n, "bit index %lld is out of range",
                           (long long)index);
        }
        *out = value_bool(((as_int(&args[0]) >> index) & 1) != 0);
        return FLOW_NORMAL;
    }
    case FN_GCD: {
        int64_t a = as_int(&args[0]), b = as_int(&args[1]);
        if (a < 0) {
            a = -a;
        }
        if (b < 0) {
            b = -b;
        }
        while (b != 0) {
            const int64_t r = a % b;
            a = b;
            b = r;
        }
        *out = value_int(a);
        return FLOW_NORMAL;
    }
    case FN_RANDOM:
        break; /* handled above */
    }
    return fail_at(in, n, "unknown builtin");
}

static flow call_gate(interp *in, const qcl_node *n, unsigned which,
                      const qcl_value *args, unsigned n_args)
{
    const unsigned n_params = GATES[which].n_params;
    const unsigned n_regs = GATES[which].n_regs;

    if (n_args != n_params + n_regs) {
        return fail_at(in, n, "%s takes %u argument(s), %u given",
                       GATES[which].name, n_params + n_regs, n_args);
    }

    qs_real theta = QS_C(0.0);
    if (n_params == 1u) {
        if (!is_number(&args[0])) {
            return fail_at(in, n, "%s takes an angle first", GATES[which].name);
        }
        theta = as_real(&args[0]);
    }

    const qcl_value *regs = args + n_params;
    for (unsigned i = 0; i < n_regs; ++i) {
        if (regs[i].kind != V_QUREG) {
            return fail_at(in, n, "%s takes quantum registers",
                           GATES[which].name);
        }
    }

    qs_real m[8];
    gate_matrix((builtin_gate)GATES[which].gate, theta, m);

    /*
     * A phase on the all-ones state of a register: the last qubit is the
     * target and every other one is a control, which is the same operator
     * whichever qubit is picked. An empty register is a global phase and so
     * unobservable; a Phase with no register at all is one too, unless a
     * quantum condition is in force, in which case the ambient mask makes it
     * a phase on the condition.
     */
    if (GATES[which].gate == G_V || GATES[which].gate == G_CPHASE
        || GATES[which].gate == G_PHASE) {
        uint64_t mask = 0u;
        unsigned target = 0u;
        int have_target = 0;

        if (n_regs == 1u) {
            for (unsigned i = 0; i < regs[0].q.n; ++i) {
                if (!have_target) {
                    target = regs[0].q.qubits[i];
                    have_target = 1;
                } else {
                    mask |= UINT64_C(1) << regs[0].q.qubits[i];
                }
            }
        }
        if (!have_target) {
            /* Nothing to act on: a global phase, which no measurement sees. */
            const uint64_t ambient = in->controls;
            if (ambient == 0u) {
                return FLOW_NORMAL;
            }
            for (unsigned q = 0; q < in->n_qubits; ++q) {
                if ((ambient & (UINT64_C(1) << q)) != 0u) {
                    if (!have_target) {
                        target = q;
                        have_target = 1;
                    } else {
                        mask |= UINT64_C(1) << q;
                    }
                }
            }
            if (!have_target) {
                return FLOW_NORMAL;
            }
            /* The ambient controls are the operand here, so they must not also
             * be added by emit(). */
            return emit_raw(in, m, target, mask)
                       ? FLOW_NORMAL
                       : fail_at(in, n, "out of memory recording an operation");
        }
        return emit(in, m, target, mask)
                   ? FLOW_NORMAL
                   : fail_at(in, n, "out of memory recording an operation");
    }

    /*
     * CNot's second operand is a control register whose qubits all control at
     * once, and the first is a target register every qubit of which is flipped.
     */
    if (GATES[which].gate == G_CNOT) {
        uint64_t mask = 0u;
        for (unsigned i = 0; i < regs[1].q.n; ++i) {
            mask |= UINT64_C(1) << regs[1].q.qubits[i];
        }
        for (unsigned i = 0; i < regs[0].q.n; ++i) {
            const unsigned target = regs[0].q.qubits[i];
            if ((mask & (UINT64_C(1) << target)) != 0u) {
                return fail_at(in, n, "qubit %u is both a target and a control",
                               target);
            }
            if ((in->constant & (UINT64_C(1) << target)) != 0u) {
                return fail_at(in, n, "CNot would change qubit %u, which was "
                                      "passed as quconst",
                               target);
            }
            if (!emit(in, m, target, mask)) {
                return fail_at(in, n, "out of memory recording an operation");
            }
        }
        return FLOW_NORMAL;
    }

    unsigned width = 1u;
    for (unsigned i = 0; i < n_regs; ++i) {
        if (regs[i].q.n > 1u) {
            if (width > 1u && regs[i].q.n != width) {
                return fail_at(in, n,
                               "registers of %u and %u qubits cannot be paired",
                               width, regs[i].q.n);
            }
            width = regs[i].q.n;
        }
    }

    for (unsigned k = 0; k < width; ++k) {
        unsigned q[3];
        for (unsigned i = 0; i < n_regs; ++i) {
            q[i] = regs[i].q.qubits[regs[i].q.n > 1u ? k : 0u];
        }
        for (unsigned i = 0; i < n_regs; ++i) {
            for (unsigned j = 0; j < i; ++j) {
                if (q[i] == q[j]) {
                    return fail_at(in, n,
                                   "%s would act on qubit %u twice at once",
                                   GATES[which].name, q[i]);
                }
            }
        }

        /* A quconst parameter may be a control and never a target: that is
         * what the qualifier promises the caller, and the promise is worth
         * nothing unless something checks it. */
        if ((in->constant & (UINT64_C(1) << q[0])) != 0u) {
            return fail_at(in, n, "%s would change qubit %u, which was passed "
                                  "as quconst",
                           GATES[which].name, q[0]);
        }

        int ok = 1;
        switch ((builtin_gate)GATES[which].gate) {
        case G_TOFFOLI:
            ok = emit(in, m, q[0], (UINT64_C(1) << q[1]) | (UINT64_C(1) << q[2]));
            break;
        case G_SWAP:
            /* Three CNOTs: the shape every operation here has is one target and
             * a mask, and a swap is the one gate that does not fit it. */
            if ((in->constant & (UINT64_C(1) << q[1])) != 0u) {
                return fail_at(in, n, "Swap would change qubit %u, which was "
                                      "passed as quconst",
                               q[1]);
            }
            ok = emit(in, m, q[0], UINT64_C(1) << q[1])
                 && emit(in, m, q[1], UINT64_C(1) << q[0])
                 && emit(in, m, q[0], UINT64_C(1) << q[1]);
            break;
        default:
            ok = emit(in, m, q[0], 0u);
            break;
        }
        if (!ok) {
            return fail_at(in, n, "out of memory recording an operation");
        }
    }
    return FLOW_NORMAL;
}

/* -- user routines --------------------------------------------------------- */

static const qcl_node *find_routine(const interp *in, const char *name)
{
    for (const qcl_node *r = in->prog->routines; r != NULL; r = r->next) {
        if (strcmp(r->text, name) == 0) {
            return r;
        }
    }
    return NULL;
}

static flow call_routine(interp *in, const qcl_node *site, const qcl_node *routine,
                         const qcl_value *args, unsigned n_args, qcl_value *out)
{
    unsigned n_params = 0u;
    for (const qcl_node *param = routine->list; param != NULL; param = param->next) {
        n_params++;
    }
    if (n_args != n_params) {
        return fail_at(in, site, "%s takes %u argument(s), %u given",
                       routine->text, n_params, n_args);
    }
    if (in->depth >= QCL_MAX_DEPTH) {
        return fail_at(in, site, "recursion deeper than %d calls", QCL_MAX_DEPTH);
    }

    /*
     * A call sees its arguments and nothing else. The scope is entered at a
     * depth above every caller's, so a routine cannot reach a variable it was
     * not handed - which is what makes a routine's body checkable by reading it.
     */
    const unsigned saved_scope = in->scope;
    const unsigned saved_symbols = in->n_symbols;
    const uint64_t saved_constant = in->constant;
    const int saved_kind = in->routine_kind;
    in->scope++;
    in->routine_kind = routine->subkind;

    /*
     * A routine answers for its own promises and not its caller's: the mask is
     * replaced by whatever *this* call declared quconst, rather than added to
     * what was already there. Accumulating it looks stricter and is wrong -
     * Oemer's modarith.qcl passes a register a caller holds as quconst into a
     * routine that declares it plain and legitimately flips it, and an
     * inherited mask refuses that.
     *
     * What is missing is the other half of the check, which QCL does at the
     * call site: passing a quconst argument to a non-const parameter should be
     * refused there. That needs argument types the interpreter does not carry
     * yet, so for now each routine is checked against what it itself declared.
     */
    in->constant = 0u;

    unsigned i = 0u;
    for (const qcl_node *param = routine->list; param != NULL; param = param->next) {
        qcl_value bound = args[i++];

        /* An integer handed to a real parameter widens on the way in, so that
         * `half(7)` computes 3.5 and not 3. Nothing else converts: a register
         * where a number is expected is a mistake, not a coercion. */
        if ((qcl_type)param->subkind == TY_REAL && bound.kind == V_INT) {
            bound = value_real((qs_real)bound.i);
        }

        if (bound.kind == V_QUREG) {
            /* Parameters alias the caller's qubits; only the caller frees. */
            uint32_t *copy = qsim_plat_alloc(
                (bound.q.n == 0u ? 1u : bound.q.n) * sizeof *copy, QSIM_MEM_FAST);
            if (copy == NULL) {
                in->n_symbols = saved_symbols;
                in->scope = saved_scope;
                return fail_at(in, site, "out of memory");
            }
            memcpy(copy, bound.q.qubits, bound.q.n * sizeof *copy);
            bound.q.qubits = copy;
            bound.q.owned = 0;
        }
        /* quconst qubits are readable and controllable, never writable. */
        if ((qcl_type)param->subkind == TY_QUCONST && bound.kind == V_QUREG) {
            for (unsigned k = 0; k < bound.q.n; ++k) {
                in->constant |= UINT64_C(1) << bound.q.qubits[k];
            }
        }

        if (symbol_define(in, param->text, bound, 0) == NULL) {
            in->n_symbols = saved_symbols;
            in->scope = saved_scope;
            in->constant = saved_constant;
            in->routine_kind = saved_kind;
            return fail_at(in, site, "out of memory");
        }
    }

    in->depth++;
    in->return_value = value_int(0);
    const flow f = exec_statement(in, routine->a);
    in->depth--;

    /* Free the parameter aliases, then restore the caller's frame. */
    for (unsigned k = saved_symbols; k < in->n_symbols; ++k) {
        qcl_value *v = &in->symbols[k].value;
        if (v->kind == V_QUREG && !v->q.owned) {
            qsim_plat_free(v->q.qubits);
        } else if (v->kind == V_QUREG) {
            qubits_release(in, &v->q);
        }
    }
    in->n_symbols = saved_symbols;
    in->scope = saved_scope;
    in->constant = saved_constant;
    in->routine_kind = saved_kind;

    if (f == FLOW_ERROR) {
        return FLOW_ERROR;
    }
    if (out != NULL) {
        *out = in->return_value;
    }
    return FLOW_NORMAL;
}

static flow eval_call(interp *in, const qcl_node *n, qcl_value *out, int as_stmt)
{
    qcl_value args[8];
    unsigned n_args = 0u;

    for (const qcl_node *arg = n->list; arg != NULL; arg = arg->next) {
        if (n_args >= 8u) {
            return fail_at(in, n, "a call takes at most 8 arguments");
        }
        if (eval_expr(in, arg, &args[n_args]) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        n_args++;
    }

    flow result = FLOW_NORMAL;
    const qcl_node *routine = find_routine(in, n->text);

    if (routine != NULL) {
        result = call_routine(in, n, routine, args, n_args, out);
    } else {
        unsigned which = N_GATES;
        for (unsigned i = 0; i < N_GATES; ++i) {
            if (strcmp(GATES[i].name, n->text) == 0) {
                which = i;
                break;
            }
        }
        if (which < N_GATES) {
            if (in->state == NULL) {
                result = fail_at(in, n, "%s needs a quantum register, and this "
                                        "program was run without one",
                                 n->text);
            } else {
                result = call_gate(in, n, which, args, n_args);
                if (out != NULL) {
                    *out = value_int(0);
                }
            }
        } else {
            unsigned fn = N_FUNCTIONS;
            for (unsigned i = 0; i < N_FUNCTIONS; ++i) {
                if (strcmp(FUNCTIONS[i].name, n->text) == 0) {
                    fn = i;
                    break;
                }
            }
            if (fn < N_FUNCTIONS) {
                qcl_value v = value_int(0);
                result = call_builtin_function(in, n, fn, args, n_args, &v);
                if (out != NULL) {
                    *out = v;
                }
            } else {
                result = fail_at(in, n, "unknown routine '%s'", n->text);
            }
        }
    }

    for (unsigned i = 0; i < n_args; ++i) {
        value_dispose(&args[i]);
    }
    (void)as_stmt;
    return result;
}

static flow eval_expr(interp *in, const qcl_node *n, qcl_value *out)
{
    memset(out, 0, sizeof *out);

    switch ((qcl_node_kind)n->kind) {
    case N_INT:    *out = value_int(n->ival);  return FLOW_NORMAL;
    case N_REAL:   *out = value_real(n->rval); return FLOW_NORMAL;
    case N_BOOL:   *out = value_bool((int)n->ival); return FLOW_NORMAL;
    case N_STRING: *out = value_string(n->text); return FLOW_NORMAL;

    case N_IDENT: {
        if (strcmp(n->text, "pi") == 0) {
            *out = value_real(QS_PI);
            return FLOW_NORMAL;
        }

        /*
         * `cond` names the qubits the routine is currently being conditioned
         * on - QCL's implicit enable register, which is how one definition of
         * Not serves as both NOT and CNOT. Here it is the ambient control mask
         * read back as a register, which is the same thing said in this
         * interpreter's terms.
         */
        if (strcmp(n->text, "cond") == 0) {
            unsigned count = 0u;
            for (unsigned q = 0; q < in->n_qubits; ++q) {
                if ((in->controls & (UINT64_C(1) << q)) != 0u) {
                    count++;
                }
            }
            memset(out, 0, sizeof *out);
            out->kind = V_QUREG;
            out->q.n = count;
            out->q.owned = 0;
            if (count > 0u) {
                out->q.qubits = qsim_plat_alloc(count * sizeof *out->q.qubits,
                                                QSIM_MEM_FAST);
                if (out->q.qubits == NULL) {
                    return fail_at(in, n, "out of memory");
                }
                unsigned k = 0u;
                for (unsigned q = 0; q < in->n_qubits; ++q) {
                    if ((in->controls & (UINT64_C(1) << q)) != 0u) {
                        out->q.qubits[k++] = q;
                    }
                }
            }
            return FLOW_NORMAL;
        }
        const symbol *s = symbol_find(in, n->text);
        if (s == NULL) {
            return fail_at(in, n, "'%s' is not defined", n->text);
        }
        *out = s->value;
        if (out->kind == V_QUREG) {
            /* Hand out an alias, never the owner's list. */
            uint32_t *copy = qsim_plat_alloc(
                (out->q.n == 0u ? 1u : out->q.n) * sizeof *copy, QSIM_MEM_FAST);
            if (copy == NULL) {
                return fail_at(in, n, "out of memory");
            }
            memcpy(copy, out->q.qubits, out->q.n * sizeof *copy);
            out->q.qubits = copy;
            out->q.owned = 0;
        }
        return FLOW_NORMAL;
    }

    case N_UNARY: {
        qcl_value v;
        if (eval_expr(in, n->a, &v) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        if (n->subkind == T_KW_NOT) {
            *out = value_bool(!truthy(&v));
            value_dispose(&v);
            return FLOW_NORMAL;
        }
        if (n->subkind == T_HASH) {
            if (v.kind != V_QUREG) {
                value_dispose(&v);
                return fail_at(in, n, "'#' is the length of a quantum register");
            }
            *out = value_int((int64_t)v.q.n);
            value_dispose(&v);
            return FLOW_NORMAL;
        }
        if (!is_number(&v)) {
            value_dispose(&v);
            return fail_at(in, n, "'-' needs a number");
        }
        *out = v.kind == V_INT ? value_int(-v.i) : value_real(-v.r);
        return FLOW_NORMAL;
    }

    case N_BINARY: return eval_binary(in, n, out);
    case N_INDEX:  return eval_index(in, n, out);
    case N_CALL:   return eval_call(in, n, out, 0);

    default:
        return fail_at(in, n, "this is not a value");
    }
}

/* -- statements ------------------------------------------------------------ */

/* Formats a value for print. The cast to double is for printf's varargs, which
 * promote by definition; nothing here computes in double. */
static void format_value(const qcl_value *v, char *buf, size_t n)
{
    switch (v->kind) {
    case V_INT:
        (void)snprintf(buf, n, "%lld", (long long)v->i);
        return;
    case V_REAL:
        (void)snprintf(buf, n, "%.6g", (double)v->r); /* qsim-lint: allow-double */
        return;
    case V_BOOLEAN:
        (void)snprintf(buf, n, "%s", v->i != 0 ? "true" : "false");
        return;
    case V_STRING:
        (void)snprintf(buf, n, "%s", v->s);
        return;
    case V_QUREG: {
        size_t off = (size_t)snprintf(buf, n, "qureg[%u]:", v->q.n);
        for (unsigned i = 0; i < v->q.n && off + 8u < n; ++i) {
            off += (size_t)snprintf(buf + off, n - off, " %u", v->q.qubits[i]);
        }
        return;
    }
    default:
        (void)snprintf(buf, n, "<none>");
        return;
    }
}

static flow exec_declaration(interp *in, const qcl_node *n)
{
    const qcl_type type = (qcl_type)n->subkind;
    qcl_value value;
    memset(&value, 0, sizeof value);

    if (symbol_find(in, n->text) != NULL) {
        const symbol *s = symbol_find(in, n->text);
        if (s->scope == in->scope) {
            return fail_at(in, n, "'%s' is already declared in this scope",
                           n->text);
        }
    }

    const int quantum = type == TY_QUREG || type == TY_QUVOID
                        || type == TY_QUCONST || type == TY_QUSCRATCH;

    if (quantum) {
        if (in->state == NULL) {
            return fail_at(in, n, "this program was run without a register");
        }
        if (n->a != NULL) {
            qcl_value size;
            if (eval_expr(in, n->a, &size) == FLOW_ERROR) {
                return FLOW_ERROR;
            }
            if (size.kind != V_INT || size.i <= 0) {
                return fail_at(in, n, "a register size must be a positive "
                                      "integer");
            }
            value.kind = V_QUREG;
            value.q.n = (unsigned)size.i;
            value.q.owned = 1;
            if (!qubits_allocate(in, value.q.n, &value.q.qubits)) {
                return fail_at(in, n,
                               "no room for %u more qubits: the register holds "
                               "%u and they are in use",
                               value.q.n, in->n_qubits);
            }
        } else {
            if (eval_expr(in, n->b, &value) == FLOW_ERROR) {
                return FLOW_ERROR;
            }
            if (value.kind != V_QUREG) {
                return fail_at(in, n, "'%s' is declared as a register but given "
                                      "something else",
                               n->text);
            }
            value.q.owned = 0; /* an alias */

            /*
             * Aliasing a quconst register as a plain qureg drops the promise,
             * deliberately: modarith.qcl writes `qureg s=sel;` with the comment
             * "redeclare sel as qureg" and then flips s. In QCL the promise
             * belongs to the binding rather than to the qubits, and it is
             * checked where an argument is passed - which this interpreter does
             * not do yet, so what it enforces is the weaker and still useful
             * "nothing is written through a quconst name".
             */
            if (type == TY_QUREG) {
                for (unsigned i = 0; i < value.q.n; ++i) {
                    in->constant &= ~(UINT64_C(1) << value.q.qubits[i]);
                }
            }
        }
    } else if (n->b != NULL) {
        if (eval_expr(in, n->b, &value) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        if (type == TY_REAL && value.kind == V_INT) {
            value = value_real((qs_real)value.i);
        }
        if (type == TY_COMPLEX) {
            return fail_at(in, n, "complex values are not supported: the kernel "
                                  "has no complex arithmetic to back them");
        }
    } else {
        switch (type) {
        case TY_INT:     value = value_int(0); break;
        case TY_REAL:    value = value_real(QS_C(0.0)); break;
        case TY_BOOLEAN: value = value_bool(0); break;
        default:         value = value_string(""); break;
        }
    }

    symbol *defined = symbol_define(in, n->text, value, (int)n->ival);
    if (defined == NULL) {
        return fail_at(in, n, "out of memory");
    }

    /* A scratch register starts recording, and dying stops it. Recording is off
     * the rest of the time so that a long program does not keep every gate it
     * ever ran. */
    if (type == TY_QUSCRATCH) {
        defined->is_scratch = 1;
        defined->log_mark = in->log.n;
        in->logging++;
    }
    return FLOW_NORMAL;
}

static flow exec_statement(interp *in, const qcl_node *n)
{
    switch ((qcl_node_kind)n->kind) {
    case N_BLOCK: {
        scope_enter(in);
        for (const qcl_node *stmt = n->list; stmt != NULL; stmt = stmt->next) {
            const flow f = exec_statement(in, stmt);
            if (f != FLOW_NORMAL) {
                scope_leave(in);
                return f;
            }
        }
        scope_leave(in);
        return FLOW_NORMAL;
    }

    case N_DECL: return exec_declaration(in, n);

    case N_ASSIGN: {
        if (n->b != NULL) {
            return fail_at(in, n, "assigning through a subscript needs the "
                                  "vector and matrix types, which this "
                                  "interpreter does not have");
        }
        symbol *s = symbol_find(in, n->text);
        if (s == NULL) {
            return fail_at(in, n, "'%s' is not defined", n->text);
        }
        if (s->is_const) {
            return fail_at(in, n, "'%s' is constant", n->text);
        }
        qcl_value v;
        if (eval_expr(in, n->a, &v) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        if (s->value.kind == V_QUREG || v.kind == V_QUREG) {
            value_dispose(&v);
            return fail_at(in, n, "a quantum register cannot be reassigned");
        }
        if (s->value.kind == V_REAL && v.kind == V_INT) {
            v = value_real((qs_real)v.i);
        }
        s->value = v;
        return FLOW_NORMAL;
    }

    case N_IF: {
        qcl_value cond;
        if (eval_expr(in, n->a, &cond) == FLOW_ERROR) {
            return FLOW_ERROR;
        }

        /*
         * A condition that is a quantum register is not a branch: it is a
         * control. The body runs unconditionally, with every operation in it
         * carrying the register's qubits as extra controls - which is QCL's way
         * of saying "do this where c is 1", and the reason an operator can be
         * invoked conditionally without being written twice.
         */
        if (cond.kind == V_QUREG) {
            if (n->c != NULL) {
                value_dispose(&cond);
                return fail_at(in, n, "a quantum condition has no else: the body "
                                      "runs on the part of the state where the "
                                      "control is 1, and there is nowhere to put "
                                      "the other half");
            }
            const uint64_t saved = in->controls;
            for (unsigned i = 0; i < cond.q.n; ++i) {
                in->controls |= UINT64_C(1) << cond.q.qubits[i];
            }
            value_dispose(&cond);

            const flow f = exec_statement(in, n->b);
            in->controls = saved;
            return f;
        }

        const int taken = truthy(&cond);
        value_dispose(&cond);

        if (taken) {
            return exec_statement(in, n->b);
        }
        return n->c != NULL ? exec_statement(in, n->c) : FLOW_NORMAL;
    }

    case N_FOR: {
        qcl_value from, to, step;
        if (eval_expr(in, n->a, &from) == FLOW_ERROR
            || eval_expr(in, n->b, &to) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        step = value_int(1);
        if (n->c != NULL && eval_expr(in, n->c, &step) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        if (from.kind != V_INT || to.kind != V_INT || step.kind != V_INT) {
            return fail_at(in, n, "a loop runs over integers");
        }
        if (step.i == 0) {
            return fail_at(in, n, "a loop step of zero would never end");
        }

        scope_enter(in);
        symbol *var = symbol_define(in, n->text, value_int(from.i), 0);
        if (var == NULL) {
            scope_leave(in);
            return fail_at(in, n, "out of memory");
        }

        for (int64_t i = from.i; step.i > 0 ? i <= to.i : i >= to.i; i += step.i) {
            /* The variable is looked up again each turn: the body may have
             * shadowed or the table may have been reallocated. */
            symbol *loop = symbol_find(in, n->text);
            loop->value = value_int(i);

            const flow f = exec_statement(in, n->list);
            if (f == FLOW_BREAK) {
                break;
            }
            if (f != FLOW_NORMAL) {
                scope_leave(in);
                return f;
            }
        }
        scope_leave(in);
        return FLOW_NORMAL;
    }

    case N_WHILE:
    case N_UNTIL: {
        /* `until` tests after the body, so it always runs once. */
        const int test_first = n->kind == N_WHILE;
        unsigned turns = 0u;

        for (;;) {
            if (test_first) {
                qcl_value cond;
                if (eval_expr(in, n->a, &cond) == FLOW_ERROR) {
                    return FLOW_ERROR;
                }
                const int go = truthy(&cond);
                value_dispose(&cond);
                if (!go) {
                    return FLOW_NORMAL;
                }
            }

            const flow f = exec_statement(in, n->list);
            if (f == FLOW_BREAK) {
                return FLOW_NORMAL;
            }
            if (f != FLOW_NORMAL) {
                return f;
            }

            if (!test_first) {
                qcl_value cond;
                if (eval_expr(in, n->a, &cond) == FLOW_ERROR) {
                    return FLOW_ERROR;
                }
                const int stop = truthy(&cond);
                value_dispose(&cond);
                if (stop) {
                    return FLOW_NORMAL;
                }
            }

            if (++turns > 100000000u) {
                return fail_at(in, n, "loop ran a hundred million times; "
                                      "assuming it will not stop");
            }
        }
    }

    case N_PRINT: {
        char line[512];
        size_t off = 0u;

        for (const qcl_node *e = n->list; e != NULL; e = e->next) {
            qcl_value v;
            if (eval_expr(in, e, &v) == FLOW_ERROR) {
                return FLOW_ERROR;
            }
            char piece[256];
            format_value(&v, piece, sizeof piece);
            value_dispose(&v);

            off += (size_t)snprintf(line + off, sizeof line - off, "%s%s",
                                    off == 0u ? "" : " ", piece);
            if (off >= sizeof line) {
                break;
            }
        }
        line[sizeof line - 1u] = '\0';
        emit_line(in, line);
        return FLOW_NORMAL;
    }

    case N_DUMP: {
        if (in->state == NULL) {
            return fail_at(in, n, "there is no register to dump");
        }
        char line[128];
        const uint64_t dim = qsim_dim(in->state);
        const qs_real *re = qsim_re(in->state);
        const qs_real *im = qsim_im(in->state);

        for (uint64_t i = 0; i < dim; ++i) {
            const double p = (double)re[i] * (double)re[i]  /* qsim-lint: allow-double */
                             + (double)im[i] * (double)im[i]; /* qsim-lint: allow-double */
            if (p < 1e-12) {
                continue;
            }
            (void)snprintf(line, sizeof line,
                           "  |%llu> %.6f %+.6fi   p = %.6f",
                           (unsigned long long)i,
                           (double)re[i], (double)im[i], p); /* qsim-lint: allow-double */
            emit_line(in, line);
        }
        return FLOW_NORMAL;
    }

    case N_MEASURE: {
        if (in->state == NULL) {
            return fail_at(in, n, "there is nothing to measure");
        }
        /* An operator is unitary and a qufunct is a permutation; either would
         * stop being invertible the moment it measured, and `!` on it would
         * then be a lie rather than an error. */
        if (in->routine_kind == R_OPERATOR || in->routine_kind == R_QUFUNCT) {
            return fail_at(in, n, "an %s cannot measure: it has to stay "
                                  "invertible",
                           in->routine_kind == R_OPERATOR ? "operator"
                                                          : "qufunct");
        }
        if (in->capture != NULL) {
            return fail_at(in, n, "a measurement cannot be inverted, so it "
                                  "cannot appear under '!'");
        }
        qcl_value target;
        if (eval_expr(in, n->a, &target) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        if (target.kind != V_QUREG) {
            value_dispose(&target);
            return fail_at(in, n, "only a quantum register can be measured");
        }

        /* Bit i of the result is qubit i of the register, which is the same
         * little-endian convention the rest of the project uses. */
        int64_t bits = 0;
        for (unsigned i = 0; i < target.q.n; ++i) {
            if (qsim_measure(in->state, target.q.qubits[i]) != 0) {
                bits |= (int64_t)1 << i;
            }
        }
        value_dispose(&target);

        if (n->text != NULL) {
            symbol *s = symbol_find(in, n->text);
            if (s == NULL) {
                return fail_at(in, n, "'%s' is not defined", n->text);
            }
            s->value = value_int(bits);
        }
        return FLOW_NORMAL;
    }

    case N_RESET: {
        if (in->state == NULL) {
            return fail_at(in, n, "there is no register to reset");
        }
        if (n->a == NULL) {
            qsim_reset(in->state);
            return FLOW_NORMAL;
        }
        qcl_value target;
        if (eval_expr(in, n->a, &target) == FLOW_ERROR) {
            return FLOW_ERROR;
        }
        if (target.kind != V_QUREG) {
            value_dispose(&target);
            return fail_at(in, n, "only a quantum register can be reset");
        }
        for (unsigned i = 0; i < target.q.n; ++i) {
            const unsigned q = target.q.qubits[i];
            if (qsim_measure(in->state, q) != 0) {
                qs_real m[8];
                gate_matrix(G_NOT, QS_C(0.0), m);
                (void)emit(in, m, q, 0u);
            }
        }
        value_dispose(&target);
        return FLOW_NORMAL;
    }

    case N_RETURN: {
        if (n->a != NULL) {
            qcl_value v;
            if (eval_expr(in, n->a, &v) == FLOW_ERROR) {
                return FLOW_ERROR;
            }
            in->return_value = v;
        }
        return FLOW_RETURN;
    }

    case N_CALL_STMT: return eval_call(in, n->a, NULL, 1);

    case N_BREAK: return FLOW_BREAK;

    case N_EXIT: {
        /* QCL's exit stops the program with a message. It is not an error in
         * the language's terms, but it is a program that did not finish, so it
         * is reported as one rather than silently succeeding. */
        char line[256] = "exit";
        if (n->a != NULL) {
            qcl_value v;
            if (eval_expr(in, n->a, &v) == FLOW_ERROR) {
                return FLOW_ERROR;
            }
            format_value(&v, line, sizeof line);
            value_dispose(&v);
        }
        return fail_at(in, n, "%s", line);
    }

    case N_INVERSE: {
        if (in->state == NULL) {
            return fail_at(in, n, "there is no register to act on");
        }

        /*
         * Collect what the call would do without doing it, then replay it
         * backwards with every matrix conjugate-transposed. The call may be a
         * routine of any depth, may itself contain an inverse, and may be under
         * a quantum condition; none of that needs handling here, because the
         * ambient control mask was already folded into each operation when it
         * was recorded.
         */
        qcl_trace captured;
        memset(&captured, 0, sizeof captured);

        qcl_trace *saved_capture = in->capture;
        in->capture = &captured;
        const flow f = eval_call(in, n->a, NULL, 1);
        in->capture = saved_capture;

        if (f == FLOW_ERROR) {
            trace_release(&captured);
            return FLOW_ERROR;
        }

        for (size_t i = captured.n; i-- > 0u;) {
            qs_real inverse[8];
            dagger(captured.ops[i].m, inverse);
            if (!emit_raw(in, inverse, captured.ops[i].target,
                          captured.ops[i].mask)) {
                trace_release(&captured);
                return fail_at(in, n, "out of memory inverting an operation");
            }
        }
        trace_release(&captured);
        return FLOW_NORMAL;
    }

    default:
        return fail_at(in, n, "this statement cannot be run");
    }
}

/* -- entry point ----------------------------------------------------------- */

qcl_status qcl_run(qcl_program *p, qsim_state *s, qcl_output_fn out, void *ctx,
                   qcl_error *err)
{
    assert(p != NULL);

    if (err != NULL) {
        err->line = 0;
        err->column = 0;
        err->message[0] = '\0';
    }

    interp in;
    memset(&in, 0, sizeof in);
    in.prog = p;
    in.state = s;
    in.out = out;
    in.out_ctx = ctx;
    in.err = err;
    in.n_qubits = s != NULL ? qsim_n_qubits(s) : 0u;

    flow f = FLOW_NORMAL;
    for (const qcl_node *stmt = p->body; stmt != NULL && f == FLOW_NORMAL;
         stmt = stmt->next) {
        f = exec_statement(&in, stmt);
    }

    /* Whatever the program left declared at the top level. */
    in.scope = 1u;
    scope_leave(&in);
    qsim_plat_free(in.symbols);
    trace_release(&in.log);

    p->peak_qubits = in.live_peak;

    if (f == FLOW_ERROR) {
        return QCL_ERR_RUNTIME;
    }
    return QCL_OK;
}
