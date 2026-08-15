/*
 * qcl_internal.h - tokens, syntax tree and values.
 *
 * Private to components/qcl.
 *
 * Two decisions worth stating before the declarations.
 *
 * The syntax tree is bump-allocated from an arena. Nodes are never freed
 * individually and never rewritten, so the allocator is a pointer and a limit,
 * and releasing a program is releasing a list of blocks. A tree of small nodes
 * managed one malloc at a time would spend more code on ownership than on
 * parsing, and on the target it would fragment the heap the state vector needs.
 *
 * A quantum register value is a *list of qubit indices*, not a base and a
 * length. QCL lets a register be sliced and concatenated - `q[2..5]`, `a & b` -
 * and the result is a first-class register that gates apply to, so anything but
 * an explicit list turns every gate call into a case analysis about how its
 * argument was built.
 */
#ifndef QCL_INTERNAL_H
#define QCL_INTERNAL_H

#include <assert.h>
#include <stdint.h>

#include "qcl.h"
#include "qsim_real.h"

/* -- tokens ---------------------------------------------------------------- */

typedef enum {
    T_EOF = 0,
    T_IDENT,
    T_INT,
    T_REAL,
    T_STRING,

    T_PLUS, T_MINUS, T_STAR, T_SLASH, T_PERCENT, T_CARET,
    T_ASSIGN, T_EQ, T_NE, T_LT, T_LE, T_GT, T_GE,
    T_AMP,      /* & - register concatenation */
    T_HASH,     /* # - the length of a register */
    T_BANG,     /* ! - inverse application, never logical negation in QCL */
    T_LPAREN, T_RPAREN, T_LBRACKET, T_RBRACKET, T_LBRACE, T_RBRACE,
    T_COMMA, T_SEMI,
    T_RANGE_END, /* `:` and `..` - a subregister given as first and last */
    T_RANGE_LEN, /* `\\` and `::` - given as first and how many */

    /* keywords */
    T_KW_INT, T_KW_REAL, T_KW_BOOLEAN, T_KW_STRING, T_KW_QUREG,
    T_KW_QUVOID, T_KW_QUCONST, T_KW_QUSCRATCH, T_KW_CONST,
    T_KW_IF, T_KW_ELSE, T_KW_FOR, T_KW_TO, T_KW_STEP, T_KW_WHILE, T_KW_UNTIL,
    T_KW_PROCEDURE, T_KW_OPERATOR, T_KW_QUFUNCT, T_KW_FUNCTION, T_KW_RETURN,
    T_KW_PRINT, T_KW_DUMP, T_KW_MEASURE, T_KW_RESET,
    T_KW_AND, T_KW_OR, T_KW_NOT, T_KW_TRUE, T_KW_FALSE,

    /* Real QCL, found by running Oemer's own library through this parser. */
    T_KW_COND,    /* a routine that may be invoked under a quantum condition */
    T_KW_EXTERN,  /* a routine the interpreter provides rather than the file */
    T_KW_SET,     /* an interpreter option */
    T_KW_INCLUDE, /* another file */
    T_KW_COMPLEX, T_KW_VECTOR, T_KW_MATRIX, T_KW_TENSOR,
    T_KW_MOD, T_KW_XOR, T_KW_EXIT, T_KW_BREAK, T_KW_INPUT,
    T_KW_QUCOND, T_KW_DIRECTIVE
} qcl_token_kind;

typedef struct {
    uint32_t line;
    uint32_t column;
    uint32_t start;
    uint32_t len;
    uint8_t kind;
} qcl_token;

size_t qcl_lex(const char *src, size_t len, qcl_token *out, size_t cap,
               qcl_error *err);

const char *qcl_token_name(int kind);

/* -- arena ----------------------------------------------------------------- */

typedef struct qcl_arena_block qcl_arena_block;

typedef struct {
    qcl_arena_block *head;
    size_t used;
    size_t capacity;
} qcl_arena;

void *qcl_arena_alloc(qcl_arena *a, size_t bytes);
char *qcl_arena_strndup(qcl_arena *a, const char *s, size_t n);
void qcl_arena_release(qcl_arena *a);

/* -- syntax tree ----------------------------------------------------------- */

typedef enum {
    /* expressions */
    N_INT, N_REAL, N_STRING, N_BOOL, N_IDENT,
    N_UNARY, N_BINARY, N_CALL,
    N_INDEX,  /* q[i] and q[i..j] */
    N_CONCAT, /* a & b */

    /* statements */
    N_BLOCK, N_DECL, N_ASSIGN, N_IF, N_FOR, N_WHILE, N_UNTIL,
    N_CALL_STMT, N_RETURN, N_PRINT, N_DUMP, N_MEASURE, N_RESET,
    N_INVERSE, /* !op(...) */
    N_EXIT, N_BREAK,

    /* declarations */
    N_ROUTINE
} qcl_node_kind;

/* What a declaration or a routine parameter is declared as. */
typedef enum {
    TY_INT, TY_REAL, TY_BOOLEAN, TY_STRING,
    TY_QUREG, TY_QUVOID, TY_QUCONST, TY_QUSCRATCH,
    TY_COMPLEX, /* parsed, and refused at run time: the kernel has no complex */
    TY_INFER,   /* `const n = expr;` with no type written, which QCL allows */
    TY_QUCOND   /* parsed; the enable register of a conditional routine */
} qcl_type;

typedef enum {
    R_PROCEDURE, /* may measure; not invertible */
    R_OPERATOR,  /* unitary, invertible, may be controlled */
    R_QUFUNCT,   /* a permutation; invertible, and safe to uncompute */
    R_FUNCTION   /* classical, returns a value */
} qcl_routine_kind;

typedef struct qcl_node qcl_node;

struct qcl_node {
    uint8_t kind;
    uint8_t subkind; /* operator token, type, or routine kind */
    uint32_t line;
    uint32_t column;

    /* Which file this came from. A line number alone stopped being enough the
     * moment `include` started merging six files into one program. */
    const char *file;

    /* literals and names */
    int64_t ival;
    qs_real rval;
    const char *text; /* interned in the arena, NUL-terminated */

    /* children; their meaning depends on kind and is documented at each use */
    qcl_node *a;
    qcl_node *b;
    qcl_node *c;

    /* statement and argument lists, as a singly linked chain */
    qcl_node *list;
    qcl_node *next;
};

/* -- values ---------------------------------------------------------------- */

typedef enum {
    V_NONE, V_INT, V_REAL, V_BOOLEAN, V_STRING, V_QUREG
} qcl_value_kind;

/*
 * A quantum register: the qubits it names, in order. `owned` marks the
 * declaration that allocated them, so that leaving a scope frees exactly the
 * registers that were allocated in it and not the slices that alias them.
 */
typedef struct {
    uint32_t *qubits;
    unsigned n;
    int owned;
} qcl_qureg;

typedef struct {
    uint8_t kind;
    int64_t i;
    qs_real r;
    const char *s; /* arena-interned or a runtime string, never freed here */
    qcl_qureg q;
} qcl_value;

#endif /* QCL_INTERNAL_H */
