/*
 * Concurrent use of independent handles of the C API: several threads solve problems with
 * different options (dense with roots, banded, Krylov with the built-in and a user
 * preconditioner), each with its own handle and its own callback data, and must get exactly
 * the same results as a single thread: status codes, t, y, ydot and statistics, bit by bit.
 * Run it under ThreadSanitizer to look for data races.
 */

#include <daskr/daskr.h>

#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define THREADS 6
#define REPEATS 8
#define MAX_N 64
#define MAX_CODES 256
#define MSG_LEN 256

enum problem_kind { ROBERTSON, HEAT };
enum solver_kind { DENSE, BANDED, KRYLOV };
enum preconditioner_kind { USER, PRECOND_BANDED, PRECOND_ILU };

/* One case: a problem and the options of the solver. */
typedef struct job {
    enum problem_kind kind;
    int linear_solver;
    int use_jac;       /* analytic iteration matrix */
    int preconditioner;
    int ilu_method;
    int roots;         /* number of root functions (Robertson) */
    int vector_tol;    /* tolerances as arrays */
    int use_tstop;
    int illegal;       /* the initialization must fail: test of the messages */
    int n;
    double k;          /* diffusion coefficient (heat) */
} job;

/* Everything that a case produces. */
typedef struct outcome {
    int ncodes;
    int codes[MAX_CODES];
    int nroot_events;
    double t;
    double y[MAX_N], ydot[MAX_N];
    daskr_statistics st;
    int ncalls; /* calls of the residual counted by the callback data */
    int detail;
    char message[MSG_LEN];
} outcome;

/* Callback data of one solver: nothing is shared between threads. */
typedef struct data {
    int ncalls;
    int n;
    double k;
    double pdiag[MAX_N]; /* user preconditioner: inverse of the diagonal */
} data;

/* ---- Robertson: y1' = -0.04 y1 + 1e4 y2 y3, y2' = ..., 0 = y1 + y2 + y3 - 1 ------------- */

static int rob_res(int neq, double t, const double *y, const double *ydot, double cj,
                   double *delta, void *p)
{
    (void)neq;
    (void)t;
    (void)cj;
    ((data *)p)->ncalls++;
    delta[0] = ydot[0] + 0.04 * y[0] - 1.0e4 * y[1] * y[2];
    delta[1] = ydot[1] - 0.04 * y[0] + 1.0e4 * y[1] * y[2] + 3.0e7 * y[1] * y[1];
    delta[2] = y[0] + y[1] + y[2] - 1.0;
    return 0;
}

static int rob_jac(int neq, double t, const double *y, const double *ydot, double cj,
                   int ldpd, double *pd, void *p)
{
    (void)neq;
    (void)t;
    (void)ydot;
    (void)p;
    pd[0 + 0 * ldpd] = 0.04 + cj;
    pd[0 + 1 * ldpd] = -1.0e4 * y[2];
    pd[0 + 2 * ldpd] = -1.0e4 * y[1];
    pd[1 + 0 * ldpd] = -0.04;
    pd[1 + 1 * ldpd] = 1.0e4 * y[2] + 6.0e7 * y[1] + cj;
    pd[1 + 2 * ldpd] = 1.0e4 * y[1];
    pd[2 + 0 * ldpd] = 1.0;
    pd[2 + 1 * ldpd] = 1.0;
    pd[2 + 2 * ldpd] = 1.0;
    return 0;
}

static void rob_roots(int neq, double t, const double *y, const double *ydot, int nroots,
                      double *rval, void *p)
{
    (void)neq;
    (void)t;
    (void)ydot;
    (void)nroots;
    (void)p;
    rval[0] = y[0] - 0.98;
    rval[1] = y[2] - 1.0e-3;
}

/* ---- Heat equation: y_i' = k (y_(i-1) - 2 y_i + y_(i+1)), y = 0 at both ends ------------ */

static void heat_f(const data *p, const double *y, double *f)
{
    for (int i = 0; i < p->n; i++) {
        double left = i > 0 ? y[i - 1] : 0.0;
        double right = i + 1 < p->n ? y[i + 1] : 0.0;
        f[i] = p->k * (left - 2.0 * y[i] + right);
    }
}

static int heat_res(int neq, double t, const double *y, const double *ydot, double cj,
                    double *delta, void *p)
{
    data *d = p;
    (void)t;
    (void)cj;
    d->ncalls++;
    heat_f(d, y, delta);
    for (int i = 0; i < neq; i++) {
        delta[i] = ydot[i] - delta[i];
    }
    return 0;
}

/* Banded iteration matrix, ml = mu = 1: element (i, j) in row i - j + 2 of column j. */
static int heat_jac(int neq, double t, const double *y, const double *ydot, double cj,
                    int ldpd, double *pd, void *p)
{
    const data *d = p;
    (void)t;
    (void)y;
    (void)ydot;
    for (int j = 0; j < neq; j++) {
        pd[2 + j * ldpd] = 2.0 * d->k + cj;
        if (j > 0) {
            pd[1 + j * ldpd] = -d->k;
        }
        if (j + 1 < neq) {
            pd[3 + j * ldpd] = -d->k;
        }
    }
    return 0;
}

/* User preconditioner: the inverse of the diagonal, kept in the data of the solver. */
static int heat_psetup(int neq, double t, const double *y, const double *ydot,
                       const double *savr, const double *rwt, double h, double cj, void *p)
{
    data *d = p;
    (void)t;
    (void)y;
    (void)ydot;
    (void)savr;
    (void)rwt;
    (void)h;
    for (int i = 0; i < neq; i++) {
        d->pdiag[i] = 1.0 / (2.0 * d->k + cj);
    }
    return 0;
}

static int heat_psolve(int neq, double t, const double *y, const double *ydot,
                       const double *savr, const double *rwt, double cj, double epslin,
                       double *b, void *p)
{
    const data *d = p;
    (void)t;
    (void)y;
    (void)ydot;
    (void)savr;
    (void)rwt;
    (void)cj;
    (void)epslin;
    for (int i = 0; i < neq; i++) {
        b[i] *= d->pdiag[i];
    }
    return 0;
}

/* ---- Solution of a case ------------------------------------------------------------------ */

static void run(const job *j, outcome *out)
{
    daskr_solver *s = daskr_create();
    daskr_config config;
    daskr_linear_solver *ls = NULL;
    daskr_preconditioner *p = NULL;
    daskr_res_fn res = j->kind == ROBERTSON ? rob_res : heat_res;
    daskr_jac_fn jac = NULL;
    data d = {0};
    double rtol = 1.0e-6, atol = 1.0e-8;
    double rtol_v[MAX_N], atol_v[MAX_N];
    double y[MAX_N], ydot[MAX_N], t = 0.0, tstop = 1.0e3;
    const double rob_touts[] = {0.4, 4.0, 40.0, 400.0};
    const double heat_touts[] = {0.002, 0.01, 0.05, 0.2};
    const double *touts = j->kind == ROBERTSON ? rob_touts : heat_touts;
    int roots[2] = {0, 0};
    int neq = j->kind == ROBERTSON ? 3 : j->n;
    int nroots = j->kind == ROBERTSON ? j->roots : 0;
    int code;

    memset(out, 0, sizeof *out);
    if (s == NULL) {
        out->codes[out->ncodes++] = -9999;
        return;
    }
    d.n = neq;
    d.k = j->k;
    daskr_config_defaults(&config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;
    if (j->vector_tol) {
        for (int i = 0; i < neq; i++) {
            rtol_v[i] = 1.0e-6;
            atol_v[i] = 1.0e-8 * (1 + i % 3);
        }
        config.ntol = neq;
        config.rtol = rtol_v;
        config.atol = atol_v;
    }
    if (j->use_jac) {
        jac = j->kind == ROBERTSON ? rob_jac : heat_jac;
    }
    if (j->linear_solver == DENSE) {
        ls = daskr_dense_solver(jac);
    } else if (j->linear_solver == BANDED) {
        ls = daskr_banded_solver(1, 1, jac);
    } else {
        if (j->preconditioner == USER) {
            p = daskr_user_preconditioner(heat_psetup, heat_psolve);
        } else if (j->preconditioner == PRECOND_BANDED) {
            p = daskr_banded_preconditioner(1, 1);
        } else {
            daskr_ilu_options ilu;
            daskr_ilu_options_defaults(&ilu);
            ilu.ml = 1;
            ilu.mu = 1;
            ilu.method = j->ilu_method;
            ilu.lenpfac = 3;
            ilu.lenplufac = 3;
            ilu.lfil = 2;
            ilu.tolilut = 1.0e-3;
            ilu.permtol = 0.1;
            p = daskr_ilu_preconditioner(&ilu);
        }
        ls = daskr_krylov_solver(p, NULL);
    }
    if (j->illegal) {
        config.max_order = 9; /* not in 1..5 */
    }

    if (j->kind == ROBERTSON) {
        y[0] = 1.0;
        y[1] = 0.0;
        y[2] = 0.0;
        ydot[0] = -0.04;
        ydot[1] = 0.04;
        ydot[2] = 0.0;
    } else {
        for (int i = 0; i < neq; i++) {
            y[i] = sin(3.141592653589793 * (i + 1) / (neq + 1));
        }
        heat_f(&d, y, ydot);
    }

    code = daskr_initialize(s, res, neq, &config, nroots > 0 ? rob_roots : NULL, nroots,
                            ls, &d);
    daskr_linear_solver_destroy(ls);
    daskr_preconditioner_destroy(p);
    if (j->illegal) {
        out->codes[out->ncodes++] = code;
        out->detail = daskr_status_detail(s);
        strncpy(out->message, daskr_message(s), MSG_LEN - 1);
        daskr_destroy(s);
        return;
    }
    out->codes[out->ncodes++] = code;
    if (code >= 0) {
        code = daskr_start(s, 0.0, y, ydot);
        out->codes[out->ncodes++] = code;
    }
    for (int it = 0; it < 4 && code >= 0; it++) {
        for (int guard = 0; guard < 50; guard++) {
            code = daskr_solve(s, touts[it], j->use_tstop ? &tstop : NULL, &t, y, ydot,
                               nroots > 0 ? roots : NULL);
            if (out->ncodes < MAX_CODES) {
                out->codes[out->ncodes++] = code;
            }
            if (code == DASKR_ROOT_FOUND) {
                out->nroot_events++;
            } else if (code != DASKR_TOO_MANY_STEPS) {
                break;
            }
        }
    }
    out->t = t;
    memcpy(out->y, y, sizeof(double) * (size_t)neq);
    memcpy(out->ydot, ydot, sizeof(double) * (size_t)neq);
    daskr_get_statistics(s, &out->st);
    out->ncalls = d.ncalls;
    out->detail = daskr_status_detail(s);
    strncpy(out->message, daskr_message(s), MSG_LEN - 1);
    daskr_destroy(s);
}

static int same_statistics(const daskr_statistics *a, const daskr_statistics *b)
{
    return a->nst == b->nst && a->nre == b->nre && a->nje == b->nje && a->netf == b->netf &&
           a->ncfn == b->ncfn && a->ncfl == b->ncfl && a->nni == b->nni &&
           a->nli == b->nli && a->nps == b->nps && a->nrte == b->nrte &&
           a->nre_precond == b->nre_precond && a->h_last == b->h_last &&
           a->h_next == b->h_next && a->tn == b->tn && a->order_last == b->order_last &&
           a->order_next == b->order_next;
}

static int same(const outcome *a, const outcome *b)
{
    return a->ncodes == b->ncodes && memcmp(a->codes, b->codes, sizeof a->codes) == 0 &&
           a->nroot_events == b->nroot_events && a->t == b->t &&
           memcmp(a->y, b->y, sizeof a->y) == 0 &&
           memcmp(a->ydot, b->ydot, sizeof a->ydot) == 0 &&
           same_statistics(&a->st, &b->st) && a->ncalls == b->ncalls &&
           a->detail == b->detail && strcmp(a->message, b->message) == 0;
}

/* ---- Cases and threads ------------------------------------------------------------------- */

#define MAX_JOBS 16
static job jobs[MAX_JOBS];
static outcome expected[MAX_JOBS];
static int njobs = 0;

static void add(job j)
{
    if (j.kind == HEAT && j.n == 0) {
        j.n = 40;
    }
    if (j.kind == HEAT && j.k == 0.0) {
        j.k = 30.0;
    }
    jobs[njobs++] = j;
}

static void make_jobs(void)
{
    add((job){.kind = ROBERTSON, .linear_solver = DENSE, .use_jac = 1, .roots = 2});
    add((job){.kind = ROBERTSON, .linear_solver = DENSE, .vector_tol = 1,
              .use_tstop = 1});
    add((job){.kind = HEAT, .linear_solver = DENSE, .use_jac = 0, .n = 20});
    add((job){.kind = HEAT, .linear_solver = BANDED, .use_jac = 1});
    add((job){.kind = HEAT, .linear_solver = BANDED, .use_jac = 0, .n = 33, .k = 20.0});
    add((job){.kind = HEAT, .linear_solver = KRYLOV,
              .preconditioner = PRECOND_BANDED});
    add((job){.kind = HEAT, .linear_solver = KRYLOV,
              .preconditioner = PRECOND_ILU, .ilu_method = DASKR_ILU_ILUT});
    add((job){.kind = HEAT, .linear_solver = KRYLOV,
              .preconditioner = PRECOND_ILU, .ilu_method = DASKR_ILU_ILUTP, .n = 50,
              .k = 10.0});
    add((job){.kind = HEAT, .linear_solver = KRYLOV,
              .preconditioner = USER, .vector_tol = 1});
    add((job){.kind = HEAT, .linear_solver = KRYLOV,
              .preconditioner = USER, .n = 25, .k = 5.0});
    add((job){.kind = HEAT, .linear_solver = DENSE, .illegal = 1});
}

typedef struct worker {
    pthread_t thread;
    int first; /* case to start with */
    int differences;
} worker;

static void *work(void *argument)
{
    worker *w = argument;

    for (int repeat = 0; repeat < REPEATS; repeat++) {
        for (int k = 0; k < njobs; k++) {
            int i = (w->first + k) % njobs;
            outcome out;

            run(&jobs[i], &out);
            if (!same(&out, &expected[i])) {
                w->differences++;
            }
            /* The text of a status code is read from every thread */
            if (strcmp(daskr_status_string(out.codes[0]),
                       daskr_status_string(expected[i].codes[0])) != 0) {
                w->differences++;
            }
        }
    }
    return NULL;
}

int main(void)
{
    worker workers[THREADS];
    int differences = 0;

    make_jobs();
    for (int i = 0; i < njobs; i++) {
        run(&jobs[i], &expected[i]);
        if (jobs[i].illegal) {
            if (expected[i].codes[0] >= 0 || strlen(expected[i].message) == 0) {
                fprintf(stderr, "Case %d: the illegal input was not rejected.\n", i);
                return EXIT_FAILURE;
            }
        } else {
            int last = expected[i].codes[expected[i].ncodes - 1];
            if (expected[i].codes[0] < 0 || last < 0 || expected[i].st.nst < 10) {
                fprintf(stderr, "Case %d fails in a single thread: last code %d: %s\n", i,
                        last, expected[i].message);
                return EXIT_FAILURE;
            }
        }
    }

    for (int t = 0; t < THREADS; t++) {
        workers[t].first = t * njobs / THREADS + t % 2;
        workers[t].differences = 0;
        if (pthread_create(&workers[t].thread, NULL, work, &workers[t]) != 0) {
            fprintf(stderr, "Cannot create a thread.\n");
            return EXIT_FAILURE;
        }
    }
    for (int t = 0; t < THREADS; t++) {
        pthread_join(workers[t].thread, NULL);
        differences += workers[t].differences;
    }
    if (differences > 0) {
        fprintf(stderr, "%d of %d results differ from those of a single thread.\n",
                differences, THREADS * REPEATS * njobs);
        return EXIT_FAILURE;
    }

    puts("All thread tests passed.");
    return EXIT_SUCCESS;
}
