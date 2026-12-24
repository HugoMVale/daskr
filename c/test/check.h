/* Minimal test macros and the Robertson problem, for the C tests of the C API. */
#ifndef DASKR_TEST_CHECK_H
#define DASKR_TEST_CHECK_H

#include <daskr/daskr.h>

#include <math.h>
#include <stdio.h>
#include <string.h>

static int nfail = 0; /* number of failed checks */

#define CHECK(cond)                                                                      \
    do {                                                                                 \
        if (!(cond)) {                                                                   \
            nfail++;                                                                     \
            printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                       \
        }                                                                                \
    } while (0)

/* The code, the reason and a part of the message of the last call of a handle. */
#define CHECK_STATUS(s, code, got, detail, text)                                         \
    do {                                                                                 \
        int got_ = (got);                                                                \
        CHECK(got_ == (code));                                                           \
        CHECK(daskr_status_detail(s) == (detail));                                       \
        CHECK(strstr(daskr_message(s), (text)) != NULL);                                 \
    } while (0)

/* Robertson's problem: y1' = -0.04 y1 + 1e4 y2 y3, y2' = 0.04 y1 - 1e4 y2 y3 - 3e7 y2^2,
   0 = y1 + y2 + y3 - 1. `data` is a pointer to an int that counts the calls of `res`. */
static inline int robertson_res(int neq, double t, const double *y, const double *ydot, double cj,
                         double *delta, void *data)
{
    (void)neq;
    (void)t;
    (void)cj;
    if (data != NULL) ++*(int *)data;
    delta[0] = ydot[0] + 0.04 * y[0] - 1.0e4 * y[1] * y[2];
    delta[1] = ydot[1] - 0.04 * y[0] + 1.0e4 * y[1] * y[2] + 3.0e7 * y[1] * y[1];
    delta[2] = y[0] + y[1] + y[2] - 1.0;
    return 0;
}

/* Dense iteration matrix, by columns. */
static inline int robertson_jac(int neq, double t, const double *y, const double *ydot, double cj,
                         int ldpd, double *pd, void *data)
{
    (void)neq;
    (void)t;
    (void)ydot;
    (void)data;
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

/* Root functions: y1 = 0.98 and y3 = 1e-3. */
static inline int robertson_roots(int neq, double t, const double *y, const double *ydot,
                           int nroots, double *rval, void *data)
{
    (void)neq;
    (void)t;
    (void)ydot;
    (void)nroots;
    (void)data;
    rval[0] = y[0] - 0.98;
    rval[1] = y[2] - 1.0e-3;
    return 0;
}

#endif /* DASKR_TEST_CHECK_H */
