/* Compares the linear solvers of daskr, daskr_lapack, daskr_klu and, if it is built with
 * WITH_SUPERLU, daskr_superlu, for the guide "Choosing a linear solver"
 * (doc/linear-solvers.md). Run it with run.py, which builds it and makes the tables.
 *
 * Problems, with rtol = atol = 1e-5, and finite differences for the matrix (no `jac`) where
 * nothing else is said:
 *
 *   full    n equations, all coupled: a full matrix, with `jac`.
 *   fullfd  the same with finite differences.
 *   band    2000 equations, each coupled with its h neighbors on each side: a full band, with
 *           `jac`.
 *   heat2d  heat equation on n x n points; the boundary points are algebraic equations.
 *   heat3d  the same on n x n x n points.
 *   web     food web, a prey and a predator with diffusion on n x n points.
 *
 * Output: one line for each problem, size and solver, separated by commas. The error is the
 * largest one relative to 1 + |y|, against a solution with a tolerance of 1e-9. */
#include <daskr/daskr_klu.h>
#include <daskr/daskr_lapack.h>
#ifdef WITH_SUPERLU
#include <daskr/daskr_superlu.h>
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <time.h>
#endif

enum kind { FULL, FULLFD, BAND, HEAT2D, HEAT3D, WEB };

static const char *const kind_names[] = {"full", "fullfd", "band", "heat2d", "heat3d", "web"};

typedef struct {
   enum kind kind;
   int n; /* size parameter: see above (`band`: the half-bandwidth) */
   int neq, band;
   double tend;
   double *a; /* coefficients of `full` and `band` */
} problem;

static double now(void)
{
#ifdef _WIN32
   LARGE_INTEGER f, t;
   QueryPerformanceFrequency(&f);
   QueryPerformanceCounter(&t);
   return (double)t.QuadPart / (double)f.QuadPart;
#else
   struct timespec t;
   timespec_get(&t, TIME_UTC);
   return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#endif
}

static void *get(size_t n, size_t size)
{
   void *p = calloc(n, size);
   if (p == NULL) {
      fprintf(stderr, "out of memory\n");
      exit(1);
   }
   return p;
}

/* ---- Problems: f(y), so that G = y' - f or, for an algebraic equation, G = -f ------------ */

/* Coefficient of the coupling of i with j */
static double coupling(int i, int j)
{
   return 0.5 + 0.5 * sin(1.0 + 3.0 * i + 7.0 * j);
}

/* Points of the grids */
static int on_boundary(const problem *p, int k)
{
   const int n = p->n, i = k % n, j = k / n % n, l = k / n / n;
   if (i == 0 || i == n - 1 || j == 0 || j == n - 1) return 1;
   return p->kind == HEAT3D && (l == 0 || l == n - 1);
}

static int algebraic(const problem *p, int k)
{
   if (p->kind == WEB) return k % 2;
   return (p->kind == HEAT2D || p->kind == HEAT3D) && on_boundary(p, k);
}

static int neighbor(int n, int i, int step)
{
   const int k = i + step;
   return k < 0 || k > n - 1 ? i - step : k;
}

static void web_f(const problem *p, const double *c, double *f)
{
   const int n = p->n;
   const double dx = 1.0 / (n - 1), fourpi = 16.0 * atan(1.0);
   const double diffusion[2] = {1.0 / (dx * dx), 0.05 / (dx * dx)};
   double *sine = get((size_t)n, sizeof *sine);

   for (int i = 0; i < n; i++) sine[i] = sin(fourpi * i * dx);
   for (int j = 0; j < n; j++) {
      const int below = n * neighbor(n, j, -1), above = n * neighbor(n, j, 1);
      for (int i = 0; i < n; i++) {
         const int left = neighbor(n, i, -1), right = neighbor(n, i, 1);
         const double *here = c + 2 * (i + n * j);
         const double growth =
            1.0 + 50.0 * (i * dx) * (j * dx) + 300.0 * sine[i] * sine[j];
         const double rate[2] = {here[0] * (growth - here[0] - 0.5e-6 * here[1]),
                                 here[1] * (-growth + 1.0e4 * here[0] - here[1])};
         for (int s = 0; s < 2; s++)
            f[2 * (i + n * j) + s] =
               rate[s] + diffusion[s] * (c[2 * (left + n * j) + s] + c[2 * (right + n * j) + s] +
                                         c[2 * (i + below) + s] + c[2 * (i + above) + s] -
                                         4.0 * here[s]);
      }
   }
   free(sine);
}

static void rhs(const problem *p, const double *y, double *f)
{
   const int n = p->n, neq = p->neq;

   if (p->kind == WEB) {
      web_f(p, y, f);
   } else if ((p->kind == FULL || p->kind == FULLFD)) {
      for (int i = 0; i < neq; i++) f[i] = 0.0;
      for (int j = 0; j < neq; j++)
         for (int i = 0; i < neq; i++) f[i] += p->a[i + (size_t)j * neq] * y[j];
      for (int i = 0; i < neq; i++) f[i] = 10.0 * f[i] / neq - 100.0 * (1 + i % 7) * y[i] * y[i];
   } else if (p->kind == BAND) {
      const int h = n, ld = 2 * h + 1;
      for (int i = 0; i < neq; i++) {
         const int j1 = i < h ? 0 : i - h, j2 = i + h < neq ? i + h : neq - 1;
         double s = 0.0;
         for (int j = j1; j <= j2; j++) s += p->a[(j - i + h) + (size_t)i * ld] * y[j];
         f[i] = 10.0 * s / ld - 100.0 * (1 + i % 7) * y[i] * y[i];
      }
   } else {
      const double c = (double)(n - 1) * (n - 1);
      const int nn = n * n, three = p->kind == HEAT3D;
      for (int k = 0; k < neq; k++) {
         if (on_boundary(p, k)) {
            f[k] = -y[k];
         } else {
            double s = y[k - 1] + y[k + 1] + y[k - n] + y[k + n] - 4.0 * y[k];
            if (three) s += y[k - nn] + y[k + nn] - 2.0 * y[k];
            f[k] = c * s;
         }
      }
   }
}

static int res(int neq, double t, const double *y, const double *ydot, double cj, double *delta,
               void *data)
{
   const problem *p = data;
   (void)t;
   (void)cj;
   rhs(p, y, delta);
   for (int k = 0; k < neq; k++) delta[k] = (algebraic(p, k) ? 0.0 : ydot[k]) - delta[k];
   return 0;
}

/* Iteration matrix of `full` and `band` */
static int jac(int neq, double t, const double *y, const double *ydot, double cj, int ldpd,
               double *pd, void *data)
{
   const problem *p = data;
   (void)t;
   (void)ydot;
   if (p->kind == FULL) {
      for (int j = 0; j < neq; j++) {
         for (int i = 0; i < neq; i++)
            pd[i + (size_t)j * ldpd] = -10.0 * p->a[i + (size_t)j * neq] / neq;
         pd[j + (size_t)j * ldpd] += cj + 200.0 * (1 + j % 7) * y[j];
      }
   } else {
      const int h = p->n, ld = 2 * h + 1;
      for (int j = 0; j < neq; j++) {
         const int i1 = j < h ? 0 : j - h, i2 = j + h < neq ? j + h : neq - 1;
         for (int i = i1; i <= i2; i++)
            pd[(i - j + 2 * h) + (size_t)j * ldpd] =
               -10.0 * p->a[(j - i + h) + (size_t)i * ld] / ld;
         pd[2 * h + (size_t)j * ldpd] += cj + 200.0 * (1 + j % 7) * y[j];
      }
   }
   return 0;
}

static int sparse_jac(int neq, double t, const double *y, const double *ydot, double cj, int nnz,
                      double *values, void *data)
{
   const problem *p = data;
   const int h = p->n, ld = 2 * h + 1;
   int k = 0;
   (void)t;
   (void)ydot;
   (void)nnz;
   for (int j = 0; j < neq; j++) {
      const int i1 = j < h ? 0 : j - h, i2 = j + h < neq ? j + h : neq - 1;
      for (int i = i1; i <= i2; i++, k++) {
         values[k] = -10.0 * p->a[(j - i + h) + (size_t)i * ld] / ld;
         if (i == j) values[k] += cj + 200.0 * (1 + j % 7) * y[j];
      }
   }
   return 0;
}

static problem *create(enum kind kind, int n)
{
   problem *p = get(1, sizeof *p);
   p->kind = kind;
   p->n = n;
   p->tend = 0.2;
   switch (kind) {
   case FULL:
   case FULLFD:
      p->neq = n;
      p->band = n - 1;
      p->tend = 1.0;
      p->a = get((size_t)n * n, sizeof(double));
      for (int j = 0; j < n; j++)
         for (int i = 0; i < n; i++) p->a[i + (size_t)j * n] = coupling(i, j);
      break;
   case BAND:
      p->neq = 2000;
      p->band = n;
      p->tend = 1.0;
      p->a = get((size_t)(2 * n + 1) * p->neq, sizeof(double));
      for (int i = 0; i < p->neq; i++)
         for (int k = 0; k <= 2 * n; k++)
            p->a[k + (size_t)i * (2 * n + 1)] = coupling(i, i + k - n);
      break;
   case HEAT2D:
      p->neq = n * n;
      p->band = n;
      break;
   case HEAT3D:
      p->neq = n * n * n;
      p->band = n * n;
      break;
   case WEB:
      p->neq = 2 * n * n;
      p->band = 2 * n;
      p->tend = 0.1;
      break;
   }
   return p;
}

static void initial(const problem *p, double *y, double *ydot)
{
   const int n = p->n;
   for (int k = 0; k < p->neq; k++) {
      if (p->kind <= BAND) {
         y[k] = 1.0;
      } else {
         const int point = p->kind == WEB ? k / 2 : k;
         const double x = (double)(point % n) / (n - 1), z = (double)(point / n % n) / (n - 1);
         double hump = 16.0 * x * (1.0 - x) * z * (1.0 - z);
         if (p->kind == HEAT3D) {
            const double v = (double)(point / n / n) / (n - 1);
            hump *= 4.0 * v * (1.0 - v);
         }
         y[k] = p->kind != WEB ? hump : k % 2 == 0 ? 10.0 + hump * hump : 1.0e5;
      }
   }
   rhs(p, y, ydot);
   for (int k = 0; k < p->neq; k++)
      if (algebraic(p, k)) ydot[k] = 0.0;
}

/* Pattern of the matrix, by columns */
static void pattern(const problem *p, int **colptr, int **rowind)
{
   const int n = p->n, neq = p->neq;
   const int m = p->kind == WEB ? 2 : 1;
   const int steps[7] = {-n * n, -n, -1, 0, 1, n, n * n};
   int nnz = 0;

   *colptr = get((size_t)neq + 1, sizeof(int));
   *rowind = get((size_t)neq * (p->kind == BAND ? 2 * (size_t)n + 1 : 8), sizeof(int));
   for (int col = 0; col < neq; col++) {
      (*colptr)[col] = nnz;
      if (p->kind == BAND) {
         for (int row = col - n; row <= col + n; row++)
            if (row >= 0 && row < neq) (*rowind)[nnz++] = row;
         continue;
      }
      for (int s = 0; s < 7; s++) {
         const int from = col / m, to = from + steps[s], points = neq / m;
         if ((s == 0 || s == 6) && p->kind != HEAT3D) continue;
         if (to < 0 || to >= points) continue;
         if ((s == 2 || s == 4) && to / n != from / n) continue;
         if (p->kind == HEAT3D && (s == 1 || s == 5) && to / n / n != from / n / n) continue;
         if (s == 3) {
            for (int i = 0; i < m; i++) (*rowind)[nnz++] = m * to + i;
         } else if (p->kind == WEB || !on_boundary(p, to)) {
            (*rowind)[nnz++] = m * to + col % m;
         }
      }
   }
   (*colptr)[neq] = nnz;
}

/* ---- Solvers ------------------------------------------------------------------------------ */

static const char *const solver_names[] = {
   "dense",         "dense LAPACK", "banded",      "banded LAPACK", "KLU",
   "Krylov, none", "Krylov, banded", "Krylov, ILU", "SuperLU"};

enum { SUPERLU = 8, NSOLVERS };

static daskr_linear_solver *make_solver(const problem *p, int which)
{
   daskr_linear_solver *ls = NULL;
   daskr_preconditioner *pre = NULL;
   const daskr_jac_fn j = p->kind == FULL || p->kind == BAND ? jac : NULL;

   switch (which) {
   case 0: return daskr_dense_solver(j);
   case 1: return daskr_lapack_dense_solver(j);
   case 2: return daskr_banded_solver(p->band, p->band, j);
   case 3: return daskr_lapack_banded_solver(p->band, p->band, j);
   case 4: {
      int *colptr, *rowind;
      pattern(p, &colptr, &rowind);
      ls = daskr_klu_solver(p->neq, colptr, rowind, p->kind == BAND ? sparse_jac : NULL);
      free(colptr);
      free(rowind);
      return ls;
   }
   case 5: return daskr_krylov_solver(NULL, NULL);
   case 6: pre = daskr_banded_preconditioner(1, 1); break;
   case 7: {
      daskr_ilu_options o;
      daskr_ilu_options_defaults(&o, sizeof o);
      o.ml = o.mu = p->band;
      o.lenpfac = p->kind == HEAT3D ? 8 : 6;
      o.lenplufac = 12;
      o.lfil = 5;
      o.tolilut = 1.0e-3;
      pre = daskr_ilu_preconditioner(&o);
      break;
   }
#ifdef WITH_SUPERLU
   case SUPERLU: {
      int *colptr, *rowind;
      pattern(p, &colptr, &rowind);
      ls = daskr_superlu_solver(p->neq, colptr, rowind, p->kind == BAND ? sparse_jac : NULL);
      free(colptr);
      free(rowind);
      return ls;
   }
#endif
   default: return NULL;
   }
   ls = daskr_krylov_solver(pre, NULL);
   daskr_preconditioner_destroy(pre);
   return ls;
}

/* Integrates; returns the time in seconds, or a negative value after an error (`*code`). */
static double integrate(problem *p, int which, double tol, double *y, daskr_statistics *st,
                        int *code)
{
   daskr_solver *s = daskr_create();
   daskr_linear_solver *ls = make_solver(p, which);
   daskr_config config;
   double *ydot = get((size_t)p->neq, sizeof *ydot);
   int *alg = get((size_t)p->neq, sizeof *alg);
   double t, start;

   initial(p, y, ydot);
   for (int k = 0; k < p->neq; k++) alg[k] = algebraic(p, k);
   daskr_config_defaults(&config, sizeof config);
   config.ntol = 1;
   config.rtol = &tol;
   config.atol = &tol;
   config.max_steps = 100000;
   if (p->kind == WEB) {
      config.initial_conditions = DASKR_IC_ALGEBRAIC;
      config.algebraic = alg;
   }
   start = now();
   *code = daskr_initialize(s, res, p->neq, &config, NULL, 0, ls, p);
   if (*code >= 0) *code = daskr_start(s, 0.0, y, ydot);
   if (*code >= 0) *code = daskr_solve(s, p->tend, NULL, &t, y, ydot, NULL);
   start = now() - start;
   if (*code >= 0) *code = daskr_get_statistics(s, st, sizeof *st);
   daskr_destroy(s);
   daskr_linear_solver_destroy(ls);
   free(ydot);
   free(alg);
   return *code < 0 ? -1.0 : start;
}

/* ---- Cases -------------------------------------------------------------------------------- */

typedef struct {
   enum kind kind;
   int sizes[8];     /* ends with 0 */
   int solvers[8];   /* ends with -1 */
   int reference;    /* solver of the reference solution */
} experiment;

static const experiment experiments[] = {
   {FULL, {10, 20, 50, 100, 200, 400, 800, 0}, {0, 1, -1}, 0},
   {FULLFD, {10, 20, 50, 100, 200, 400, 0}, {0, 1, -1}, 0},
   {BAND, {1, 5, 10, 20, 50, 100, 0}, {2, 3, 4, SUPERLU, -1}, 2},
   {HEAT2D, {10, 20, 40, 80, 160, 0}, {2, 3, 4, SUPERLU, 5, 6, 7, -1}, 4},
   {HEAT3D, {8, 12, 16, 24, 0}, {2, 3, 4, SUPERLU, 5, 6, 7, -1}, 4},
   {WEB, {10, 20, 40, 80, 0}, {2, 3, 4, SUPERLU, 5, 6, 7, -1}, 4},
};

int main(int argc, char **argv)
{
   /* A solver that needs more time than this is not tried with larger sizes */
   const double limit = argc > 1 ? atof(argv[1]) : 10.0;
   const char *only = argc > 2 ? argv[2] : "";

   printf("problem,n,neq,half_bandwidth,solver,seconds,steps,matrices,residuals,iterations,"
          "error\n");
   for (size_t e = 0; e < sizeof experiments / sizeof experiments[0]; e++) {
      const experiment *x = &experiments[e];
      double last[NSOLVERS] = {0.0};

      if (*only != '\0' && strcmp(only, kind_names[x->kind]) != 0) continue;
      for (int i = 0; x->sizes[i] != 0; i++) {
         problem *p = create(x->kind, x->sizes[i]);
         double *yref = get((size_t)p->neq, sizeof *yref);
         double *y = get((size_t)p->neq, sizeof *y);
         daskr_statistics st;
         int code;

         if (integrate(p, x->reference, 1.0e-9, yref, &st, &code) < 0.0) {
            fprintf(stderr, "%s %d: no reference (%d)\n", kind_names[p->kind], p->n, code);
            return 1;
         }
         for (int k = 0; x->solvers[k] >= 0; k++) {
            const int which = x->solvers[k];
            double best = 1e30, total = 0.0, error = 0.0;

#ifndef WITH_SUPERLU
            if (which == SUPERLU) continue;
#endif
            if (last[which] > limit) continue;
            /* The best of several runs: at least 3 runs and 0.2 s */
            for (int r = 0; r < 200 && (r < 3 || total < 0.2) && total < limit; r++) {
               const double t = integrate(p, which, 1.0e-5, y, &st, &code);
               if (t < 0.0) {
                  best = -1.0;
                  break;
               }
               total += t;
               if (t < best) best = t;
            }
            if (best < 0.0) {
               printf("%s,%d,%d,%d,\"%s\",failed (%d),,,,,\n", kind_names[p->kind], p->n, p->neq,
                      p->band, solver_names[which], code);
               last[which] = 1e30;
               continue;
            }
            last[which] = best;
            for (int j = 0; j < p->neq; j++)
               error = fmax(error, fabs(y[j] - yref[j]) / (1.0 + fabs(yref[j])));
            printf("%s,%d,%d,%d,\"%s\",%.3e,%ld,%ld,%ld,%ld,%.1e\n", kind_names[p->kind], p->n,
                   p->neq, p->band, solver_names[which], best, (long)st.nst, (long)st.nje,
                   (long)(st.nre + st.nre_precond), (long)st.nli, error);
            fflush(stdout);
         }
         free(yref);
         free(y);
         free(p->a);
         free(p);
      }
   }
   return 0;
}
