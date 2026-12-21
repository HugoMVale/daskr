/* Predator-prey food web with diffusion on the unit square (benchmark problem "foodweb").
 *
 * Sources: daskr example/example_web.f90 (DASKR dweb.f) and SUNDIALS IDA
 * idaFoodWeb_bnd.c, idaFoodWeb_kry.c
 * (Brown, Hindmarsh, Petzold, SIAM J. Sci. Comput. 15 (1994)).
 *
 * Species c^1..c^ns, ns = 2 np; here np = 1 (one prey c^1, one predator c^2) on an
 * n x n grid, dx = dy = 1/(n - 1), homogeneous Neumann conditions (mirrored neighbors):
 *    prey:      c^1_t = d_1 (c^1_xx + c^1_yy) + R_1(x, y, c)
 *    predators: 0     = d_2 (c^2_xx + c^2_yy) + R_2(x, y, c)
 *    R_i = c^i (b_i fac(x, y) + sum_j a_ij c^j),  fac = 1 + alpha x y +
 *          beta sin(4 pi x) sin(4 pi y),  b = (1, -1),
 *    a = [-aa, -gg; ee, -aa],  d = (1, 0.05).
 * The residual is c'_i - f_i for the prey and -f_i for the predator (index 1).
 * Constants (aa, ee, gg, alpha, beta, d) are those of example_web.f90 (beta = 300); the
 * default grid is 20 x 20 as in dweb.f and the IDA examples (example_web.f90 uses 40).
 * Unknown ordering: c(i, jx, jy) at i + ns (jx + n jy).
 *
 * Initial values: prey 10 + (16 x (1-x) y (1-y))^2, ydot of the prey from the equations,
 * ydot of the predators 0. The examples start the predators at a flat 1e5 and let the
 * solver compute the consistent values (internal IC calculation / IDACalcIC); here the
 * predators are computed at t0 for the given prey by Newton's method on the algebraic
 * equations. These couple neighboring points through the predator diffusion, so the
 * Newton system is not point-wise: it is sparse with half-bandwidth n and is solved with
 * a band LU without pivoting (the matrix is diagonally dominant). Start: the
 * diffusion-free
 * root c2 = (ee c1 - b fac)/aa.
 *
 * Band Jacobian: ml = mu = ns n (as in idaFoodWeb_bnd).
 *
 * Preconditioner (idaFoodWeb_kry.c, = daskr's rbd_preconditioner, the reaction-only
 * factor P_R = cj I_d - dR/dc, jpre = 1): one ns x ns block per grid point, by finite
 * differences of the rates, LU-factored. Differences: the examples scale the increment
 * with the error weights (and h c'); the benchmark interface gives neither, so the
 * increment is sqrt(eps) max(|c_j|, 1). daskr's example default is jpre = 3 (a
 * Gauss-Seidel spatial factor times P_R), not used here.
 *
 * Reference: none (computed later with the solvers at tight tolerance). */
#include "bench_problem.h"

#include <math.h>
#include <stdlib.h>

#define NS 2 /* species: np = 1 prey and np = 1 predator */

#define AA 1.0
#define EE 1.0e4
#define GG 0.5e-6
#define BB 1.0
#define DPREY 1.0
#define DPRED 0.05
#define ALPHA 50.0
#define BETA 300.0

typedef struct {
   int n;           /* grid points per direction */
   double dx;       /* 1/(n - 1) */
   double *blocks;  /* LU factors of the preconditioner blocks, NS*NS per point */
   int *pivots;     /* NS per point */
} web_ctx;

static double fourpi(void) { return 16.0 * atan(1.0); }

static void *web_create(int n)
{
   web_ctx *c = malloc(sizeof *c);
   if (c == NULL) return NULL;
   c->n = n < 2 ? 2 : n;
   c->dx = 1.0 / (c->n - 1);
   c->blocks = calloc((size_t)NS * NS * c->n * c->n, sizeof *c->blocks);
   c->pivots = calloc((size_t)NS * c->n * c->n, sizeof *c->pivots);
   if (c->blocks == NULL || c->pivots == NULL) {
      free(c->blocks);
      free(c->pivots);
      free(c);
      return NULL;
   }
   return c;
}

static void web_destroy(void *ctx)
{
   web_ctx *c = ctx;
   if (c != NULL) {
      free(c->blocks);
      free(c->pivots);
   }
   free(c);
}

static int web_neq(const void *ctx)
{
   const web_ctx *c = ctx;
   return NS * c->n * c->n;
}

/* Growth factor of the rates at (x, y). */
static double growth(double x, double y)
{
   return 1.0 + ALPHA * x * y + BETA * sin(fourpi() * x) * sin(fourpi() * y);
}

/* Reaction rates R (NS values) at a point, for the species values cxy. */
static void rates(double fac, const double *cxy, double *r)
{
   r[0] = cxy[0] * (BB * fac - AA * cxy[0] - GG * cxy[1]);
   r[1] = cxy[1] * (-BB * fac + EE * cxy[0] - AA * cxy[1]);
}

/* Mirrored neighbors: indices of the left/right (x) or lower/upper (y) points. */
static void mirror(int n, int j, int *lo, int *hi)
{
   *lo = j == 0 ? j + 1 : j - 1;
   *hi = j == n - 1 ? j - 1 : j + 1;
}

/* f = right-hand sides of all equations (diffusion + reaction). */
static void web_f(const web_ctx *c, const double *y, double *f)
{
   const int n = c->n;
   const double cox[NS] = {DPREY / (c->dx * c->dx), DPRED / (c->dx * c->dx)};
   for (int jy = 0; jy < n; jy++) {
      int jyl, jyu;
      mirror(n, jy, &jyl, &jyu);
      for (int jx = 0; jx < n; jx++) {
         int jxl, jxu;
         double r[NS];
         const int loc = NS * (jx + n * jy);
         mirror(n, jx, &jxl, &jxu);
         rates(growth(jx * c->dx, jy * c->dx), y + loc, r);
         for (int i = 0; i < NS; i++) {
            const double yc = y[loc + i];
            const double sx = y[NS * (jxu + n * jy) + i] + y[NS * (jxl + n * jy) + i];
            const double sy = y[NS * (jx + n * jyu) + i] + y[NS * (jx + n * jyl) + i];
            f[loc + i] = cox[i] * (sx + sy - 4.0 * yc) + r[i];
         }
      }
   }
}

static int web_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   const web_ctx *c = ctx;
   const int np = c->n * c->n;
   (void)t;
   web_f(c, y, r);
   for (int p = 0; p < np; p++) {
      r[NS * p] = ydot[NS * p] - r[NS * p]; /* prey: differential */
      r[NS * p + 1] = -r[NS * p + 1];       /* predator: algebraic */
   }
   return 0;
}

/* Jacobian entry accumulation in canonical band storage (ml = mu = bw). */
static void jadd(double *J, int bw, int row, int col, double v)
{
   J[(row - col + bw) + (size_t)col * (2 * bw + 1)] += v;
}

static int web_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                   double *J)
{
   const web_ctx *c = ctx;
   const int n = c->n, bw = NS * n;
   const double cox[NS] = {DPREY / (c->dx * c->dx), DPRED / (c->dx * c->dx)};
   const double a[NS][NS] = {{-AA, -GG}, {EE, -AA}};
   (void)t; (void)ydot;
   for (int jy = 0; jy < n; jy++) {
      int jyl, jyu;
      mirror(n, jy, &jyl, &jyu);
      for (int jx = 0; jx < n; jx++) {
         int jxl, jxu;
         const int loc = NS * (jx + n * jy);
         const double fac = growth(jx * c->dx, jy * c->dx);
         const double *cc = y + loc;
         /* dR/dc at this point: R_i = c_i (b_i fac + sum_j a_ij c_j). */
         double dr[NS][NS];
         mirror(n, jx, &jxl, &jxu);
         for (int i = 0; i < NS; i++) {
            const double bi = i == 0 ? BB : -BB;
            double s = bi * fac;
            for (int j = 0; j < NS; j++) s += a[i][j] * cc[j];
            for (int k = 0; k < NS; k++) dr[i][k] = cc[i] * a[i][k];
            dr[i][i] += s;
         }
         for (int i = 0; i < NS; i++) {
            /* J = dG/dc = -df/dc for both kinds of components. */
            const int row = loc + i;
            jadd(J, bw, row, row, 4.0 * cox[i]);
            jadd(J, bw, row, NS * (jxu + n * jy) + i, -cox[i]);
            jadd(J, bw, row, NS * (jxl + n * jy) + i, -cox[i]);
            jadd(J, bw, row, NS * (jx + n * jyu) + i, -cox[i]);
            jadd(J, bw, row, NS * (jx + n * jyl) + i, -cox[i]);
            for (int k = 0; k < NS; k++) jadd(J, bw, row, loc + k, -dr[i][k]);
         }
         jadd(J, bw, loc, loc, cj); /* d(c'_prey)/dc' */
      }
   }
   return 0;
}

/* Consistent initial values: see the header comment. */

/* Band LU without pivoting (half-bandwidth kl = ku = bw) of an N x N matrix in canonical
   band storage, ld = 2 bw + 1; and the solve with its factors. */
static int band_lu(int N, int bw, double *A)
{
   const int ld = 2 * bw + 1;
   for (int k = 0; k < N; k++) {
      const double piv = A[bw + (size_t)k * ld];
      const int iend = k + bw < N ? k + bw : N - 1;
      if (piv == 0.0) return 1;
      for (int i = k + 1; i <= iend; i++) {
         const double m = A[(i - k + bw) + (size_t)k * ld] / piv;
         A[(i - k + bw) + (size_t)k * ld] = m;
         for (int j = k + 1; j <= iend; j++)
            A[(i - j + bw) + (size_t)j * ld] -= m * A[(k - j + bw) + (size_t)j * ld];
      }
   }
   return 0;
}

static void band_solve(int N, int bw, const double *A, double *b)
{
   const int ld = 2 * bw + 1;
   for (int k = 0; k < N; k++) {
      const int iend = k + bw < N ? k + bw : N - 1;
      for (int i = k + 1; i <= iend; i++) b[i] -= A[(i - k + bw) + (size_t)k * ld] * b[k];
   }
   for (int k = N - 1; k >= 0; k--) {
      const int jend = k + bw < N ? k + bw : N - 1;
      for (int j = k + 1; j <= jend; j++) b[k] -= A[(k - j + bw) + (size_t)j * ld] * b[j];
      b[k] /= A[bw + (size_t)k * ld];
   }
}

/* Newton iteration for the predators c2 (prey fixed in y): F2(c2) = 0 at all points.
   Returns 0 on success. */
static int solve_predators(const web_ctx *c, double *y)
{
   const int n = c->n, N = n * n, bw = n, ld = 2 * bw + 1;
   const double dpr = DPRED / (c->dx * c->dx);
   double *J = malloc((size_t)ld * N * sizeof *J);
   double *f = malloc((size_t)NS * N * sizeof *f);
   double *d = malloc((size_t)N * sizeof *d);
   int status = 1;
   if (J == NULL || f == NULL || d == NULL) goto done;

   for (int jy = 0; jy < n; jy++)
      for (int jx = 0; jx < n; jx++) {
         const int p = jx + n * jy;
         y[NS * p + 1] = (EE * y[NS * p] - BB * growth(jx * c->dx, jy * c->dx)) / AA;
      }

   for (int it = 0; it < 50; it++) {
      double dmax = 0.0, ymax = 0.0;
      web_f(c, y, f);
      for (size_t k = 0; k < (size_t)ld * N; k++) J[k] = 0.0;
      for (int jy = 0; jy < n; jy++) {
         int jyl, jyu;
         mirror(n, jy, &jyl, &jyu);
         for (int jx = 0; jx < n; jx++) {
            int jxl, jxu;
            const int p = jx + n * jy;
            const double fac = growth(jx * c->dx, jy * c->dx);
            const double c1 = y[NS * p], c2 = y[NS * p + 1];
            mirror(n, jx, &jxl, &jxu);
            /* dF2/dc2 = d2 (Laplacian) + dR2/dc2, dR2/dc2 = -b fac + ee c1 - 2 aa c2 */
            J[bw + (size_t)p * ld] += -4.0 * dpr - BB * fac + EE * c1 - 2.0 * AA * c2;
            /* Row p, column q: element (p - q + bw) + q ld. */
            J[(p - (jxu + n * jy) + bw) + (size_t)(jxu + n * jy) * ld] += dpr;
            J[(p - (jxl + n * jy) + bw) + (size_t)(jxl + n * jy) * ld] += dpr;
            J[(p - (jx + n * jyu) + bw) + (size_t)(jx + n * jyu) * ld] += dpr;
            J[(p - (jx + n * jyl) + bw) + (size_t)(jx + n * jyl) * ld] += dpr;
            d[p] = -f[NS * p + 1];
         }
      }
      if (band_lu(N, bw, J) != 0) goto done;
      band_solve(N, bw, J, d);
      for (int p = 0; p < N; p++) {
         y[NS * p + 1] += d[p];
         if (fabs(d[p]) > dmax) dmax = fabs(d[p]);
         if (fabs(y[NS * p + 1]) > ymax) ymax = fabs(y[NS * p + 1]);
      }
      if (dmax <= 1e-14 * ymax) {
         status = 0;
         break;
      }
   }
done:
   free(J); free(f); free(d);
   return status;
}

static void web_initial(void *ctx, double *y0, double *ydot0)
{
   const web_ctx *c = ctx;
   const int n = c->n, np = n * n;
   for (int jy = 0; jy < n; jy++) {
      const double yy = jy * c->dx;
      for (int jx = 0; jx < n; jx++) {
         const double xx = jx * c->dx;
         double xyf = 16.0 * xx * (1.0 - xx) * yy * (1.0 - yy);
         y0[NS * (jx + n * jy)] = 10.0 + xyf * xyf;
         y0[NS * (jx + n * jy) + 1] = 1.0e5;
      }
   }
   solve_predators(c, y0);
   web_f(c, y0, ydot0);
   for (int p = 0; p < np; p++) ydot0[NS * p + 1] = 0.0;
}

static void web_algebraic(void *ctx, int *alg)
{
   const web_ctx *c = ctx;
   for (int p = 0; p < c->n * c->n; p++) {
      alg[NS * p] = 0;
      alg[NS * p + 1] = 1;
   }
}

/* Dense LU with partial pivoting of an NS x NS column-major block; 0 on success. */
static int small_lu(double *A, int *piv)
{
   for (int k = 0; k < NS; k++) {
      int p = k;
      for (int i = k + 1; i < NS; i++)
         if (fabs(A[i + NS * k]) > fabs(A[p + NS * k])) p = i;
      piv[k] = p;
      if (A[p + NS * k] == 0.0) return 1;
      if (p != k)
         for (int j = 0; j < NS; j++) {
            const double tmp = A[k + NS * j];
            A[k + NS * j] = A[p + NS * j];
            A[p + NS * j] = tmp;
         }
      for (int i = k + 1; i < NS; i++) {
         A[i + NS * k] /= A[k + NS * k];
         for (int j = k + 1; j < NS; j++) A[i + NS * j] -= A[i + NS * k] * A[k + NS * j];
      }
   }
   return 0;
}

static void small_solve(const double *A, const int *piv, double *b)
{
   for (int k = 0; k < NS; k++) {
      const double tmp = b[k];
      b[k] = b[piv[k]];
      b[piv[k]] = tmp;
      for (int i = k + 1; i < NS; i++) b[i] -= A[i + NS * k] * b[k];
   }
   for (int k = NS - 1; k >= 0; k--) {
      for (int j = k + 1; j < NS; j++) b[k] -= A[k + NS * j] * b[j];
      b[k] /= A[k + NS * k];
   }
}

/* Block-diagonal preconditioner: P = cj I_d - dR/dc, per point, by finite differences. */
static int web_psetup(void *ctx, double t, const double *y, const double *ydot,
                      const double *r, double cj)
{
   web_ctx *c = ctx;
   const int n = c->n;
   const double sqru = sqrt(2.220446049250313e-16);
   (void)t; (void)ydot; (void)r;
   for (int jy = 0; jy < n; jy++) {
      for (int jx = 0; jx < n; jx++) {
         const int p = jx + n * jy;
         const double fac = growth(jx * c->dx, jy * c->dx);
         double cxy[NS], r0[NS], r1[NS];
         double *P = c->blocks + (size_t)NS * NS * p;
         for (int i = 0; i < NS; i++) cxy[i] = y[NS * p + i];
         rates(fac, cxy, r0);
         for (int js = 0; js < NS; js++) {
            const double inc = sqru * fmax(fabs(cxy[js]), 1.0);
            const double save = cxy[js];
            cxy[js] += inc;
            rates(fac, cxy, r1);
            for (int is = 0; is < NS; is++) P[is + NS * js] = -(r1[is] - r0[is]) / inc;
            cxy[js] = save;
         }
         P[0] += cj; /* prey: the only differential component (np = 1) */
         if (small_lu(P, c->pivots + (size_t)NS * p) != 0) return 1;
      }
   }
   return 0;
}

static int web_psolve(void *ctx, double t, const double *y, const double *ydot,
                      const double *r, double cj, double *b)
{
   const web_ctx *c = ctx;
   (void)t; (void)y; (void)ydot; (void)r; (void)cj;
   for (int p = 0; p < c->n * c->n; p++)
      small_solve(c->blocks + (size_t)NS * NS * p, c->pivots + (size_t)NS * p,
                  b + NS * p);
   return 0;
}

static int web_reference(void *ctx, double *yref)
{
   (void)ctx; (void)yref;
   return 1;
}

/* Output times of example_web.f90: 1e-8, 1e-7, ..., 1e-1, 1, 2, ..., 10 (18 in all). */
static double web_output(void *ctx, int k)
{
   (void)ctx;
   return k < 8 ? pow(10.0, k - 8) : (double)(k - 7);
}

static void web_bandwidth(const void *ctx, int *ml, int *mu)
{
   *ml = *mu = NS * ((const web_ctx *)ctx)->n;
}

const bench_problem bench_problem_foodweb = {
   .name = "foodweb",
   .description = "predator-prey food web with diffusion on a 2D grid (index 1)",
   .neq = 0,
   .create = web_create,
   .destroy = web_destroy,
   .get_neq = web_neq,
   .default_n = 20,
   .index = 1,
   .t0 = 0.0,
   .tend = 10.0,
   .initial = web_initial,
   .algebraic = web_algebraic,
   .exclude_algebraic = 0,
   .atol_scale = NULL,
   .res = web_res,
   .jac = web_jac,
   /* The band width is ns n (web_bandwidth); these are the values of the default n. */
   .ml = 40,
   .mu = 40,
   .bandwidth = web_bandwidth,
   .psetup = web_psetup,
   .psolve = web_psolve,
   .nroots = 0,
   .roots = NULL,
   .nonnegative = NULL,
   .reference = web_reference,
   .nout = 18,
   .output = web_output,
};
