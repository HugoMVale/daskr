/* 2D heat equation on the unit square, as a DAE (benchmark problem "heat").
 *
 * Sources: daskr example/example_heat.f90 (DASKR dheat.f) and SUNDIALS IDA
 * idaHeat2D_bnd.c, idaHeat2D_kry.c
 * (Brown, Hindmarsh, Petzold, SIAM J. Sci. Comput. 15 (1994)).
 *
 *    u_t = u_xx + u_yy,  0 < x, y < 1,  u = 0 on the boundary,
 *    u(x, y, 0) = 16 x (1 - x) y (1 - y).
 *
 * Grid: M x M points including the boundary (M = n), dx = 1/(M - 1), unknown ordering
 * index = i + M j (i: x, j: y). Interior points: the ODE
 * u'_ij = coeff (u_i-1,j + u_i+1,j + u_i,j-1 + u_i,j+1 - 4 u_ij),
 * coeff = 1/dx^2. Boundary points: the algebraic equation
 * u_ij = 0 (index-1 DAE). This is the formulation of idaHeat2D_*.c; example_heat.f90 uses
 * M + 2 points per direction (M interior points), so its M = 10 is our n = 12.
 *
 * Preconditioner: the diagonal one of idaHeat2D_kry.c: P = diag(J), i.e. cj + 4 coeff at
 * interior points and 1 at boundary points (the boundary rows have no u' term).
 *
 * Reference: the semi-discrete system is linear with constant coefficients. The interior
 * block of the Dirichlet Laplacian is a Kronecker sum of the 1D matrices, whose
 * orthonormal eigenvectors are phi_k(i) = sqrt(2/(M-1)) sin(k pi i/(M-1)) with
 * eigenvalues
 * -4 coeff sin^2(k pi/(2 (M-1))), k = 1..M-2. The initial values are separable, so
 *    u_ij(t) = 16 sum_kl a_k a_l exp((lam_k + lam_l) t) phi_k(i) phi_l(j),
 *    a_k = sum_i phi_k(i) x_i (1 - x_i),
 * which is the exact solution of the ODE (hence the error measured against it is the one
 * of the time integration only). Cost O(M^3). */
#include "bench_problem.h"

#include <math.h>
#include <stdlib.h>

typedef struct {
   int m;          /* points per direction, including the boundary */
   double dx;      /* mesh spacing 1/(m - 1) */
   double coeff;   /* 1/dx^2 */
   double *pp;     /* inverse of the diagonal of the iteration matrix (m*m) */
} heat_ctx;

static void *heat_create(int n)
{
   heat_ctx *c = malloc(sizeof *c);
   if (c == NULL) return NULL;
   c->m = n < 3 ? 3 : n;
   c->dx = 1.0 / (c->m - 1);
   c->coeff = 1.0 / (c->dx * c->dx);
   c->pp = calloc((size_t)c->m * c->m, sizeof *c->pp);
   if (c->pp == NULL) {
      free(c);
      return NULL;
   }
   return c;
}

static void heat_destroy(void *ctx)
{
   heat_ctx *c = ctx;
   if (c != NULL) free(c->pp);
   free(c);
}

static int heat_neq(const void *ctx)
{
   const heat_ctx *c = ctx;
   return c->m * c->m;
}

/* Interior point (not on the boundary)? */
static int is_interior(int m, int i, int j)
{
   return i > 0 && i < m - 1 && j > 0 && j < m - 1;
}

static void heat_initial(void *ctx, double *y0, double *ydot0)
{
   const heat_ctx *c = ctx;
   const int m = c->m;
   for (int j = 0; j < m; j++) {
      for (int i = 0; i < m; i++) {
         const double x = c->dx * i, y = c->dx * j;
         y0[i + m * j] = 16.0 * x * (1.0 - x) * y * (1.0 - y);
         ydot0[i + m * j] = 0.0;
      }
   }
   /* Consistent derivative at interior points: u' = coeff * Laplacian(u). */
   for (int j = 1; j < m - 1; j++) {
      for (int i = 1; i < m - 1; i++) {
         const int k = i + m * j;
         ydot0[k] = c->coeff * (y0[k - 1] + y0[k + 1] + y0[k - m] + y0[k + m] -
                                4.0 * y0[k]);
      }
   }
}

static void heat_algebraic(void *ctx, int *alg)
{
   const heat_ctx *c = ctx;
   for (int j = 0; j < c->m; j++)
      for (int i = 0; i < c->m; i++) alg[i + c->m * j] = !is_interior(c->m, i, j);
}

static int heat_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   const heat_ctx *c = ctx;
   const int m = c->m;
   (void)t;
   for (int k = 0; k < m * m; k++) r[k] = y[k]; /* boundary equations u = 0 */
   for (int j = 1; j < m - 1; j++) {
      for (int i = 1; i < m - 1; i++) {
         const int k = i + m * j;
         const double dif1 = y[k - 1] + y[k + 1] - 2.0 * y[k];
         const double dif2 = y[k - m] + y[k + m] - 2.0 * y[k];
         r[k] = ydot[k] - c->coeff * (dif1 + dif2);
      }
   }
   return 0;
}

/* Band Jacobian, ml = mu = m, ld = 2 m + 1; element (row, col) at
   (row - col + m) + col*ld. The half-bandwidth is that of the instance (m = n): see
   heat_bandwidth. */
static int heat_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                    double *J)
{
   const heat_ctx *c = ctx;
   const int m = c->m, ld = 2 * m + 1;
   (void)t; (void)y; (void)ydot;
   for (int j = 0; j < m; j++) {
      for (int i = 0; i < m; i++) {
         const int k = i + m * j;
         if (!is_interior(m, i, j)) {
            J[m + k * ld] = 1.0;
            continue;
         }
         J[m + k * ld] = cj + 4.0 * c->coeff;
         /* Rows k, columns k -/+ 1 and k -/+ m. */
         J[(k - (k - 1) + m) + (k - 1) * ld] = -c->coeff;
         J[(k - (k + 1) + m) + (k + 1) * ld] = -c->coeff;
         J[(k - (k - m) + m) + (k - m) * ld] = -c->coeff;
         J[(k - (k + m) + m) + (k + m) * ld] = -c->coeff;
      }
   }
   return 0;
}

static int heat_psetup(void *ctx, double t, const double *y, const double *ydot,
                       const double *r, double cj)
{
   heat_ctx *c = ctx;
   const int m = c->m;
   (void)t; (void)y; (void)ydot; (void)r;
   for (int j = 0; j < m; j++)
      for (int i = 0; i < m; i++)
         c->pp[i + m * j] = is_interior(m, i, j) ? 1.0 / (cj + 4.0 * c->coeff) : 1.0;
   return 0;
}

static int heat_psolve(void *ctx, double t, const double *y, const double *ydot,
                       const double *r, double cj, double *b)
{
   const heat_ctx *c = ctx;
   (void)t; (void)y; (void)ydot; (void)r; (void)cj;
   for (int k = 0; k < c->m * c->m; k++) b[k] *= c->pp[k];
   return 0;
}

/* Exact solution of the semi-discrete ODE at time t (boundary: 0). */
static int heat_exact_impl(const heat_ctx *c, double t, double *y)
{
   const int m = c->m, nin = m - 2;
   const double pi = 4.0 * atan(1.0), s = sqrt(2.0 / (m - 1));
   double *phi = malloc((size_t)nin * nin * sizeof *phi); /* phi[(k-1) + nin*(i-1)] */
   double *a = malloc((size_t)nin * sizeof *a);
   double *lam = malloc((size_t)nin * sizeof *lam);
   double *v = malloc((size_t)nin * nin * sizeof *v);     /* v[(i-1) + nin*(l-1)] */
   if (!phi || !a || !lam || !v) {
      free(phi); free(a); free(lam); free(v);
      return 1;
   }
   for (int k = 1; k <= nin; k++) {
      const double sk = sin(0.5 * k * pi / (m - 1));
      lam[k - 1] = -4.0 * c->coeff * sk * sk;
      a[k - 1] = 0.0;
      for (int i = 1; i <= nin; i++) {
         const double x = c->dx * i;
         phi[(k - 1) + nin * (i - 1)] = s * sin(k * pi * i / (m - 1));
         a[k - 1] += phi[(k - 1) + nin * (i - 1)] * x * (1.0 - x);
      }
   }
   /* v(i, l) = sum_k phi_k(i) w_kl, w_kl = 16 a_k a_l exp((lam_k + lam_l) t). */
   for (int l = 1; l <= nin; l++) {
      for (int i = 1; i <= nin; i++) {
         double sum = 0.0;
         for (int k = 1; k <= nin; k++)
            sum += phi[(k - 1) + nin * (i - 1)] * 16.0 * a[k - 1] * a[l - 1] *
                   exp((lam[k - 1] + lam[l - 1]) * t);
         v[(i - 1) + nin * (l - 1)] = sum;
      }
   }
   for (int k = 0; k < m * m; k++) y[k] = 0.0;
   for (int j = 1; j <= nin; j++) {
      for (int i = 1; i <= nin; i++) {
         double sum = 0.0;
         for (int l = 1; l <= nin; l++)
            sum += v[(i - 1) + nin * (l - 1)] * phi[(l - 1) + nin * (j - 1)];
         y[i + m * j] = sum;
      }
   }
   free(phi); free(a); free(lam); free(v);
   return 0;
}

/* Non-static for the test of the problem (check_group_c.c). */
int bench_heat_exact(void *ctx, double t, double *y)
{
   return heat_exact_impl(ctx, t, y);
}

static int heat_reference(void *ctx, double *yref)
{
   return heat_exact_impl(ctx, 10.24, yref);
}

static int heat_reference_at(void *ctx, double t, double *y)
{
   return heat_exact_impl(ctx, t, y);
}

static double heat_output(void *ctx, int k)
{
   (void)ctx;
   return 0.01 * ldexp(1.0, k); /* 0.01 * 2^k, k = 0..10: the last is 10.24 */
}

static void heat_bandwidth(const void *ctx, int *ml, int *mu)
{
   *ml = *mu = ((const heat_ctx *)ctx)->m;
}

const bench_problem bench_problem_heat = {
   .name = "heat",
   .description = "2D heat equation, central differences, algebraic Dirichlet boundary",
   .neq = 0,
   .create = heat_create,
   .destroy = heat_destroy,
   .get_neq = heat_neq,
   .default_n = 10,
   .index = 1,
   .t0 = 0.0,
   .tend = 10.24,
   .initial = heat_initial,
   .algebraic = heat_algebraic,
   .exclude_algebraic = 0,
   .atol_scale = NULL,
   .res = heat_res,
   .jac = heat_jac,
   /* The band width is m = n (heat_bandwidth); these are the values of the default n. */
   .ml = 10,
   .mu = 10,
   .bandwidth = heat_bandwidth,
   .psetup = heat_psetup,
   .psolve = heat_psolve,
   .nroots = 0,
   .roots = NULL,
   .nonnegative = NULL,
   .reference = heat_reference,
   .reference_at = heat_reference_at,
   .nout = 11,
   .output = heat_output,
};
