/* Mass-action chemical kinetics, shared by the problems pollu and emep: a system is a
 * table of reactions, from which the right-hand side and its exact Jacobian are
 * evaluated. */
#ifndef MASS_ACTION_H
#define MASS_ACTION_H

#define MA_MAX_TERMS 10

/* Reaction with rate v = k[rate] * y[a] * y[b] (b = 0: first order, v = k[rate] * y[a]).
 * It adds coef * v to the derivative of each species listed in `term`, which ends at the
 * first species 0. Species are numbered from 1, as in the Test Set. */
typedef struct {
   short rate, a, b;
   struct { short species; double coef; } term[MA_MAX_TERMS];
} ma_reaction;

/* f += contributions of n reactions. */
static inline void ma_rhs(const ma_reaction *re, int n, const double *k, const double *y,
                          double *f)
{
   for (int m = 0; m < n; m++, re++) {
      const double v = k[re->rate] * y[re->a - 1] * (re->b ? y[re->b - 1] : 1.0);
      for (int p = 0; p < MA_MAX_TERMS && re->term[p].species; p++)
         f[re->term[p].species - 1] += re->term[p].coef * v;
   }
}

/* J -= df/dy, dense column-major with leading dimension neq. */
static inline void ma_sub_jac(const ma_reaction *re, int n, const double *k,
                              const double *y, int neq, double *J)
{
   for (int m = 0; m < n; m++, re++) {
      const double va = k[re->rate] * (re->b ? y[re->b - 1] : 1.0);
      const double vb = re->b ? k[re->rate] * y[re->a - 1] : 0.0;
      for (int p = 0; p < MA_MAX_TERMS && re->term[p].species; p++) {
         const int i = re->term[p].species - 1;
         J[i + (re->a - 1) * neq] -= re->term[p].coef * va;
         if (re->b) J[i + (re->b - 1) * neq] -= re->term[p].coef * vb;
      }
   }
}

#endif /* MASS_ACTION_H */
