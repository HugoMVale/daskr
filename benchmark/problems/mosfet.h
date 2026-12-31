/* MOSFET circuits, shared by the problems nand and tba.
 *
 * Both circuits of the Test Set are networks of one n-channel transistor model (Shichman
 * and Hodges) with four internal nodes, at consecutive components n .. n+3 of the vector
 * of node potentials:
 *    n    behind the source resistance RGS        n+2  bulk side of the source junction
 *    n+1  behind the drain resistance RGD         n+3  bulk side of the drain junction
 * and the terminals source, drain and gate. The Test Set writes out the current balance
 * of every node; here a circuit is a list of transistors, and each one adds its
 * contribution.
 *
 * Terminals: a node number >= 1 (numbers of the Test Set), or GROUND, SUPPLY (= vdd), or
 * INPUT(k), the k-th input signal, k = 0, 1, ... (gates only). */
#ifndef MOSFET_H
#define MOSFET_H

#include <math.h>

#define GROUND 0
#define SUPPLY (-1)
#define INPUT(k) (-2 - (k))

typedef struct {
   double vt0, gamma, phi;   /* threshold voltage model */
   double beta_fwd;          /* gain for Uds > 0 */
   double beta_rev;          /* gain for Uds < 0 */
} mos_type;

typedef struct {
   double rgs, rgd, rbs, rbd;    /* resistances */
   double cgs, cgd, cbd;         /* capacitances (cbd: junction at zero voltage) */
   double delta, curis, vth;     /* channel modulation, junction current and voltage */
   double vdd, vbb;              /* supply and bulk voltages */
   const mos_type *types;
} mos_params;

typedef struct { int n, source, drain, gate, type; } mos_device;

/* Drain current for Uds = u, controlled by Ugs = ug and Ubs = ub, u >= 0. For Uds < 0
   source and drain change roles. d: derivatives with respect to (u, ug, ub). Returns 1 if
   the threshold voltage is not defined. */
static inline int mos_channel(const mos_type *m, double beta, double delta, double u,
                              double ug, double ub, double *cur, double d[3])
{
   const double s = m->phi - ub;
   double root, v, dv;
   *cur = d[0] = d[1] = d[2] = 0.0;
   if (s < 0.0) return 1;
   root = sqrt(s);
   v = ug - m->vt0 - m->gamma * (root - sqrt(m->phi));   /* gate overdrive */
   if (v <= 0.0) return 0;
   dv = s > 0.0 ? 0.5 * m->gamma / root : 0.0;           /* dv/dub */
   if (v <= u) {                                         /* saturation */
      *cur = beta * v * v * (1.0 + delta * u);
      d[0] = beta * v * v * delta;
      d[1] = 2.0 * beta * v * (1.0 + delta * u);
   } else {                                              /* linear region */
      const double q = u * (2.0 * v - u);
      *cur = beta * q * (1.0 + delta * u);
      d[0] = beta * (2.0 * (v - u) * (1.0 + delta * u) + q * delta);
      d[1] = 2.0 * beta * u * (1.0 + delta * u);
   }
   d[2] = d[1] * dv;
   return 0;
}

/* Current of a bulk junction at voltage v, and its derivative. */
static inline double mos_junction(const mos_params *c, double v, double *d)
{
   double e;
   *d = 0.0;
   if (v > 0.0) return 0.0;
   e = c->curis * exp(v / c->vth);
   *d = -e / c->vth;
   return c->curis - e;
}

/* Capacitance of a bulk junction at voltage v, and its derivative. */
static inline double mos_capacitance(const mos_params *c, double v, double *d)
{
   const double phib = 0.87;
   if (v <= 0.0) {
      const double s = 1.0 - v / phib, cap = c->cbd / sqrt(s);
      *d = 0.5 * cap / (s * phib);
      return cap;
   }
   *d = 0.5 * c->cbd / phib;
   return c->cbd * (1.0 + 0.5 * v / phib);
}

/* Potential of a terminal; u[-1 + node]. */
static inline double mos_potential(const mos_params *c, const double *u,
                                   const double *vin, int node)
{
   if (node >= 1) return u[node - 1];
   if (node == GROUND) return 0.0;
   if (node == SUPPLY) return c->vdd;
   return vin[-2 - node];
}

/* Adds v to the matrix element (row node, column node), if both are unknowns; the matrix
   is column-major with leading dimension ld. */
static inline void mos_add(double *A, int ld, int row, int col, double v)
{
   if (row >= 1 && col >= 1) A[(row - 1) + (size_t)(col - 1) * ld] += v;
}

/* Currents into the nodes: adds the contributions of nd devices to f, with vin and vind
   the input signals and their derivatives. If A is not NULL, adds sign * df/du to it.
   f or A may be NULL. Returns 1 (recoverable) outside the domain of the model. */
static inline int mos_currents(const mos_params *c, const mos_device *dev, int nd,
                               const double *u, const double *vin, const double *vind,
                               double *f, double *A, int ld, double sign)
{
   for (int k = 0; k < nd; k++, dev++) {
      const int a = dev->n, b = a + 1, bs = a + 2, bd = a + 3;
      const int s = dev->source, d = dev->drain, g = dev->gate;
      const mos_type *m = &c->types[dev->type];
      const double ua = u[a - 1], ub = u[b - 1], us = mos_potential(c, u, vin, s),
                   ud = mos_potential(c, u, vin, d), ug = mos_potential(c, u, vin, g);
      double ids, dc[3], is, id, dis, did;
      const int fwd = ub >= ua;
      int ierr;

      /* ids: current from node b to node a */
      if (fwd)
         ierr = mos_channel(m, m->beta_fwd, c->delta, ub - ua, ug - ua, u[bs - 1] - us,
                            &ids, dc);
      else
         ierr = mos_channel(m, m->beta_rev, c->delta, ua - ub, ug - ub, u[bd - 1] - ud,
                            &ids, dc);
      if (ierr != 0) return 1;
      is = mos_junction(c, u[bs - 1] - us, &dis);
      id = mos_junction(c, u[bd - 1] - ud, &did);

      if (f) {
         const double chan = fwd ? ids : -ids;
         const double irs = (ua - us) / c->rgs, ird = (ub - ud) / c->rgd;
         f[a - 1] += chan - irs;
         f[b - 1] += -chan - ird;
         if (g <= INPUT(0)) {
            f[a - 1] += c->cgs * vind[-2 - g];
            f[b - 1] += c->cgd * vind[-2 - g];
         }
         f[bs - 1] += is - (u[bs - 1] - c->vbb) / c->rbs;
         f[bd - 1] += id - (u[bd - 1] - c->vbb) / c->rbd;
         if (s >= 1) f[s - 1] += irs - is;
         if (d >= 1) f[d - 1] += ird - id;
      }
      if (A) {
         /* channel: lo, hi: nodes at the lower and the higher potential */
         const int lo = fwd ? a : b, hi = fwd ? b : a;
         const int bulk = fwd ? bs : bd, term = fwd ? s : d;
         mos_add(A, ld, lo, hi, sign * dc[0]);
         mos_add(A, ld, lo, lo, -sign * (dc[0] + dc[1]));
         mos_add(A, ld, lo, g, sign * dc[1]);
         mos_add(A, ld, lo, bulk, sign * dc[2]);
         mos_add(A, ld, lo, term, -sign * dc[2]);
         mos_add(A, ld, hi, hi, -sign * dc[0]);
         mos_add(A, ld, hi, lo, sign * (dc[0] + dc[1]));
         mos_add(A, ld, hi, g, -sign * dc[1]);
         mos_add(A, ld, hi, bulk, -sign * dc[2]);
         mos_add(A, ld, hi, term, sign * dc[2]);
         /* resistances and junctions */
         for (int e = 0; e < 2; e++) {
            const int in = e ? b : a, jn = e ? bd : bs, out = e ? d : s;
            const double gr = 1.0 / (e ? c->rgd : c->rgs), dj = e ? did : dis;
            mos_add(A, ld, in, in, -sign * gr);
            mos_add(A, ld, in, out, sign * gr);
            mos_add(A, ld, out, in, sign * gr);
            mos_add(A, ld, out, out, -sign * gr);
            mos_add(A, ld, jn, jn, sign * (dj - 1.0 / (e ? c->rbd : c->rbs)));
            mos_add(A, ld, jn, out, -sign * dj);
            mos_add(A, ld, out, jn, -sign * dj);
            mos_add(A, ld, out, out, sign * dj);
         }
      }
   }
   return 0;
}

#endif /* MOSFET_H */
