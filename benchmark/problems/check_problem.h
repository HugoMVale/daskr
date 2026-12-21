#ifndef CHECK_PROBLEM_H
#define CHECK_PROBLEM_H

#include "bench_problem.h"

/* Checks a problem (see check_problem.c); n is the size parameter of a scalable problem
   (0: default). Returns the number of failed checks. */
int bench_check_problem(const bench_problem *p, int n, double ic_tol, double jac_tol);

#endif /* CHECK_PROBLEM_H */
