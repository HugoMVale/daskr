---
title: Use from C
---

The header [`daskr/daskr.h`](https://github.com/HugoMVale/daskr/blob/main/c/include/daskr/daskr.h) declares the whole C API around an
opaque handle, `daskr_solver *`: `daskr_create`, `daskr_initialize`, `daskr_start`,
`daskr_solve`, `daskr_destroy`, and so on. A complete, minimal program:

```c
#include <daskr/daskr.h>
#include <stdio.h>

/* y' = -y, written as G = ydot + y = 0 */
static int res(int neq, double t, const double *y, const double *ydot, double cj,
               double *delta, void *data)
{
    (void)neq; (void)t; (void)cj; (void)data;
    delta[0] = ydot[0] + y[0];
    return 0;
}

int main(void)
{
    const double rtol = 1e-8, atol = 1e-10;
    double y[1] = {1.0}, ydot[1] = {-1.0}, t;
    daskr_callbacks cb = {res, NULL, NULL, NULL, NULL};
    daskr_config config;
    daskr_solver *s = daskr_create();
    int code;

    if (s == NULL) return 1;
    daskr_config_defaults(&config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;

    code = daskr_initialize(s, 1, 0, &cb, NULL, &config);
    if (code >= 0) code = daskr_start(s, 0.0, y, ydot);
    if (code >= 0) code = daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL);
    if (code < 0)
        fprintf(stderr, "error: %s\n", daskr_message(s));
    else
        printf("y(%g) = %.6f\n", t, y[0]);
    daskr_destroy(s);
    return code < 0;
}
```

It prints `y(1) = 0.367879`. [c/README.md](https://github.com/HugoMVale/daskr/blob/main/c/README.md) describes the life cycle of a handle,
the conventions (indices, matrix storage, callbacks), the options, and how to compile and
link, with the static or the shared library; complete programs with a dense direct method, root
finding and Krylov methods are in [`c/example/`](https://github.com/HugoMVale/daskr/blob/main/c/example).
