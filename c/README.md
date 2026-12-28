# C interface

The guide is [Use from C](https://hugomvale.github.io/daskr/page/c.html) (source:
[`doc/c.md`](../doc/c.md)): a minimal program, how to compile and link, the life cycle of a
solver, the conventions, linear solvers and preconditioners.

* [`include/daskr/daskr.h`](include/daskr/daskr.h): the public header. Its comments describe every
  function, option and status code.
* [`example/`](example): complete programs. Each one checks its result.
* [`test/`](test): the tests of the C API.
