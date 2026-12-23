# Benchmark of daskr against SUNDIALS IDA and the original FORTRAN 77 DASKR.
# Enabled with -Dbuild_benchmark=true. SUNDIALS is built by scripts/build_sundials.sh
# (or given by -Dsundials_prefix=<install prefix>).

# SUNDIALS (IDA, static)
sundials_prefix = get_option('sundials_prefix')
if sundials_prefix == ''
  sundials_prefix = meson.project_source_root() / 'build' / 'sundials' / 'install'
endif
sundials_libdirs = [sundials_prefix / 'lib', sundials_prefix / 'lib64']
sundials_names = [
  'sundials_ida', 'sundials_nvecserial', 'sundials_sunlinsoldense',
  'sundials_sunlinsolband', 'sundials_sunlinsolspgmr', 'sundials_sunmatrixdense',
  'sundials_sunmatrixband', 'sundials_sunnonlinsolnewton', 'sundials_core',
]
sundials_libs = []
foreach name : sundials_names
  sundials_libs += cc.find_library(
    name, dirs: sundials_libdirs, static: true,
  )
endforeach
sundials_dep = declare_dependency(
  dependencies: sundials_libs + [cc.find_library('m', required: false)],
  compile_args: ['-isystem', sundials_prefix / 'include'],
)

# Original DASKR (FORTRAN 77), with the flags of the vendored code. dlinpk.f also contains
# BLAS routines: only its LINPACK part is used (generated copy), with the current reference
# BLAS of `external/`, which the library itself does not use. `ddot` and `dnrm2` use the sums of
# the library, so that the two codes can be compared bit for bit.
bench_blas = static_library(
  'bench_refblas',
  link_with: daskr_lib,
  sources: files(
    '../external/blas/daxpy.f', '../external/blas/dcopy.f', '../external/blas/dscal.f',
    '../external/blas/idamax.f', '../scripts/reference_blas.f90',
  ),
  fortran_args: ['-std=legacy', '-w'],
  pic: true,
  install: false,
)
python3 = find_program('python3')
linpack_f = custom_target(
  'linpack_only',
  input: '../original/solver/dlinpk.f',
  output: 'linpack_only.f',
  command: [python3, '-I', files('scripts/linpack_only.py'), '@INPUT@', '@OUTPUT@'],
)
ddaskr_f77 = static_library(
  'ddaskr_f77',
  sources: [files(
    '../original/solver/ddaskr.f',
    '../original/solver/daux.f',
  ), linpack_f],
  fortran_args: ['-std=legacy', '-w'],
  pic: true,
  install: false,
)

# Smoke test: links daskr, ddaskr_f77 and SUNDIALS IDA
c_inc = include_directories('../c/include')
smoke = executable(
  'bench_smoke',
  sources: files('src/smoke.c'),
  c_args: ['-std=c99', '-Wall', '-Wextra', '-pedantic'],
  include_directories: c_inc,
  dependencies: [daskr_dep, sundials_dep],
  link_with: [ddaskr_f77] + [bench_blas],
  link_language: 'fortran',
)
test('bench_smoke', smoke, suite: 'benchmark', workdir: meson.project_source_root())

# Benchmark runner: solver backends (src/) and problems (problems/).
# Problem files are listed explicitly: the check_group_*.c files have their own main().
# A new problem: add its file here and one line to registry.c.
bench_fs = import('fs')
bench_src = files(
  'src/bench_run.c', 'src/bench_util.c', 'src/backend_daskr.c', 'src/backend_ida.c',
  'problems/check_problem.c', 'problems/registry.c',
)
bench_problem_src = files(
  'problems/linear.c', 'problems/robertson.c', 'problems/akzo.c', 'problems/transistor.c',
  'problems/pendulum.c', 'problems/andrews.c', 'problems/caraxis.c', 'problems/heat.c',
  'problems/foodweb.c',
)
bench_src += bench_problem_src
bench_cargs = ['-std=c99', '-D_POSIX_C_SOURCE=200809L', '-Wall', '-Wextra', '-pedantic']
if bench_fs.exists('src/backend_ddaskr.c')
  bench_src += files('src/backend_ddaskr.c')
  bench_cargs += ['-DHAVE_DDASKR']
endif
bench_inc = include_directories('include', 'src', 'problems', '../c/include')
bench_run = executable(
  'bench_run',
  sources: bench_src,
  c_args: bench_cargs,
  include_directories: bench_inc,
  dependencies: [daskr_dep, sundials_dep, dependency('threads'),
                 cc.find_library('m', required: false)],
  link_with: [ddaskr_f77] + [bench_blas],
  link_language: 'fortran',
)

# Validation of the backends on the "linear" problem (closed-form solution)
test_linear = executable(
  'bench_test_linear',
  sources: files('src/test_linear.c', 'src/bench_util.c', 'src/backend_daskr.c',
                 'src/backend_ida.c', 'problems/linear.c'),
  c_args: ['-std=c99', '-D_POSIX_C_SOURCE=200809L', '-Wall', '-Wextra', '-pedantic'],
  include_directories: bench_inc,
  dependencies: [daskr_dep, sundials_dep, cc.find_library('m', required: false)],
  link_with: [ddaskr_f77] + [bench_blas],
  link_language: 'fortran',
)
test('bench_linear', test_linear, suite: 'benchmark',
     workdir: meson.project_source_root())

# Solver-independent checks of the problems (initial values, Jacobians, references)
foreach g : ['a', 'b', 'c']
  check_exe = executable(
    'bench_check_group_' + g,
    sources: files('problems/check_group_' + g + '.c', 'problems/check_problem.c')
             + bench_problem_src,
    c_args: bench_cargs,
    include_directories: bench_inc,
    dependencies: [cc.find_library('m', required: false)],
  )
  test('bench_check_group_' + g, check_exe, suite: 'benchmark')
endforeach
