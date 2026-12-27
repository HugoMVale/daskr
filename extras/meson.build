# Linear solvers that need other libraries. Each one is a library of its own, so that `daskr`
# has no dependencies. Static libraries, for Fortran and C.
extras = {}
extra_libs = {}

if get_option('build_shared')
  error('The libraries of `extras` need the static library: use -Dbuild_shared=false.')
endif

lapack_option = get_option('lapack')
if lapack_option.enabled()
  if os == 'darwin'
    lapack_dep = dependency('appleframeworks', modules: ['Accelerate'])
  else
    lapack_dep = dependency('openblas', required: false)
    if not lapack_dep.found()
      lapack_dep = dependency('lapack')
    endif
  endif
  extras += {'lapack': [files('lapack/daskr_lapack.f90'), lapack_dep]}
endif

if get_option('klu').enabled()
  klu_dep = dependency('KLU', required: false)
  if not klu_dep.found()
    klu_dep = cc.find_library('klu', has_headers: ['suitesparse/klu.h'])
    klu_dep = declare_dependency(dependencies: klu_dep, compile_args: '-DDASKR_SUITESPARSE_DIR')
  endif
  extras += {'klu': [files('klu/daskr_klu.f90', 'klu/daskr_klu.c'), klu_dep]}
endif

if get_option('superlu').enabled()
  superlu_dep = dependency('superlu', version: '>=5.3', required: false)
  if not superlu_dep.found()
    superlu_dep = cc.find_library('superlu', has_headers: ['superlu/slu_ddefs.h'])
    superlu_dep = declare_dependency(
      dependencies: superlu_dep,
      compile_args: '-DDASKR_SUPERLU_DIR',
    )
  endif
  extras += {
    'superlu': [files('superlu/daskr_superlu.f90', 'superlu/daskr_superlu.c'), superlu_dep],
  }
endif

foreach name, extra : extras
  extra_inc = include_directories('../c/include', name / 'include')
  install_headers(name / 'include/daskr/daskr_@0@.h'.format(name), subdir: 'daskr')
  extra_lib = static_library(
    'daskr_' + name,
    sources: extra[0],
    include_directories: extra_inc,
    dependencies: extra[1],
    link_with: daskr_lib,
    install: true,
  )
  extra_libs += {name: extra_lib}
  if python_install.found()
    meson.add_install_script(
      python_install,
      install_modules,
      extra_lib.full_path() + '.p',
      module_dir,
    )
  endif
  pkgconfig.generate(
    extra_lib,
    description: 'Linear solvers of daskr with @0@'.format(name.to_upper()),
    subdirs: ['.', 'daskr'],
  )
  extra_dep = declare_dependency(
    include_directories: extra_inc,
    link_with: [extra_lib, daskr_lib],
    dependencies: extra[1],
  )
  set_variable('daskr_@0@_dep'.format(name), extra_dep)
  meson.override_dependency('daskr_' + name, extra_dep)
  # Programs of C
  extra_c = {
    'dependencies': [extra[1], cc.find_library('m', required: false)],
    'c_args': ['-std=c99', '-Wall', '-Wextra', '-pedantic'],
    'link_with': [extra_lib, daskr_lib],
    'link_language': 'fortran',
  }
  if get_option('build_tests')
    exes = {
      name: executable(
        'test-' + name,
        sources: files(
          name / 'test_@0@.f90'.format(name), 'sparse_solver_test.f90',
          '../test/solver_problem.f90', '../test/test_utils.f90',
        ),
        dependencies: extra[1],
        link_with: [extra_lib, daskr_lib],
        link_language: 'fortran',
      ),
      name + '_c': executable(
        'test-@0@-c'.format(name),
        sources: files(name / 'test_@0@_c.c'.format(name)),
        include_directories: [extra_inc, include_directories('../c/test')],
        kwargs: extra_c,
      ),
    }
    foreach t, exe : exes
      if use_valgrind
        test(t, valgrind, args: valgrind_args + [exe], suite: 'extras', timeout: 300)
      else
        test(t, exe, suite: 'extras')
      endif
    endforeach
  endif
  if get_option('build_examples') and name == 'klu'
    exe = executable(
      'example-klu',
      sources: files('klu/example_klu.c'),
      include_directories: extra_inc,
      kwargs: extra_c,
    )
    test('example_klu', exe, suite: 'example')
  endif
endforeach

# The benchmark of the linear solvers (benchmark/linear_solvers/run.py). Only on demand:
# meson compile -C builddir bench-linear-solvers
# With SuperLU, too, if it is enabled.
if 'lapack' in extras and 'klu' in extras
  bench_inc = ['../c/include', 'lapack/include', 'klu/include']
  bench_deps = [extras['lapack'][1], extras['klu'][1], cc.find_library('m', required: false)]
  bench_libs = [extra_libs['lapack'], extra_libs['klu']]
  bench_args = ['-std=c11']
  if 'superlu' in extras
    bench_inc += 'superlu/include'
    bench_deps += extras['superlu'][1]
    bench_libs += extra_libs['superlu']
    bench_args += '-DWITH_SUPERLU'
  endif
  executable(
    'bench-linear-solvers',
    sources: files('../benchmark/linear_solvers/bench_linear_solvers.c'),
    include_directories: include_directories(bench_inc),
    dependencies: bench_deps,
    link_with: bench_libs + [daskr_lib],
    link_language: 'fortran',
    c_args: bench_args,
    build_by_default: false,
  )
endif
