# Linear solvers that need other libraries. Each one is a library of its own, so that `daskr`
# has no dependencies. Static libraries, for Fortran and C.
extras = {}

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
    klu_dep = declare_dependency(dependencies: klu_dep, include_directories: include_directories(
      '/usr/include/suitesparse', is_system: true))
  endif
  extras += {'klu': [files('klu/daskr_klu.f90', 'klu/daskr_klu.c'), klu_dep]}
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
          name / 'test_@0@.f90'.format(name), '../test/solver_problem.f90',
          '../test/test_utils.f90',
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
