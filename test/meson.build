tests = [
  'krdem1',
  'krdem2',
  'sparskit',
  'interleaved',
  'continue_before_step',
  'direct_solver',
  'krylov_solver',
  'preconditioners',
  'api',
  'capi',
]

foreach t : tests
  exe = executable(
    'test-@0@'.format(t),
    sources: files('test_@0@.f90'.format(t.underscorify())),
    link_with: daskr_lib,
  )
  # From the root of the repository: `test_api` reads `test/api_expected.txt`
  if use_valgrind
    test(
      t, valgrind, args: valgrind_args + [exe], suite: 'unit', timeout: 120,
      workdir: meson.project_source_root(),
    )
  else
    test(t, exe, suite: 'unit', workdir: meson.project_source_root())
  endif
endforeach

# Reference cases: data generated with the original solver (`scripts/make_reference.sh`).
# One test per case, so that they run in parallel. They must run from the root of the
# repository, where `test/reference` is. `DASKR_STRICT=1` compares also the counters.
fs = import('fs')
reference_cases = fs.read('reference/cases.txt').strip().split('\n')

reference_exe = executable(
  'test-reference',
  sources: files('reference_cases.f90', 'reference_adapter.f90', 'test_reference.f90'),
  link_with: daskr_lib,
)

foreach c : reference_cases
  if use_valgrind
    test(
      'ref_' + c, valgrind, args: valgrind_args + [reference_exe, c],
      suite: 'reference', workdir: meson.project_source_root(), timeout: 300,
    )
  else
    test(
      'ref_' + c, reference_exe, args: [c],
      suite: 'reference', workdir: meson.project_source_root(),
    )
  endif
endforeach

# C tests of the C API (`c/test`), compiled with -Wall -Wextra -pedantic
c_inc = include_directories('../c/include')
c_tests = ['lifecycle', 'errors']
foreach t : c_tests
  exe = executable(
    'test-c-@0@'.format(t),
    sources: files('../c/test/test_@0@.c'.format(t)),
    c_args: ['-std=c99', '-Wall', '-Wextra', '-pedantic'],
    include_directories: c_inc,
    dependencies: cc.find_library('m', required: false),
    link_language: 'fortran',
    link_with: daskr_lib,
  )
  if use_valgrind
    test(
      'c_' + t, valgrind, args: valgrind_args + [exe], suite: 'unit', timeout: 120,
      workdir: meson.project_source_root(),
    )
  else
    test('c_' + t, exe, suite: 'unit', workdir: meson.project_source_root())
  endif
endforeach
