tests = [
  'krdem1',
  'krdem2',
  'sparskit',
  'interleaved',
  'continue_before_step',
  'failures',
  'rare_failures',
  'nan_and_roots',
  'after_root',
  'direct_solver',
  'krylov_solver',
  'preconditioners',
  'api',
  'capi',
  'vector',
  'solver_types',
]

# The modules `*_expected` read `test/*_expected.txt`, data generated with the original solver
# (`scripts/make_reference.sh`)
foreach t : tests
  test_sources = files('test_@0@.f90'.format(t.underscorify()), 'test_utils.f90')
  if t == 'solver_types'
    test_sources += files('solver_problem.f90')
  elif t == 'api'
    test_sources += files('api_options.f90', 'api_problems.f90', 'api_expected.f90')
  elif t == 'capi'
    test_sources += files('api_options.f90')
  elif t == 'preconditioners'
    test_sources += files(
      'preconditioner_calls.f90', 'preconditioner_problems.f90', 'preconditioner_expected.f90',
    )
  elif t == 'sparskit'
    test_sources += files('preconditioner_calls.f90')
  elif t == 'krylov_solver'
    test_sources += files('krylov_problem.f90', 'krylov_expected.f90')
  endif
  exe = executable(
    'test-@0@'.format(t),
    sources: test_sources,
    kwargs: fortran_link,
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
  kwargs: fortran_link,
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
c_tests = ['lifecycle', 'errors', 'memory', 'user_solver', 'sparse', 'failures']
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

# Layout of the structures of the header against that of the `bind(C)` types of
# `daskr_capi` (C test that calls a Fortran helper)
exe = executable(
  'test-c-layout',
  sources: files('../c/test/test_layout.c', 'capi_layout.f90'),
  c_args: ['-std=c99', '-Wall', '-Wextra', '-pedantic'],
  include_directories: c_inc,
  link_language: 'fortran',
  kwargs: fortran_link,
)
if use_valgrind
  test(
    'c_layout', valgrind, args: valgrind_args + [exe], suite: 'unit', timeout: 120,
    workdir: meson.project_source_root(),
  )
else
  test('c_layout', exe, suite: 'unit', workdir: meson.project_source_root())
endif

# Concurrent use of independent handles
threads_dep = dependency('threads', required: false)
if threads_dep.found() and cc.has_header('pthread.h')
  exe = executable(
    'test-c-threads',
    sources: files('../c/test/test_threads.c'),
    c_args: ['-std=gnu99', '-Wall', '-Wextra', '-pedantic'],
    include_directories: c_inc,
    dependencies: [threads_dep, cc.find_library('m', required: false)],
    link_language: 'fortran',
    link_with: daskr_lib,
  )
  if use_valgrind
    test(
      'c_threads', valgrind, args: valgrind_args + [exe], suite: 'unit', timeout: 300,
      workdir: meson.project_source_root(),
    )
  else
    test('c_threads', exe, suite: 'unit', timeout: 300, workdir: meson.project_source_root())
  endif
endif

# The shared library exports exactly the functions of the C API
python = find_program('python3', 'python', required: false)
nm = find_program('nm', required: false)
objdump = find_program('objdump', 'x86_64-w64-mingw32-objdump', required: false)
export_tool = os == 'windows' ? objdump : nm
# The list for Windows, as text: no library is needed, so this runs in every build
if python.found()
  test(
    'export_def',
    python,
    args: [files('../export/check_exports.py'), '--def'],
    suite: 'unit',
  )
endif
if get_option('build_shared') and python.found() and export_tool.found() and os in ['linux', 'darwin', 'windows']
  test(
    'exports',
    python,
    args: [files('../export/check_exports.py'), daskr_lib, export_tool.full_path()],
    suite: 'unit',
  )
endif
