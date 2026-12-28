project(
  'daskr',
  ['fortran', 'c'],
  version: '0.4.0',
  meson_version: '>=1.1',
  license: 'MIT AND BSD-3-Clause AND LGPL-2.1-or-later',
  license_files: ['LICENSE', 'original/LICENSE', 'LICENSE-SPARSKIT', 'NOTICE.md'],
  default_options: ['buildtype=release'],
)

cc = meson.get_compiler('c')
fc = meson.get_compiler('fortran')
os = host_machine.system()

# Compiler flags
if fc.get_id() == 'gcc'
  # Procedures that implement a common interface (callbacks, the bindings of the linear
  # solvers and of `dae_problem`) need not use all its arguments
  add_project_arguments('-std=f2018', '-Wno-unused-dummy-argument', language: ['fortran'])
elif fc.get_id() != 'llvm-flang'
  warning('Compiler is @0@. If the build fails, try using the GCC compiler.'.format(fc.get_id()))
endif

# Sources
daskr_source = files(
  'src/daskr_kinds.f90',
  'src/daskr_vector.f90',
  'src/daskr_linpack.f90',
  'src/daskr_sparskit.f90',
  'src/daskr_problem.f90',
  'src/daskr_stats.f90',
  'src/daskr_status_codes.f90',
  'src/daskr_norms.f90',
  'src/daskr_bdf.f90',
  'src/daskr_solver_types.f90',
  'src/daskr_krylov.f90',
  'src/daskr_linear_solver.f90',
  'src/daskr_nonlinear.f90',
  'src/daskr_initial.f90',
  'src/daskr_roots.f90',
  'src/daskr_state.f90',
  'src/daskr_api.f90',
  'src/daskr_increment.f90',
  'src/daskr_banpre.f90',
  'src/daskr_ilupre.f90',
  'src/daskr_rbgpre.f90',
  'src/daskr_rbdpre.f90',
  'src/daskr_capi.f90',
  'src/daskr.f90',
)

# The version is in several files, which must agree
fs = import('fs')
foreach file, text : {
  'fpm.toml': 'version = "@0@"',
  'src/daskr_kinds.f90': 'DASKR_VERSION = \'@0@\'',
  'c/include/daskr/daskr.h': '#define DASKR_VERSION "@0@"',
}
  if not fs.read(file).contains(text.format(meson.project_version()))
    error('The version in @0@ is not @1@'.format(file, meson.project_version()))
  endif
endforeach

# Library
if get_option('build_shared')
  # The shared library exports only the functions of the C API: the Fortran procedures are not
  # part of its ABI, nor enter the namespace of a host process. Linux: version script; macOS:
  # list of exported symbols; Windows: module definition file.
  export_dir = meson.project_source_root() / 'export'
  export_args = []
  export_files = files()
  export_kwargs = {}
  if os in ['linux', 'freebsd', 'netbsd', 'openbsd', 'dragonfly']
    export_args = ['-Wl,--version-script=' + export_dir / 'daskr.map']
    export_files = files('export/daskr.map')
  elif os == 'darwin'
    export_args = ['-Wl,-exported_symbols_list,' + export_dir / 'daskr.exports']
    export_files = files('export/daskr.exports')
  elif os == 'windows'
    export_kwargs = {'vs_module_defs': files('export/daskr.def')[0]}
  endif

  abi_version = fs.read('c/include/daskr/daskr.h')
  abi_version = abi_version.split('#define DASKR_ABI_VERSION ')[1].split('\n')[0].strip()

  daskr_lib = shared_library(
    meson.project_name(),
    sources: daskr_source,
    version: meson.project_version(),
    # Programs keep working with a new version of the library that has the same ABI version
    soversion: abi_version,
    link_args: export_args,
    link_depends: export_files,
    install: true,
    kwargs: export_kwargs,
  )
else
  daskr_lib = static_library(
    meson.project_name(),
    sources: daskr_source,
    install: true,
  )
endif

install_headers('c/include/daskr/daskr.h', subdir: 'daskr')
# The LGPL asks for its text and a notice with each copy (`src/daskr_sparskit.f90`)
install_data(
  ['LICENSE', 'LICENSE-SPARSKIT', 'NOTICE.md'],
  install_dir: get_option('datadir') / 'licenses' / 'daskr',
)
# Clause 2 of the license of DASKR: binary distributions reproduce its notice
install_data(
  'original/LICENSE',
  install_dir: get_option('datadir') / 'licenses' / 'daskr',
  rename: 'LICENSE-DASKR',
)

# Fortran modules (the shared library is not for Fortran programs)
python_install = find_program('python3', 'python', required: false)
install_modules = files('scripts/install_modules.py')
module_dir = get_option('includedir') / 'daskr'
if not get_option('build_shared')
  if python_install.found()
    meson.add_install_script(
      python_install,
      install_modules,
      daskr_lib.full_path() + '.p',
      module_dir,
    )
  else
    warning('Python not found: the Fortran module files will not be installed.')
  endif
endif

# pkg-config: `pkg-config --cflags --libs daskr`, for C and Fortran
pkgconfig = import('pkgconfig')
fortran_runtime = []
if fc.get_id() == 'gcc' and not get_option('build_shared')
  fortran_runtime = ['-lgfortran', '-lm'] # for programs that a C compiler links
endif
pkgconfig.generate(
  daskr_lib,
  description: 'Solver of systems of differential-algebraic equations',
  subdirs: ['.', 'daskr'],
  libraries: fortran_runtime,
)

# For other meson projects that have this one as a subproject
daskr_dep = declare_dependency(
  include_directories: include_directories('c/include'),
  link_with: [daskr_lib],
)
meson.override_dependency('daskr', daskr_dep)

# The Fortran programs of the project (tests, examples) use the Fortran API. The shared
# library is the C ABI: it exports only the functions of the C API. So, in a shared build,
# they link the objects of the library (the same that went into it) instead of the library.
if get_option('build_shared')
  fortran_link = {'objects': daskr_lib.extract_all_objects(recursive: true)}
else
  fortran_link = {'link_with': daskr_lib}
endif

# `meson test --setup=valgrind`: every program under Valgrind. The tests of the exports are
# Python scripts.
valgrind = find_program('valgrind', required: false)
if valgrind.found()
  add_test_setup(
    'valgrind',
    exe_wrapper: [
      valgrind, '--error-exitcode=1', '--quiet', '--leak-check=full',
      '--show-leak-kinds=definite,indirect', '--errors-for-leak-kinds=definite,indirect',
    ],
    exclude_suites: ['exports'],
    timeout_multiplier: 10,
  )
endif

# Examples
if get_option('build_examples')
  subdir('example')
endif

# Tests
if get_option('build_tests')
  subdir('test')
endif

# Linear solvers with other libraries
if (
  get_option('lapack').enabled()
  or get_option('klu').enabled()
  or get_option('superlu').enabled()
)
  subdir('extras')
endif

# Benchmark against SUNDIALS IDA and the original DASKR (see benchmark/meson.build)
if get_option('build_benchmark')
  subdir('benchmark')
endif
