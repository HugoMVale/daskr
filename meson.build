project(
  'daskr',
  ['fortran', 'c'],
  version: '0.2.0',
  meson_version: '>=1.1',
  license: 'MIT',
  default_options: [
  'buildtype=release',
  'fortran_std=none'
  ],
)

cc = meson.get_compiler('c')
fc = meson.get_compiler('fortran')
os = host_machine.system()

# Compiler flags
if fc.get_id() == 'gcc'
  # Procedures that implement a common interface (callbacks, the bindings of the linear
  # solvers and of `dae_problem`) need not use all its arguments
  add_project_arguments('-std=f2018', '-Wno-unused-dummy-argument', language: ['fortran'])
elif fc.get_id() == 'llvm-flang'
  add_project_arguments('', language: ['fortran'])
else
  warning('Compiler is @0@. If the build fails, try using the GCC compiler.'.format(fc.get_id()))
endif

# Flags of the vendored reference BLAS, which is not standard conforming
blas_fflags = []
if fc.get_id() == 'gcc'
  blas_fflags = ['-std=legacy', '-w']
endif

# BLAS
blas_option = get_option('blas_option')
blas_dep = disabler()
blas_source = files()
ref_blas_sources = files(
  'external/blas/daxpy.f',
  'external/blas/dcopy.f',
  'external/blas/ddot.f',
  'external/blas/dnrm2.f90',
  'external/blas/dscal.f',
  'external/blas/idamax.f',
)

if blas_option == 'refblas'
  message('`Reference BLAS` selected.')
  blas_source = ref_blas_sources

elif blas_option == 'openblas'
  message('`OpenBLAS` selected.')
  blas_dep = dependency('openblas', required: false)
  if not blas_dep.found()
    blas_dep = fc.find_library('openblas', required: false)
  endif
  if not blas_dep.found()
    error('OpenBLAS library not found. Install OpenBLAS or select another BLAS option.')
  endif

elif blas_option == 'auto'
  message('`Auto` BLAS selection enabled.')
  
  if os == 'darwin'
    blas_dep = dependency('appleframeworks', modules: ['Accelerate'], required: false)
    if blas_dep.found()
      message('Using Apple Accelerate framework (BLAS/LAPACK).')
    endif
  endif
  
  if not blas_dep.found()
    foreach lib : ['openblas']
      blas_dep = dependency(lib, required: false)
      if not blas_dep.found()
        blas_dep = fc.find_library(lib, required: false)
      endif
      if blas_dep.found()
        message('Detected BLAS library: @0@'.format(lib))
        break
      endif
    endforeach
  endif

  if not blas_dep.found()
    warning('No BLAS library detected. Falling back to reference BLAS.')
    blas_source = ref_blas_sources
  endif

else
  error('Invalid BLAS option: @0@'.format(blas_option))
endif

# The license of the vendored BLAS routines must accompany them
if blas_source.length() > 0
  install_data(
    'external/LICENSE',
    install_dir: get_option('datadir') / 'licenses' / 'daskr',
    rename: 'LICENSE-BLAS',
  )
endif

# Sources
daskr_source = files(
  'src/daskr_kinds.f90',
  'src/daskr_blas_interfaces.f90',
  'src/daskr_linpack.f90',
  'src/daskr_sparskit.f90',
  'src/daskr_problem.f90',
  'src/daskr_stats.f90',
  'src/daskr_status_codes.f90',
  'src/daskr_norms.f90',
  'src/daskr_bdf.f90',
  'src/daskr_linear_solver.f90',
  'src/daskr_krylov.f90',
  'src/daskr_nonlinear.f90',
  'src/daskr_initial.f90',
  'src/daskr_roots.f90',
  'src/daskr_state.f90',
  'src/daskr_api.f90',
  'src/daskr_banpre.f90',
  'src/daskr_ilupre.f90',
  'src/daskr_rbdpre.f90',
  'src/daskr_rbgpre.f90',
  'src/daskr_capi.f90',
  'src/daskr.f90',
)

blas_deps = []
if blas_dep.found()
  blas_deps += blas_dep
endif

# The vendored BLAS goes into its own static library, with its own flags, which is merged
# into the library
blas_libs = []
if blas_source.length() > 0
  blas_libs += static_library(
    'daskr_refblas',
    sources: blas_source,
    fortran_args: blas_fflags,
    pic: true,
    install: false,
  )
endif

# Library
if get_option('build_shared')
  # The shared library exports only the functions of the C API, so that the vendored BLAS
  # routines do not enter the symbol namespace of a host process, where they could replace
  # those of another BLAS. Linux: version script; macOS: list of exported symbols; Windows:
  # module definition file.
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

  daskr_lib = shared_library(
    meson.project_name(),
    sources: daskr_source,
    link_whole: blas_libs,
    dependencies: blas_deps,
    version: meson.project_version(),
    link_args: export_args,
    link_depends: export_files,
    install: true,
    kwargs: export_kwargs,
  )
else
  daskr_lib = static_library(
    meson.project_name(),
    sources: daskr_source,
    link_whole: blas_libs,
    dependencies: blas_deps,
    install: true,
  )
endif

install_headers('c/include/daskr/daskr.h', subdir: 'daskr')
install_data('LICENSE', install_dir: get_option('datadir') / 'licenses' / 'daskr')
# Clause 2 of the license of DASKR: binary distributions reproduce its notice
install_data(
  'original/LICENSE',
  install_dir: get_option('datadir') / 'licenses' / 'daskr',
  rename: 'LICENSE-DASKR',
)

# Fortran modules
python_install = find_program('python3', 'python', required: false)
if python_install.found()
  meson.add_install_script(
    python_install,
    files('scripts/install_modules.py'),
    daskr_lib.full_path() + '.p',
    get_option('includedir') / 'daskr',
  )
else
  warning('Python not found: the Fortran module files will not be installed.')
endif

daskr_dep = declare_dependency(link_with: [daskr_lib], dependencies: blas_deps)

# The Fortran programs of the project (tests, examples) use the Fortran API. The shared
# library is the C ABI: it exports only the functions of the C API. So, in a shared build,
# they link the objects of the library (the same that went into it) instead of the library.
if get_option('build_shared')
  fortran_link = {
    'objects': daskr_lib.extract_all_objects(recursive: true),
    'link_with': blas_libs,
    'dependencies': blas_deps,
  }
else
  fortran_link = {'link_with': daskr_lib}
endif

# Valgrind: wrap the tests
valgrind = find_program('valgrind', required: get_option('valgrind_tests'))
use_valgrind = get_option('valgrind_tests') and valgrind.found()
valgrind_args = [
  '--error-exitcode=1', '--quiet', '--leak-check=full',
  '--show-leak-kinds=definite,indirect', '--errors-for-leak-kinds=definite,indirect',
]

# Examples
if get_option('build_examples')
  subdir('example')
endif

# Tests
if get_option('build_tests')
  subdir('test')
endif

# Benchmark against SUNDIALS IDA and the original DASKR (see benchmark/meson.build)
if get_option('build_benchmark')
  subdir('benchmark')
endif
