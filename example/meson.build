# The examples are tests too: their exit status is nonzero if the solver fails.
examples = [
    'heat',
    'heat_ilu',
    'web',
    'web_ilu'
]

foreach example : examples
    exe = executable(
      'example_@0@'.format(example),
      sources: files('example_@0@.f90'.format(example.underscorify())),
      kwargs: fortran_link,
    )
    test('example_' + example, exe, suite: 'example', timeout: 60)
endforeach

# C examples of the C API (`c/example`), compiled with -Wall -Wextra -pedantic. They check
# their own result: the exit status is nonzero if it is wrong.
c_inc = include_directories('../c/include')
c_examples = ['robertson', 'heat', 'heat_ilu', 'tridiagonal']
foreach e : c_examples
    exe = executable(
      'example-c-@0@'.format(e),
      sources: files('../c/example/@0@.c'.format(e)),
      c_args: ['-std=c99', '-Wall', '-Wextra', '-pedantic'],
      include_directories: c_inc,
      dependencies: cc.find_library('m', required: false),
      link_language: 'fortran',
      link_with: daskr_lib,
    )
    test('example_c_' + e, exe, suite: 'example', timeout: 60)
endforeach
