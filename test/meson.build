tests = [
  'krdem1',
  'krdem2'
]

foreach t : tests
  exe = executable(
    'test-@0@'.format(t),
    sources: files('test_@0@.f90'.format(t.underscorify())),
    link_with: daskr_lib,
  )
  if use_valgrind
    test(t, valgrind, args: valgrind_args + [exe], suite: 'unit', timeout: 120)
  else
    test(t, exe, suite: 'unit')
  endif
endforeach
