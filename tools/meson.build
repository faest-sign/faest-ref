field_constant_defines = []
field_constant_flags = []
if fields_impl == 'auto'
  field_constant_defines = [
    '-DFAEST_FIELDS=FAEST_FIELDS_USE_@0@'.format(field_baseline.to_upper()),
    '-DFAEST_FIELD_BACKEND=@0@'.format(field_baseline),
  ]
  field_constant_flags = field_backend_flags[field_baseline]
endif
executable(
  'generate_field_constants',
  files('generate_field_constants.cpp'),
  dependencies: [libfaest_static_dependency],
  include_directories: include_directories,
  cpp_args: defines + ['-DFAEST_TESTS'] + field_constant_defines + cpp_flags + field_constant_flags,
  link_args: linker_flags,
  override_options: ['b_lto=false'],
)
