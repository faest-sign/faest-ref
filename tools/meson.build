field_constant_defines = []
if fields_impl == 'auto'
  field_constant_defines = ['-DFAEST_FIELD_BACKEND=u64', '-DFAEST_FIELD_BACKEND_RAW']
endif
executable(
  'generate_field_constants',
  files('generate_field_constants.cpp'),
  dependencies: [libfaest_static_dependency],
  include_directories: include_directories,
  cpp_args: defines + ['-DFAEST_TESTS'] + field_constant_defines + cpp_flags,
  link_args: linker_flags,
  override_options: ['b_lto=false'],
)
