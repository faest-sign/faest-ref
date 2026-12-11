boost_test = dependency('boost', required: false, modules: ['unit_test_framework'], static: false)
ntl = cc.find_library('ntl', required: false, has_headers: ['NTL/version.h'])

if boost_test.found()
  test_sources = files(
    'aes.cpp',
    # 'aes_prove.cpp',
    'bavc.cpp',
    'extended_tests.cpp',
    'fields.cpp',
    'fields_bf64.cpp',
    'fields_bf8.cpp',
    'hash_shake.cpp',
    'instances.cpp',
    'leaf_hash.cpp',
    'owf.cpp',
    'prg.cpp',
    'test_utils.cpp',
    'universal_hashing.cpp',
    'utils.cpp',
    'vole.cpp',
    'vole_hash.cpp',
  )
  test_deps = []
  test_defines = ['-DBOOST_TEST_DYN_LINK', '-DFAEST_TESTS']
  if ntl.found()
    test_deps += ntl
    test_defines += ['-DHAVE_NTL']
  endif

  foreach parameter_set : parameter_sets
    test_sources += configure_file(
      input: 'basic.cpp.in',
      output: 'faest_@0@_basic.cpp'.format(parameter_set.get('PARAM_L')),
      configuration: parameter_set,
    )
  endforeach

  extended_tests = executable(
    'test_extended_tests',
    test_sources,
    dependencies: [libfaest_static_dependency, boost_test] + test_deps,
    include_directories: include_directories,
    cpp_args: defines + cpp_flags + test_defines,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  test(
    'AES',
    extended_tests,
    args: ['-t', 'aes'],
    timeout: 6000,
  )
  # only useful for debugging
  # test(
  #   'AES prove',
  #   extended_tests,
  #   args: ['-t', 'test_aes_prove'],
  #   timeout: 6000,
  # )
  test(
    'SHAKE',
    extended_tests,
    args: ['-t', 'hash_shake'],
    timeout: 6000,
  )
  test(
    'Instances',
    extended_tests,
    args: ['-t', 'instances'],
    timeout: 6000,
  )
  test(
    'OWF',
    extended_tests,
    args: ['-t', 'owf'],
    timeout: 6000,
  )
  test(
    'PRG',
    extended_tests,
    args: ['-t', 'prgs'],
    timeout: 6000,
  )
  test(
    'VOLE hashing',
    extended_tests,
    args: ['-t', 'vole_hashing'],
    timeout: 6000,
  )
  test(
    'Leaf hashing',
    extended_tests,
    args: ['-t', 'leaf_hashing'],
    timeout: 6000,
  )
  test(
    'Universal hashing',
    extended_tests,
    args: ['-t', 'universal_hashing'],
    timeout: 6000,
  )
  test(
    'Utils',
    extended_tests,
    args: ['-t', 'utils'],
    timeout: 6000,
  )
  test(
    'BAVC',
    extended_tests,
    args: ['-t', 'bavc'],
    timeout: 6000,
  )
  test(
    'VOLE',
    extended_tests,
    args: ['-t', 'vole'],
    timeout: 6000,
  )
  test(
    'Field GF(2^8)',
    extended_tests,
    args: ['-t', 'fields_bf8'],
    timeout: 6000,
  )
  test(
    'Field GF(2^64)',
    extended_tests,
    args: ['-t', 'fields_bf64'],
    timeout: 6000,
  )
  test(
    'Fields GF(2^128), GF(2^192), GF(2^256)',
    extended_tests,
    args: ['-t', 'fields'],
    timeout: 6000,
  )
  foreach parameter_set : parameter_sets
    test(
      'FAEST_@0@'.format(parameter_set.get('PARAM')),
      extended_tests,
      args: ['-t', 'faest_@0@'.format(parameter_set.get('PARAM_L'))],
      timeout: 6000,
    )
  endforeach
endif

if get_option('tv-generators').enabled()
  test_defines = ['-DFAEST_TESTS']

  executable(
    'generate_bavc_tv',
    files('generate_bavc_tv.cpp', 'test_utils.cpp'),
    dependencies: [libfaest_static_dependency],
    include_directories: include_directories,
    cpp_args: defines + test_defines + cpp_flags,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  executable(
    'generate_prg_tv',
    files('generate_prg_tv.cpp'),
    dependencies: [libfaest_static_dependency],
    include_directories: include_directories,
    cpp_args: defines + test_defines + cpp_flags,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  executable(
    'generate_owf_tv',
    files('generate_owf_tv.cpp'),
    dependencies: [libfaest_static_dependency],
    include_directories: include_directories,
    cpp_args: defines + test_defines + cpp_flags,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  executable(
    'generate_vole_tv',
    files('generate_vole_tv.cpp', 'test_utils.cpp'),
    dependencies: [libfaest_static_dependency],
    include_directories: include_directories,
    cpp_args: defines + test_defines + cpp_flags,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  executable(
    'generate_leaf_hash_tv',
    files('generate_leaf_hash_tv.cpp'),
    dependencies: [libfaest_static_dependency],
    include_directories: include_directories,
    cpp_args: defines + test_defines + cpp_flags,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  executable(
    'generate_vole_hash_tv',
    files('generate_vole_hash_tv.cpp'),
    dependencies: [libfaest_static_dependency],
    include_directories: include_directories,
    cpp_args: defines + test_defines + cpp_flags,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  executable(
    'generate_field_tv',
    files('generate_field_tvs.cpp'),
    dependencies: [libfaest_static_dependency],
    include_directories: include_directories,
    cpp_args: defines + test_defines + cpp_flags,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )

  generate_faest_tv_sources = []
  foreach parameter_set : parameter_sets
    generate_faest_tv_sources += configure_file(
      input: 'generate_faest_tv.cpp.in',
      output: 'generate_faest_@0@_tv.cpp'.format(parameter_set.get('PARAM_L')),
      configuration: parameter_set,
    )
  endforeach
  executable(
    'generate_faest_tvs',
    files('generate_faest_tv.cpp') + generate_faest_tv_sources,
    dependencies: [libfaest_static_dependency],
    include_directories: include_directories,
    cpp_args: defines + test_defines + cpp_flags,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
endif