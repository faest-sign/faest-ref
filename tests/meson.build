ntl = cc.find_library('ntl', required: false, has_headers: ['NTL/version.h'])

if system_catch2.found()
  test_sources = files(
    'aes.cpp',
    # 'aes_prove.cpp',
    'bavc.cpp',
    'extended_tests.cpp',
    'fields_bf64.cpp',
    'fields_bf8.cpp',
    'hash_shake.cpp',
    'instances.cpp',
    'leaf_hash.cpp',
    'owf.cpp',
    'prg.cpp',
    'test_utils.cpp',
    'utils.cpp',
    'vole.cpp',
    'vole_hash.cpp',
  )
  if fields_impl != 'auto'
    test_sources += files('fields.cpp', 'universal_hashing.cpp')
  endif
  test_deps = []
  test_defines = ['-DFAEST_TESTS']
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

  field_test_objects = []
  if fields_impl == 'auto'
    foreach backend : field_backends
      backend_test_defines = defines + test_defines + [
        '-UFAEST_FIELDS',
        '-DFAEST_FIELDS=' + backend[1],
        '-DFAEST_FIELD_BACKEND=' + backend[0],
        '-DFAEST_TEST_FIELD_BACKEND_' + backend[0].to_upper(),
      ]
      if backend[0] == 'u64'
        backend_test_defines += '-DFAEST_FIELD_BACKEND_RAW'
      endif
      backend_tests = static_library(
        'field_tests_' + backend[0],
        files(
          'fields.cpp',
          'leaf_hash.cpp',
          'universal_hashing.cpp',
          'vole_hash.cpp',
        ),
        dependencies: [system_catch2] + test_deps,
        include_directories: include_directories,
        cpp_args: backend_test_defines + cpp_flags,
        override_options: ['b_lto=false'],
      )
      field_test_objects += backend_tests.extract_all_objects(recursive: false)
    endforeach
  endif

  extended_tests = executable(
    'test_extended_tests',
    test_sources,
    objects: field_test_objects,
    dependencies: [libfaest_static_dependency, system_catch2] + test_deps,
    include_directories: include_directories,
    cpp_args: defines + cpp_flags + test_defines,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  test(
    'AES',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[aes]'],
    timeout: 6000,
  )
  # only useful for debugging
  # test(
  #   'AES prove',
  #   extended_tests,
  #   protocol: 'tap',
  #   args: ['--reporter', 'TAP', '[test_aes_prove]'],
  #   timeout: 6000,
  # )
  test(
    'SHAKE',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[hash_shake]'],
    timeout: 6000,
  )
  test(
    'Instances',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[instances]'],
    timeout: 6000,
  )
  test(
    'OWF',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[owf]'],
    timeout: 6000,
  )
  test(
    'PRG',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[prgs]'],
    timeout: 6000,
  )
  test(
    'VOLE hashing',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[vole_hashing]'],
    timeout: 6000,
  )
  test(
    'Leaf hashing',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[leaf_hashing]'],
    timeout: 6000,
  )
  if fields_impl != 'auto'
    test(
      'Universal hashing',
      extended_tests,
      protocol: 'tap',
      args: ['--reporter', 'TAP', '[universal_hashing]'],
      timeout: 6000,
    )
  endif
  test(
    'Utils',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[utils]'],
    timeout: 6000,
  )
  test(
    'BAVC',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[bavc]'],
    timeout: 6000,
  )
  test(
    'VOLE',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[vole]'],
    timeout: 6000,
  )
  test(
    'Field GF(2^8)',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[fields_bf8]'],
    timeout: 6000,
  )
  test(
    'Field GF(2^64)',
    extended_tests,
    protocol: 'tap',
    args: ['--reporter', 'TAP', '[fields_bf64]'],
    timeout: 6000,
  )
  if fields_impl != 'auto'
    test(
      'Fields GF(2^128), GF(2^192), GF(2^256)',
      extended_tests,
      protocol: 'tap',
      args: ['--reporter', 'TAP', '[fields]'],
      timeout: 6000,
    )
  endif
  if fields_impl == 'auto'
    test(
      'AES constraints (backends)',
      extended_tests,
      protocol: 'tap',
      args: ['--reporter', 'TAP', '[aes_backends]'],
      timeout: 6000,
    )
    foreach backend : field_backends
      foreach suite : [
        ['Fields', 'fields'],
        ['VOLE hashing', 'vole_hashing'],
        ['Leaf hashing', 'leaf_hashing'],
        ['ZK hashing', 'universal_hashing'],
      ]
        test(
          suite[0] + ' (' + backend[0] + ')',
          extended_tests,
          protocol: 'tap',
          args: ['--reporter', 'TAP', '[' + backend[0] + '/' + suite[1] + ']'],
          timeout: 6000,
        )
      endforeach
    endforeach
  endif

  foreach parameter_set : parameter_sets
    test(
      'FAEST_@0@'.format(parameter_set.get('PARAM')),
      extended_tests,
      protocol: 'tap',
      args: ['--reporter', 'TAP', '[faest_@0@]'.format(parameter_set.get('PARAM_L'))],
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
