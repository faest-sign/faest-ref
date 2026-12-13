ntl = cc.find_library('ntl', required: false, has_headers: ['NTL/version.h'])

if catch2_tests.found()
  catch2_test_args = [
    '--reporter', 'TAP',
    '--allow-running-no-tests',
    '--warn', 'UnmatchedTestSpec',
  ]
  test_sources = files(
    'aes.cpp',
    # 'aes_prove.cpp',
    'bavc.cpp',
    'extended_tests.cpp',
    'fields_bf64.cpp',
    'fields_bf8.cpp',
    'hash_shake.cpp',
    'instances.cpp',
    'owf.cpp',
    'prg.cpp',
    'test_utils.cpp',
    'utils.cpp',
    'vole.cpp',
  )
  if fields_impl != 'auto'
    test_sources += files(
      'fields.cpp',
      'leaf_hash.cpp',
      'universal_hashing.cpp',
      'vole_hash.cpp',
    )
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
    foreach backend : field_test_backends
      backend_test_defines = defines + test_defines + field_backend_test_defines + [
        '-DFAEST_FIELDS=FAEST_FIELDS_USE_@0@'.format(backend.to_upper()),
        '-DFAEST_FIELD_BACKEND=@0@'.format(backend),
        '-DFAEST_TEST_FIELD_BACKEND_@0@'.format(backend.to_upper()),
      ]
      backend_test_sources = files(
        'fields.cpp',
        'leaf_hash.cpp',
        'universal_hashing.cpp',
        'vole_hash.cpp',
      )
      if backend != 'u64'
        backend_test_sources += files('aes_prover_verifier.cpp')
        backend_test_defines += '-DFAEST_TEST_REFERENCE_BACKEND=u64'
      endif
      backend_tests = static_library(
        'field_tests_@0@'.format(backend),
        backend_test_sources,
        dependencies: [catch2_tests] + test_deps,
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
    dependencies: [libfaest_static_dependency, catch2_tests] + test_deps,
    include_directories: include_directories,
    cpp_args: defines + cpp_flags + test_defines,
    link_args: linker_flags,
    override_options: ['b_lto=false'],
  )
  test(
    'AES',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[aes]'],
    timeout: 6000,
  )
  # only useful for debugging
  # test(
  #   'AES prove',
  #   extended_tests,
  #   protocol: 'tap',
  #   args: catch2_test_args + ['[test_aes_prove]'],
  #   timeout: 6000,
  # )
  test(
    'SHAKE',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[hash_shake]'],
    timeout: 6000,
  )
  test(
    'Instances',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[instances]'],
    timeout: 6000,
  )
  test(
    'OWF',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[owf]'],
    timeout: 6000,
  )
  test(
    'PRG',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[prgs]'],
    timeout: 6000,
  )
  test(
    'Utils',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[utils]'],
    timeout: 6000,
  )
  test(
    'BAVC',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[bavc]'],
    timeout: 6000,
  )
  test(
    'VOLE',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[vole]'],
    timeout: 6000,
  )
  test(
    'Field GF(2^8)',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[fields_bf8]'],
    timeout: 6000,
  )
  test(
    'Field GF(2^64)',
    extended_tests,
    protocol: 'tap',
    args: catch2_test_args + ['[fields_bf64]'],
    timeout: 6000,
  )
  if fields_impl != 'auto'
    test(
      'Fields GF(2^128), GF(2^192), GF(2^256)',
      extended_tests,
      protocol: 'tap',
      args: catch2_test_args + ['[fields]'],
      timeout: 6000,
    )
    test(
      'VOLE hashing',
      extended_tests,
      protocol: 'tap',
      args: catch2_test_args + ['[vole_hashing]'],
      timeout: 6000,
    )
    test(
      'Leaf hashing',
      extended_tests,
      protocol: 'tap',
      args: catch2_test_args + ['[leaf_hashing]'],
      timeout: 6000,
    )
    test(
      'Universal hashing',
      extended_tests,
      protocol: 'tap',
      args: catch2_test_args + ['[universal_hashing]'],
      timeout: 6000,
    )
  else
    foreach backend : field_test_backends
      suites = [
        ['Fields', 'fields'],
        ['VOLE hashing', 'vole_hashing'],
        ['Leaf hashing', 'leaf_hashing'],
        ['ZK hashing', 'universal_hashing'],
      ]
      if backend != 'u64'
        suites += [['AES prover/verifier', 'aes_prover_verifier']]
      endif
      foreach suite : suites
        test(
          '@0@ (@1@)'.format(suite[0], backend),
          extended_tests,
          protocol: 'tap',
          args: catch2_test_args + ['[@0@/@1@]'.format(backend, suite[1])],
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
      args: [
        '--reporter', 'TAP',
        '[faest_@0@]'.format(parameter_set.get('PARAM_L')),
      ],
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
