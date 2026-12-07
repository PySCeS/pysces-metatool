project(
  'pysces-metatool',
  'cpp',
  version: '0.8.0',
  license: 'BSD-2-Clause',
  meson_version: '>= 1.2.3',
  # MSVC: link the C++ runtime statically, so the executables run without
  # the Visual C++ Redistributable. Ignored by other compilers.
  default_options: ['b_vscrt=mt'],
)

py = import('python').find_installation(pure: false)
cpp = meson.get_compiler('cpp')

# The MetaTool sources predate const-correct string literals; silence that noise.
metatool_args = cpp.get_supported_arguments('-Wno-write-strings', '-Wno-deprecated')
if cpp.get_argument_syntax() == 'msvc'
  metatool_args += '-D_CRT_SECURE_NO_WARNINGS'
endif

install_dir = py.get_install_dir() / 'pysces_metatool'

# meta43_int and meta43_double are standalone programs that PySCeS runs
# through PyscesLink.METATOOLlink. -O2 is the optimisation level their
# output was verified at against the original -O0 build. Their -Wall and
# -O2 -Wmaybe-uninitialized warnings were audited (style only, no
# uninitialised reads under MemorySanitizer), so warnings are off.
foreach kind : ['int', 'double']
  executable(
    'meta43_' + kind,
    'src/meta4.3_' + kind + '_gcc4.3.2.cpp',
    cpp_args: metatool_args,
    override_options: ['optimization=2', 'warning_level=0'],
    install: true,
    install_dir: install_dir,
  )
endforeach

py.install_sources(
  'pysces_metatool/__init__.py',
  'pysces_metatool/readme.txt',
  subdir: 'pysces_metatool',
)

# Tests and their reference data: pytest --pyargs pysces_metatool
install_subdir(
  'pysces_metatool/tests',
  install_dir: install_dir,
  exclude_directories: ['__pycache__'],
  install_tag: 'tests',
)
