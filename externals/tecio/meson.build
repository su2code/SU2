# Boost is shipped as boost.tar.gz and extracted next to it on first configure. The extracted
# copy is stamped with the archive's hash, so that it is replaced whenever boost.tar.gz changes
# (e.g. when patched headers are committed); otherwise an existing checkout would keep using
# stale headers from an older archive.
boost_archive_hash = fsmod.hash('boost.tar.gz', 'sha256')
boost_stamp = 'boost' / '.su2_archive_sha256'
boost_up_to_date = fsmod.is_dir('boost') and fsmod.is_file(boost_stamp)
if boost_up_to_date
  boost_up_to_date = fsmod.read(boost_stamp).strip() == boost_archive_hash
endif

if not boost_up_to_date
  message('Extracting boost ...')
  run_command(python, '-c', 'import shutil, sys; shutil.rmtree(sys.argv[1], ignore_errors=True)',
              meson.current_source_dir() / 'boost', check: true)
  extract_boost = run_command(python,
                              script_path / 'extract_file.py',
                              'boost.tar.gz',
                              meson.current_source_dir(), check: true)
  # The archive's old timestamps are kept on extraction; touch the files so that objects built
  # against a previous copy are recompiled, then record which archive this copy came from.
  run_command(python, '-c', '''
import os, sys
for root, _, files in os.walk(sys.argv[1]):
  for f in files:
    os.utime(os.path.join(root, f))
open(sys.argv[2], "w").write(sys.argv[3] + "\n")
''', meson.current_source_dir() / 'boost', meson.current_source_dir() / boost_stamp,
              boost_archive_hash, check: true)
else
  message('Boost sources found.')
endif

if mpi
  subdir('teciompisrc')
  su2_deps += teciompi_dep
  su2_cpp_args += ['-DHAVE_TECIO', '-DTECIOMPI']
else
  subdir('teciosrc')
  pthread_dep = dependency('threads')
  su2_deps += [tecio_dep, pthread_dep]
  su2_cpp_args += '-DHAVE_TECIO'
endif
