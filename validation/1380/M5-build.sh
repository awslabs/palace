set -e
export PATH="$PWD/env/bin:$PATH" FC="$PWD/env/bin/arm64-apple-darwin20.0.0-gfortran" CC=/usr/bin/clang CXX=/usr/bin/clang++ OPENBLAS_DIR="$PWD/env" SDKROOT=$(xcrun --show-sdk-path) OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -S src -B build -DCMAKE_INSTALL_PREFIX=$PWD/install -DCMAKE_OSX_SYSROOT="$SDKROOT" -DPALACE_WITH_SLEPC=OFF -DPALACE_WITH_ARPACK=ON -DPALACE_WITH_CUDA=OFF -DPALACE_WITH_LIBXSMM=OFF -DPALACE_MFEM_USE_EXCEPTIONS=ON
make -C build -j6 palace-tests
install/bin/palace-unit-tests 'pml_waveguide_fd_synth,[waveportoperator]' >serial.log 2>&1
mpiexec -n 2 install/bin/palace-unit-tests 'pml_waveguide_fd_synth,[waveportoperator]' >mpi.log 2>&1
