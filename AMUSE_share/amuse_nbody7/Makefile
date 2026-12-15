ifneq (,$(filter-out clean distclean, $(MAKECMDGOALS)))
include support/config.mk
endif


# Detecting dependencies
support/config.mk:
	cd support && ./configure


# Obtaining the code
#
# Two modes: local-rsync (for private development, currently active) and
# github-tarball (for public release, currently commented out). Switch by
# uncommenting the tarball rules and removing the sync-src rule when going
# public.
VERSION = 3e9ed7357c80ba4cedc84fe5c053b9ce42654d97

# --- Local-rsync mode (private development) ---------------------------------
# Sync from the developer's working tree on every build so local edits on the
# mpi-parallel branch are always picked up. `sync-src' is .PHONY so it always
# runs; the order-only dependency below ensures the sync happens before the
# inner build but does not cause unnecessary rebuilds based on timestamps.
#LOCAL_NBODY7_TREE = /Users/sambaran/updated-nbody7
#
#.PHONY: sync-src
#sync-src:
#	@mkdir -p src/updated-nbody7-$(VERSION)
#	rsync -a --delete \
#	    --exclude='.git' \
#	    --exclude='GPU2/lib/.claude' \
#	    --exclude='*.o' --exclude='*.mod' --exclude='*.a' \
#	    --exclude='*.air' --exclude='*.metallib' \
#	    --exclude='default.profraw' \
#	    $(LOCAL_NBODY7_TREE)/ src/updated-nbody7-$(VERSION)/
#
#src/updated-nbody7-$(VERSION): sync-src

# --- GitHub-tarball mode (public release) -----------------------------------
# Uncomment the rules below and remove the sync-src rule above when publishing.
#
# The archive is named after VERSION, so bumping VERSION downloads the new
# source instead of silently reusing an archive left by an earlier VERSION.
# The download goes to a temporary file that is kept only if tar can read it:
# $(DOWNLOAD) is `curl -L`, which exits 0 on HTTP errors, and would otherwise
# store GitHub's "Not Found" page (e.g. for a commit that is not pushed yet)
# where every later build would reuse it. An existing tree of the same VERSION
# is replaced when the archive is newer, so re-extraction cannot fail on it.
NBODY7_TARBALL = nbody7-$(VERSION).tar.gz

$(NBODY7_TARBALL):
	$(DOWNLOAD) https://github.com/sambaranb/updated-nbody7/archive/$(VERSION).tar.gz >$@.tmp
	@tar tzf $@.tmp >/dev/null 2>&1 || { rm -f $@.tmp; \
	    echo "ERROR: no readable NBODY7 source archive for VERSION=$(VERSION);" >&2; \
	    echo "       check that this commit is pushed to GitHub, and the network." >&2; \
	    exit 1; }
	mv $@.tmp $@

src/updated-nbody7-$(VERSION): $(NBODY7_TARBALL)
	rm -rf $@
	tar zxf $<
	touch updated-nbody7-$(VERSION)
	mv updated-nbody7-$(VERSION) src


# Building the code into a static library
#
# v1 scope: NBODY7 behind an MPI-IPC AMUSE worker, with cpu/sse/avx/gpu
# variants built side-by-side as separate per-variant wheels. The flags
# below are variant-agnostic and apply to interface.f90 / nbody7_worker.f90
# compilation; per-variant differences (CUDA libs for gpu, SIMD compiler
# flags for sse/avx) are scoped via target-specific variables on the
# worker rules below. The other flags referenced by the AMUSE Makefile
# template (HDF5, GSL, BLAS/LAPACK, SAPPORO_LIGHT, G6LIB, SIMPLE_HASH,
# STOPCONDMPI, AMUSE_MPI, NETCDF4, MPFR, GMP, FFTW, OPENMP_CFLAGS/CXXFLAGS)
# are not used by NBODY7 and have been removed as dead references.

DEPFLAGS += $(STOPCOND_CFLAGS)
DEPFLAGS += $(FORSOCKETS_CFLAGS)
DEPFLAGS += $(OPENMP_FCFLAGS)

# Where the NBODY7 source headers (common6.h, amuse.h) live after the
# upstream tree has been synced/extracted into src/. interface.f90 uses
# bare `include 'common6.h'` / `include 'amuse.h'`, resolved via this -I.
DEPFLAGS += -Isrc/updated-nbody7-$(VERSION)/Block

CFLAGS  += $(DEPFLAGS)
FCFLAGS += $(DEPFLAGS)

LDLIBS += -lm $(STOPCOND_LIBS)
LDLIBS += $(FORSOCKETS_LIBS)

# Each libnbody7_<variant>.a contains C++ object files (gpunb*.cpp,
# gpupot*.cpp, cnbint*.cpp, cxvpred.cpp, wtime.cpp, gpuirr*.cpp) and
# OpenMP-annotated Fortran (intgrt.omp.f). The Fortran-driven worker
# link therefore needs the C++ standard library and the OpenMP runtime
# explicitly. -lc++ is the clang/libc++ name on macOS (Apple and
# conda-clang). -lstdc++ is the GCC/libstdc++ name on Linux.
ifeq ($(shell uname -s),Darwin)
LDLIBS += -lc++
else
LDLIBS += -lstdc++
endif
LDLIBS += -fopenmp


# Per-variant static libraries built by src/Makefile. Each worker links
# against exactly one of these. .PHONY so that the inner make is always
# re-entered (it owns its own dependency tracking against the upstream
# tree, and the wildcard archive recipe must re-evaluate each time).
#
# These are explicit rules rather than a single src/libnbody7_%.a:
# pattern rule because GNU Make disables pattern-rule matching for any
# target declared .PHONY. Using a pattern rule with .PHONY would silently
# skip the codelib build and leave the worker link to fail on a missing
# archive.
.PHONY: src/libnbody7_cpu.a src/libnbody7_sse.a src/libnbody7_avx.a src/libnbody7_gpu.a
.PHONY: src/libnbody7_mpi-cpu.a

# The explicit `all` goal is required: src/Makefile (and ../support/config.mk
# below it) only includes config.mk when MAKECMDGOALS contains something
# other than clean/distclean. Omitting `all` leaves MAKECMDGOALS empty in
# the sub-make, which silently skips the include and produces empty
# MPIFC / FC / CXX / AR / RANLIB and a broken upstream invocation.
src/libnbody7_cpu.a: | src/updated-nbody7-$(VERSION)
	$(MAKE) -C src -j $(CPU_COUNT) VERSION=$(VERSION) VARIANT=cpu all

src/libnbody7_sse.a: | src/updated-nbody7-$(VERSION)
	$(MAKE) -C src -j $(CPU_COUNT) VERSION=$(VERSION) VARIANT=sse all

src/libnbody7_avx.a: | src/updated-nbody7-$(VERSION)
	$(MAKE) -C src -j $(CPU_COUNT) VERSION=$(VERSION) VARIANT=avx all

src/libnbody7_gpu.a: | src/updated-nbody7-$(VERSION)
	$(MAKE) -C src -j $(CPU_COUNT) VERSION=$(VERSION) VARIANT=gpu all

src/libnbody7_mpi-cpu.a: | src/updated-nbody7-$(VERSION)
	$(MAKE) -C src -j $(CPU_COUNT) VERSION=$(VERSION) VARIANT=mpi-cpu all


# Building the workers
#
# nbody7_worker.f90 and interface.f90 are variant-agnostic: the same
# Fortran glue and the same Nbody7Interface class signatures work for
# every variant. The variant difference is purely which compiled NBODY7
# routines (cpu/sse/avx/gpu) the worker contains, set at link time by
# linking against a different libnbody7_<variant>.a.
nbody7_worker.f90: interface.py
	amusifier --type=f90 interface.py Nbody7Interface -o $@

nbody7_worker.o: nbody7_worker.f90
	$(MPIFC) -c -o $@ $(FCFLAGS) $<

# interface.f90 includes common6.h and amuse.h from the synced upstream
# tree, so the sync (or tarball-extract) must complete first. Use an
# order-only prerequisite so the dep doesn't cause needless rebuilds.
interface.o: interface.f90 | src/updated-nbody7-$(VERSION)
	$(MPIFC) -ffixed-form -ffixed-line-length-none -o $@ -c $(FCFLAGS) $<

# Per-variant linked workers. Each spawns a separate Python-level
# selection via Nbody7Interface(mode=MODE_<variant>) which dispatches
# name_of_the_worker to the matching binary at runtime.
nbody7_worker:     interface.o nbody7_worker.o src/libnbody7_cpu.a
	$(MPIFC) -o $@ $(LDFLAGS) $^ $(LDLIBS)

nbody7_sse_worker: interface.o nbody7_worker.o src/libnbody7_sse.a
	$(MPIFC) -o $@ $(LDFLAGS) $^ $(LDLIBS)

nbody7_avx_worker: interface.o nbody7_worker.o src/libnbody7_avx.a
	$(MPIFC) -o $@ $(LDFLAGS) $^ $(LDLIBS)

# GPU worker additionally needs the CUDA runtime. AMUSE's AMUSE_CUDA m4
# macro is unreliable here: on at least one host it detected nvcc and set
# CUDA_TK / NVCC correctly but left CUDA_FLAGS and CUDA_LDFLAGS empty, so
# relying on $(CUDA_LDFLAGS) alone produces a link missing -lcudart and a
# wall of `undefined reference to cudaMalloc/cudaFree/...' errors. Add
# the libdir(s) and -lcudart explicitly so the link works whether or not
# CUDA_LDFLAGS got populated. Both /lib and /lib64 are passed because the
# conda CUDA toolkit layout has only lib/, while system installs use
# lib64/; ld silently skips nonexistent search dirs.
nbody7_gpu_worker: LDLIBS += $(CUDA_LDFLAGS) -L$(CUDA_TK)/lib -L$(CUDA_TK)/lib64 -lcudart
nbody7_gpu_worker: interface.o nbody7_worker.o src/libnbody7_gpu.a
	$(MPIFC) -o $@ $(LDFLAGS) $^ $(LDLIBS)

# MPI-parallel worker: the cpu variant with NBODY7's internal MPI
# parallelisation linked in (real GPU2/mpi_nbody.f in place of the no-op
# stub). Same Fortran glue as every other worker; interface.f90 calls
# NBODY_MPI_INIT in initialize_code, which is a no-op in the serial
# workers. Started by AMUSE with number_of_workers = N ranks, all of
# which execute every call (the generated worker broadcasts it), so each
# rank holds the full particle state and the force loops are split
# between ranks. Results are bit-identical for any N at one OpenMP
# thread per rank. MPIFC already links the MPI runtime.
nbody7_mpi_worker: interface.o nbody7_worker.o src/libnbody7_mpi-cpu.a
	$(MPIFC) -o $@ $(LDFLAGS) $^ $(LDLIBS)


%.o: %.f90
	$(MPIFC) -o $@ -c $(FCFLAGS) $<


# Which packages contain which workers?
amuse-nbody7_contains:     nbody7_worker
amuse-nbody7-sse_contains: nbody7_sse_worker
amuse-nbody7-avx_contains: nbody7_avx_worker
amuse-nbody7-gpu_contains: nbody7_gpu_worker
amuse-nbody7-mpi_contains: nbody7_mpi_worker


# Building and installing packages
develop-%: %_contains
	support/shared/uninstall.sh $*
	python -m pip install -e packages/$*

install-%: %_contains
	support/shared/uninstall.sh $*
	python -m pip install packages/$*

package-%: %_contains
	python3 -m pip install -vv --no-cache-dir --no-deps --no-build-isolation --prefix ${PREFIX} packages/$*

test-%:
	cd packages/$* && pytest


# Demo targets for AMUSE developers
#
# Each demo-<variant> target installs the matching wheel (plus the base
# `amuse-nbody7` wheel that ships the shared Python interface) and then
# runs the variant-specific pytest sweep (`--mode=<variant>`) against
# `tests/test_nbody7.py`. Base installation is idempotent, so re-running
# a demo target after a fresh source checkout is the standard smoke
# path.
#
# GPU variant: lib/gpunb.velocity.cu and lib/gpupot.gpu.cu include
# <helper_cuda.h> from NVIDIA's cuda-samples (https://github.com/NVIDIA/cuda-samples),
# which the conda CUDA toolkit does not ship. Clone the repo and pass
# `SDK_PATH=<clone>` on the make command line:
#
#     make demo-gpu SDK_PATH=$HOME/src/cuda-samples
#
# `demo-all` runs cpu+sse+avx in sequence, then gpu if SDK_PATH is set;
# otherwise it prints a skip notice so devs without an NVIDIA toolchain
# still get a clean three-variant pass.
.PHONY: demo-cpu demo-sse demo-avx demo-gpu demo-all demo-help

PYTEST       ?= python -m pytest --verbose --run-slow
DEMO_WORKDIR ?= demo_workdir

# NBODY7 opens its diagnostic streams (CMPACT, NBSTAT, OUT3, fort.41,
# fort.992, STOP*, run.out, err.out, ...) on fixed unit numbers in the
# worker's CWD. Running pytest from the package root would therefore
# dump those files (and the suite's `test/` archive sub-dir) into the
# AMUSE source tree. Instead, each demo target chdirs into a per-variant
# workdir under `$(DEMO_WORKDIR)/` and invokes pytest with the absolute
# path to the test file. The test suite's `_archive_nbody7_outputs`
# helper moves stale outputs to `<workdir>/test/` between runs, so each
# variant's artifacts end up under `$(DEMO_WORKDIR)/<v>/test/`. Wipe
# everything with `make clean`.
demo-cpu:
	$(MAKE) install-amuse-nbody7
	mkdir -p $(DEMO_WORKDIR)/cpu
	cd $(DEMO_WORKDIR)/cpu && $(PYTEST) --mode=cpu $(CURDIR)/tests/test_nbody7.py

demo-sse:
	$(MAKE) install-amuse-nbody7
	$(MAKE) install-amuse-nbody7-sse
	mkdir -p $(DEMO_WORKDIR)/sse
	cd $(DEMO_WORKDIR)/sse && $(PYTEST) --mode=sse $(CURDIR)/tests/test_nbody7.py

demo-avx:
	$(MAKE) install-amuse-nbody7
	$(MAKE) install-amuse-nbody7-avx
	mkdir -p $(DEMO_WORKDIR)/avx
	cd $(DEMO_WORKDIR)/avx && $(PYTEST) --mode=avx $(CURDIR)/tests/test_nbody7.py

demo-gpu:
	@if [ -z "$(SDK_PATH)" ]; then \
	    echo ""; \
	    echo "ERROR: demo-gpu requires SDK_PATH=/path/to/cuda-samples."; \
	    echo "  Clone https://github.com/NVIDIA/cuda-samples and pass"; \
	    echo "  SDK_PATH=<clone-path> on the make command line, e.g.:"; \
	    echo "      make demo-gpu SDK_PATH=\$$HOME/src/cuda-samples"; \
	    echo ""; \
	    exit 1; \
	fi
	$(MAKE) install-amuse-nbody7
	$(MAKE) install-amuse-nbody7-gpu SDK_PATH=$(SDK_PATH)
	mkdir -p $(DEMO_WORKDIR)/gpu
	cd $(DEMO_WORKDIR)/gpu && $(PYTEST) --mode=gpu $(CURDIR)/tests/test_nbody7.py

demo-all: demo-cpu demo-sse demo-avx
	@if [ -n "$(SDK_PATH)" ]; then \
	    $(MAKE) demo-gpu SDK_PATH=$(SDK_PATH); \
	else \
	    echo ""; \
	    echo "demo-gpu skipped (SDK_PATH not set)."; \
	    echo "To include the GPU variant, rerun with:"; \
	    echo "    make demo-all SDK_PATH=/path/to/cuda-samples"; \
	    echo ""; \
	fi

demo-help:
	@echo "amuse-nbody7 demo targets:"
	@echo "  make demo-cpu                              build + test the cpu variant"
	@echo "  make demo-sse                              build + test the sse variant (also installs cpu base)"
	@echo "  make demo-avx                              build + test the avx variant (also installs cpu base)"
	@echo "  make demo-gpu SDK_PATH=<cuda-samples>      build + test the gpu variant (also installs cpu base)"
	@echo "  make demo-all  [SDK_PATH=<cuda-samples>]   all variants (gpu only if SDK_PATH set)"
	@echo ""
	@echo "NBODY7 worker output (CMPACT, NBSTAT, OUT3, fort.*, ...) is dumped into"
	@echo "  $(DEMO_WORKDIR)/<variant>/  (override with DEMO_WORKDIR=<path>)"
	@echo "and the test suite archives per-run artifacts to <workdir>/test/."
	@echo "Wipe everything with: make clean"


# Cleaning up
.PHONY: clean
clean:
	$(MAKE) -C src clean
	rm -rf *.o *.mod *worker* $(DEMO_WORKDIR)

# distclean also removes the downloaded NBODY7 archives (nbody7.tar.gz is the
# name used before the archive was named after VERSION) and the extracted or
# synced source trees, so the next build starts from a fresh download.
.PHONY: distclean
distclean: clean
	rm -f support/config.mk support/config.log support/config.status
	rm -rf support/autom4te.cache
	rm -f nbody7.tar.gz nbody7-*.tar.gz nbody7-*.tar.gz.tmp
	rm -rf src/updated-nbody7-*
