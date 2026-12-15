# amuse-nbody7

AMUSE community-code interface for [NBODY7](https://github.com/sambaranb/updated-nbody7),
S. Aarseth's direct N-body integrator with ARCHAIN post-Newtonian chain
regularization. The interface wraps NBODY7 behind an MPI-IPC AMUSE
worker and ships the integrator side-by-side as separate wheels: four
single-process variants and an MPI-parallel worker.

References:

S. J. Aarseth, Gravitational N-Body Simulations, by Sverre J. Aarseth, pp. 430. ISBN 0521432723. Cambridge, UK: Cambridge University Press, November 2003. (2003) p. 430 [Handbook of numerical alorithms in NBODY6/7]

S. J. Aarseth, MNRAS 422, 841 (2012), arXiv:1202.4688 [astro-ph.SR] [Original NBODY7 paper]

S. Banerjee, K. Belczynski, C. L. Fryer, P. Berczik, J. R. Hurley, R. Spurzem, and L. Wang, A&A 639, A41 (2020), arXiv:1902.07718 [astro-ph.SR] [Various updates to NBODY7, included in this version]

S. Banerjee, MNRAS 500, 3002 (2021), arXiv:2004.07382 [astro-ph.HE] [Various updates to NBODY7, included in this version]


## Variants

| Wheel                  | Worker binary           | Build requirements                  |
|------------------------|-------------------------|-------------------------------------|
| `amuse-nbody7`         | `nbody7_worker`         | Fortran + C++ compiler              |
| `amuse-nbody7-sse`     | `nbody7_sse_worker`     | x86 with SSE2 (any modern Intel/AMD)|
| `amuse-nbody7-avx`     | `nbody7_avx_worker`     | x86 with AVX/AVX2                   |
| `amuse-nbody7-gpu`     | `nbody7_gpu_worker`     | CUDA toolkit + NVIDIA cuda-samples  |
| `amuse-nbody7-mpi`     | `nbody7_mpi_worker`     | Fortran + C++ compiler, MPI         |

The base `amuse-nbody7` wheel ships the Python interface and the cpu
worker. The variant wheels (`-sse`, `-avx`, `-gpu`, `-mpi`) are
binary-only — they install just their `nbody7_<v>_worker` binary into
the same `amuse_nbody7` namespace and declare `amuse-nbody7` as a
dependency. Once installed, a user picks a variant per simulation:

```python
from amuse.community.nbody7 import Nbody7
sim = Nbody7(mode="gpu")   # or "cpu" (default), "sse", "avx"
sim = Nbody7(number_of_workers=4)   # MPI-parallel cpu worker, 4 processes
```

## MPI-parallel worker (`amuse-nbody7-mpi`)

`nbody7_mpi_worker` is the cpu variant built with NBODY7's internal MPI
parallelisation (the `mpi-cpu` build of the `mpi-parallel` branch; design
and validation in the repository's `mpi_design/`). Asking for more than
one worker process selects it automatically:

```python
sim = Nbody7(converter, number_of_workers=4)   # 4 MPI processes
sim = Nbody7(converter, mode="mpi")            # the MPI worker on 1 process
```

AMUSE starts `number_of_workers` processes and sends every call to all
of them, so each process holds an identical copy of the particle state.
The expensive loops (regular and irregular forces, the O(N²) start-up,
the energy check) are split between the processes and their results
gathered after each step; KS, chain and stellar-evolution work is
repeated on every process. Only process 0 writes NBODY7's output files
(the others write to `/dev/null`), so all processes share one run
directory.

* **Results are bit-identical** to the serial cpu worker for any number
  of workers, provided each process runs one OpenMP thread. If
  `OMP_NUM_THREADS` is not set, the worker uses one thread per process
  and says so in its output. Setting `OMP_NUM_THREADS` > 1 gives hybrid
  MPI + OpenMP, which is not bit-identical and has not been tested
  through AMUSE.
* **CPU only:** `mode="sse"`, `"avx"` or `"gpu"` together with
  `number_of_workers > 1` raises an `AmuseException` before any process
  starts.
* **Install and test:** `make install-amuse-nbody7-mpi` (after the base
  wheel), then
  `OMP_NUM_THREADS=1 python -m pytest --run-slow --workers=4 tests/test_nbody7.py`.
* **Diagnostics with more than one process:** `NBSTAT` (neighbour-number
  histogram) and the FPOLY0 `OVERFLOW!` warnings in `fort.41` cover only
  process 0's share of the particles. The other output files (`OUT3`,
  `OUT33`, `fort.31`, ...) are byte-identical to a serial run.
* Each process holds the whole system, so the memory per process equals
  that of the serial worker.

Measured speed-up (Apple M4 Pro, 10 performance cores, Dec 2026;
equal-mass Plummer, default parameters, `OMP_NUM_THREADS=1`; "start-up"
is the first `evolve_model` call's initialisation, "total" includes the
~2.2 s worker launch):

| N (end time)    | processes | start-up | integration | total   | speed-up (total) |
|-----------------|-----------|----------|-------------|---------|------------------|
| 10 000 (T=4)    | 1         | 1.8 s    | 24.0 s      | 27.9 s  | 1.00             |
|                 | 2         | 0.95 s   | 13.9 s      | 17.0 s  | 1.64             |
|                 | 4         | 0.50 s   | 8.9 s       | 11.6 s  | 2.40             |
|                 | 8         | 0.33 s   | 7.0 s       | 9.5 s   | 2.93             |
| 50 000 (T=0.5)  | 1         | 44.1 s   | 76.6 s      | 122.9 s | 1.00             |
|                 | 2         | 22.4 s   | 41.1 s      | 65.7 s  | 1.87             |
|                 | 4         | 11.6 s   | 23.1 s      | 36.9 s  | 3.33             |
|                 | 8         | 6.6 s    | 16.0 s      | 24.9 s  | 4.93             |

The gain grows with N; for small systems the fixed launch cost
dominates. The timing and equivalence scripts are in
`AMUSE_share/tests_extra/` (`nb7_mpi_perf.py`, `nb7_mpi_equiv.py`).

## Default change: RMIN and DTMIN (Dec 2026)

The close-encounter defaults are now `RMIN = 1e-4` and `DTMIN = 1e-5`
(N-body units), values typical of NBODY6/7 production runs. They were
`0.01` and `1e-4`, with which wide hyperbolic fly-bys were
KS-regularised: at N = 50 000, 1257 regularisations in 0.5 N-body time
against 9 with the new values. The serial integration took 27% less time,
and the MPI worker's 8-process integration speed-up rose from 1.8x to
4.8x. For small systems (500 and 1000 bodies, to T = 10) the new values
cost neither accuracy nor speed. Runs that rely on the defaults therefore give different results
than before. To reproduce an older run, set the old values:

```python
sim.parameters.RMIN = 0.01
sim.parameters.DTMIN = 1.0e-4
```

## Quick start

After extracting the source tarball into AMUSE's `src/` (or
`packages/`):

```bash
make demo-cpu                                  # build + test the cpu variant
make demo-sse                                  # cpu + sse
make demo-avx                                  # cpu + avx
make demo-gpu SDK_PATH=$HOME/src/cuda-samples  # cpu + gpu (see GPU note below)
make demo-all  [SDK_PATH=...]                  # all variants (gpu only if SDK_PATH set)
make demo-help                                 # short help
```

Each `demo-<variant>` target installs the matching wheel (plus the base
wheel for the SIMD/GPU variants) and runs the pytest sweep
(`tests/test_nbody7.py`, 11 tests) against that variant via
`pytest --mode=<variant>`. The base install is idempotent, so the
targets compose cleanly.

**Why `demo-sse / -avx / -gpu` build the cpu worker too.** The base
`amuse-nbody7` wheel ships the shared Python interface *together with*
the cpu worker (`nbody7_worker`) as a wheel artifact — variant wheels
declare `amuse-nbody7` as a `dependencies` entry, so the base install
must complete before any variant can be pip-installed, and that base
install builds `nbody7_worker`. So compiling cpu first under
`demo-gpu` (or `-sse`, `-avx`) is expected behaviour, not a sign of
variant contamination. The pytest sweep that follows runs strictly
against the requested variant's binary via `--mode=<variant>`.

## Manual build + test (à la carte)

If you want to install and test just one variant by hand — for example
to iterate on a single SIMD path or to run pytest with custom flags —
the underlying steps the demo targets wrap are:

```bash
# Base wheel (required, ships the Python interface + cpu worker):
make install-amuse-nbody7

# SIMD variants (each needs the base wheel installed first):
make install-amuse-nbody7-sse
make install-amuse-nbody7-avx

# GPU variant (also needs the base wheel; see SDK_PATH note below):
make install-amuse-nbody7-gpu SDK_PATH=$HOME/src/cuda-samples

# MPI-parallel worker (also needs the base wheel):
make install-amuse-nbody7-mpi

# Run the pytest sweep against a specific variant. Choose your own
# workdir so NBODY7's diagnostic files don't land in the source tree.
mkdir -p /tmp/nb7_check && cd /tmp/nb7_check
python -m pytest --verbose --run-slow --mode=cpu /path/to/amuse_nbody7/tests/test_nbody7.py
python -m pytest --verbose --run-slow --mode=sse /path/to/amuse_nbody7/tests/test_nbody7.py
python -m pytest --verbose --run-slow --mode=avx /path/to/amuse_nbody7/tests/test_nbody7.py
python -m pytest --verbose --run-slow --mode=gpu /path/to/amuse_nbody7/tests/test_nbody7.py
OMP_NUM_THREADS=1 python -m pytest --verbose --run-slow --workers=4 /path/to/amuse_nbody7/tests/test_nbody7.py
```

The `--mode=<v>` flag (handled by `tests/conftest.py`) monkey-patches
`Nbody7Interface` / `Nbody7` to default to that variant, so the same
11-test sweep exercises whichever worker is selected. `--workers=N`
does the same for the number of worker processes (N > 1 runs the MPI
worker; `--mode=mpi` runs it on one process).

## GPU variant: SDK_PATH is required

`lib/gpunb.velocity.cu` and `lib/gpupot.gpu.cu` `#include <helper_cuda.h>`
from NVIDIA's [cuda-samples](https://github.com/NVIDIA/cuda-samples)
repo. The conda CUDA toolkit does **not** ship cuda-samples, so the GPU
build needs you to pass an explicit path:

```bash
git clone https://github.com/NVIDIA/cuda-samples ~/src/cuda-samples
make demo-gpu SDK_PATH=~/src/cuda-samples
```

If `SDK_PATH` is not set, `make demo-gpu` (and `make demo-all` for the
GPU portion) prints an error and exits.

## Worker output and demo workdir

NBODY7 writes diagnostics (`CMPACT`, `NBSTAT`, `OUT3`, `OUT33`,
`fort.41`, `fort.992`, `STOP*`, `run.out`, `err.out`) on fixed unit
numbers in the worker's current directory. To keep the source tree
clean, the demo targets chdir into a per-variant workdir before
invoking pytest:

```
demo_workdir/
├── cpu/   # cpu run artifacts (+ test/ archive sub-dir)
├── sse/
├── avx/
└── gpu/
```

Override the location with `make demo-cpu DEMO_WORKDIR=/scratch/...`.
`make clean` removes `demo_workdir/` along with the build artifacts.

## Numerical-equivalence sign-off (May 2026)

The four variants have been runtime-verified for numerical equivalence
on four hosts (energy conservation `|ΔE/E|` in 1e-6 – 3e-5 over a
128-body Plummer to T=3, IC bit-identical across variants):

| Host                          | CPU | SSE | AVX | GPU |
|-------------------------------|-----|-----|-----|-----|
| NVIDIA A40 (sm_86)            | ✓   | ✓   | ✓   | ✓   |
| NVIDIA RTX 2080 (sm_75)       | ✓   | ✓   | ✓   | ✓   |
| Linux x86_64 (no GPU)         | ✓   | ✓   | ✓   | —   |
| Apple Silicon M4 Pro (macOS)  | ✓   | —   | —   | —   |

(SIMD variants are x86-only; Metal port for Apple Silicon is in
progress upstream but AMUSE has no Metal infrastructure yet.) The AVX
kernel produces `|ΔE/E|` ~5–10× larger than CPU/SSE/GPU but still well
below test tolerance.

## Known notes

* **GPU on Turing (sm_75) and older:** the GPU2 Makefile gates
  `-DWITH_MAX_THREADS` on `NVCC_ARCH >= 86`. Below that, the CUDA
  threads-per-block falls back to `NTHREAD=64`; without the gate,
  `NTHREAD=128` trips `cudaErrorIllegalAddress` on Turing.
* **`Opening GPUIRR lib. SSE ver.` under the gpu variant** is expected:
  upstream NBODY7 pairs `gpunb=GPU` with `gpuirr=SSE`, keeping
  irregular forces on the CPU SSE path even in GPU builds.
* **AMUSE's `AMUSE_CUDA` macro** detects nvcc and sets `CUDA_TK` /
  `NVCC`, but on some hosts leaves `CUDA_FLAGS` / `CUDA_LDFLAGS` empty.
  The gpu worker rule adds explicit `-L $(CUDA_TK)/lib
  -L $(CUDA_TK)/lib64 -lcudart` on top of `$(CUDA_LDFLAGS)` so the link
  succeeds regardless.
