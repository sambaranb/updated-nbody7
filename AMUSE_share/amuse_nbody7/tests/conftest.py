"""
Local pytest configuration for amuse-nbody7 tests.

Adds three test-runner conveniences:

* ``--run-slow`` : opt in to the ``@pytest.mark.slow`` integration tests
  (the 100-body Plummer evolve, etc.) which are skipped by default.

* ``--show-worker`` : ask the slow test to construct the AMUSE code with
  ``redirection="none"`` so NBODY7's Fortran ``WRITE(6,...)`` output
  (input-parameter banner, abundance line, energy diagnostics, block-
  step traces) appears directly on the terminal. Implemented via the
  ``AMUSE_NBODY7_VERBOSE`` environment variable so it also works from
  plain Python scripts. Pair with pytest's own ``-s`` flag to disable
  pytest's stdout capture::

      pytest -s --show-worker --run-slow tests/test_nbody7.py

  Tip for keeping NBODY7's auto-generated output files (fort.7, fort.9
  Lagrangian radii, dump files, ...) out of the AMUSE source tree: cd
  to a scratch directory before invoking pytest. The MPI worker
  inherits the parent process's working directory, so::

      cd /Users/sambaran/NB6DATA/Test_nb7_amuse
      pytest -s --show-worker --run-slow \\
          /Users/sambaran/AMUSE/amuse-2026.3.0/src/amuse_nbody7/tests

* ``--mode={cpu,sse,avx,gpu,mpi}`` : run the suite against a specific
  variant worker. Default is ``cpu``, which keeps existing behaviour.
  With another value, every test that constructs ``Nbody7Interface()``
  or ``Nbody7(...)`` without passing ``mode=`` will spawn the matching
  ``nbody7_<variant>_worker``. The ``amuse-nbody7-<variant>`` wheel
  must be installed. To exercise all variants in one shot::

      for m in cpu sse avx; do
          pytest --mode=$m tests/test_nbody7.py
      done

* ``--workers=N`` : start every worker on N MPI processes (default 1).
  N > 1 runs the suite on the MPI-parallel worker
  (``nbody7_mpi_worker``, wheel ``amuse-nbody7-mpi``), which is
  CPU-only, so it combines only with ``--mode=cpu`` or ``--mode=mpi``.
  Tests that pass ``number_of_workers=`` themselves still win::

      OMP_NUM_THREADS=1 pytest --run-slow --workers=4 tests/test_nbody7.py
"""

import os
import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--run-slow",
        action="store_true",
        default=False,
        help="run tests marked as slow (NBODY7 integration runs)",
    )
    parser.addoption(
        "--show-worker",
        action="store_true",
        default=False,
        help=(
            "show NBODY7 worker stdout/stderr directly "
            "(sets AMUSE_NBODY7_VERBOSE=1; pair with pytest -s)"
        ),
    )
    parser.addoption(
        "--mode",
        action="store",
        default="cpu",
        choices=["cpu", "sse", "avx", "gpu", "mpi"],
        help=(
            "NBODY7 worker variant to test against. The "
            "amuse-nbody7-<variant> wheel must be installed for "
            "non-cpu modes."
        ),
    )
    parser.addoption(
        "--workers",
        action="store",
        type=int,
        default=1,
        help=(
            "number of MPI processes per NBODY7 worker. N > 1 uses the "
            "MPI-parallel worker (amuse-nbody7-mpi wheel; cpu/mpi mode "
            "only)."
        ),
    )


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "slow: marks tests as slow; opt in with --run-slow",
    )
    if config.getoption("--show-worker"):
        os.environ["AMUSE_NBODY7_VERBOSE"] = "1"


def pytest_collection_modifyitems(config, items):
    if config.getoption("--run-slow"):
        return
    skip_slow = pytest.mark.skip(reason="need --run-slow option to run")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(skip_slow)


@pytest.fixture(autouse=True)
def _nbody7_default_mode(request, monkeypatch):
    """Inject ``--mode`` / ``--workers`` as defaults for Nbody7Interface / Nbody7.

    Existing tests construct ``Nbody7Interface()`` / ``Nbody7(...)``
    without passing ``mode=`` or ``number_of_workers=`` explicitly,
    relying on the cpu / single-process defaults. To exercise the same
    suite against sse / avx / gpu / mpi workers without rewriting the
    tests, monkey-patch the two ``__init__`` methods so they default to
    whatever ``--mode`` and ``--workers`` requested. Tests that pass
    either keyword themselves still win (kwargs.setdefault).
    """
    mode = request.config.getoption("--mode")
    workers = request.config.getoption("--workers")
    if mode == "cpu" and workers == 1:
        return  # the defaults already apply; nothing to patch

    from amuse.community.nbody7 import interface as nb7

    orig_iface_init = nb7.Nbody7Interface.__init__
    orig_high_init = nb7.Nbody7.__init__

    def iface_init(self, *args, **kwargs):
        kwargs.setdefault("mode", mode)
        kwargs.setdefault("number_of_workers", workers)
        orig_iface_init(self, *args, **kwargs)

    def high_init(self, *args, **kwargs):
        kwargs.setdefault("mode", mode)
        kwargs.setdefault("number_of_workers", workers)
        orig_high_init(self, *args, **kwargs)

    monkeypatch.setattr(nb7.Nbody7Interface, "__init__", iface_init)
    monkeypatch.setattr(nb7.Nbody7, "__init__", high_init)
