"""Wall-time breakdown of an AMUSE-NBODY7 run (serial or MPI worker).

Times each phase of a typical AMUSE session separately, so the MPI
worker's speed-up can be read per phase:

  spawn    Nbody7(...) + parameters + commit_parameters (starts the
           worker processes)
  add      add_particles + commit_particles (sends the particles; the MPI
           worker broadcasts them to every rank)
  startup  evolve_model(0): NBODY7's START + ADJUST only. In AMUSE mode
           NBODY6 returns after them and evolve_model loops INTAMUSE only
           while TTOT < t_end, so evolve_model(0) runs exactly the start-up
           and the next call exactly the integration, in the same internal
           order as one evolve_model(t_end) call.
  integ    evolve_model(t_end)
  get      read back the final particle state and energies
  stop     cleanup_code + stop

Usage (OMP_NUM_THREADS=1 required, as for bit-identity):

    OMP_NUM_THREADS=1 python nb7_mpi_perf.py run --N 10000 --tend 1.0 \\
        --outdir /path/to/fresh/dir [--workers N] [--seed S]

The IC is an equal-mass Plummer model drawn with numpy seed S. The final
state is saved as checkpoint 0 of state.npz in the format of
nb7_mpi_equiv.py, so runs at different rank counts can be checked bit for
bit with ``nb7_mpi_equiv.py compare DIR_A DIR_B``. The timings go to
meta.json; ``summary DIR...`` prints them as a table. ``--set NAME=VALUE``
overrides any Nbody7 parameter (repeatable).
"""

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.dont_write_bytecode = True  # keep __pycache__ out of tests_extra/
from nb7_mpi_equiv import particle_arrays, ic_hash, grep_lines  # noqa: E402

PHASES = ("spawn", "add", "startup", "integ", "get", "stop")


def cmd_run(args):
    omp = os.environ.get("OMP_NUM_THREADS")
    if omp != "1" and not args.allow_omp:
        sys.exit("refusing to run: set OMP_NUM_THREADS=1 "
                 "(or pass --allow-omp)")
    outdir = Path(args.outdir).resolve()
    if outdir.exists() and any(outdir.iterdir()):
        sys.exit(f"refusing to run: {outdir} exists and is not empty")
    outdir.mkdir(parents=True, exist_ok=True)

    from amuse.units import nbody_system
    from amuse.ic.plummer import new_plummer_model
    from amuse.community.nbody7 import Nbody7

    np.random.seed(args.seed)
    ic = new_plummer_model(args.N)
    key2id = {k: i for i, k in enumerate(np.asarray(ic.key))}
    ic_arrs = particle_arrays(ic, key2id)
    os.chdir(outdir)  # the worker writes NBODY7's files into its cwd

    kw = dict(
        mode=args.mode,
        redirection="file",
        redirect_stdout_file=str(outdir / "run.out"),
        redirect_stderr_file=str(outdir / "err.out"),
    )
    if args.workers > 1:
        kw["number_of_workers"] = args.workers
    params = dict(QE=args.qe, DTADJ=args.dtadj, DELTAT=args.dtadj,
                  TCRIT=1.0e3)
    for item in args.set:
        name, _, value = item.partition("=")
        params[name] = float(value)
    meta = dict(
        N=args.N, seed=args.seed, tend=args.tend, params=params,
        mode=args.mode, workers=args.workers, OMP_NUM_THREADS=omp,
        ic_sha256=ic_hash(ic_arrs), python=sys.executable,
        host_ncpu=os.cpu_count(),
        started=time.strftime("%Y-%m-%d %H:%M:%S"), wall_s={},
    )
    wall = meta["wall_s"]

    def lap(name, t0):
        wall[name] = time.perf_counter() - t0
        print(f"  {name:<8} {wall[name]:8.2f} s", flush=True)

    t = time.perf_counter()
    code = Nbody7(**kw)
    try:
        for k, v in params.items():
            setattr(code.parameters, k, v)
        code.commit_parameters()
        lap("spawn", t)

        t = time.perf_counter()
        code.particles.add_particles(ic)
        code.commit_particles()
        lap("add", t)

        t = time.perf_counter()
        code.evolve_model(0 | nbody_system.time)
        lap("startup", t)

        t = time.perf_counter()
        code.evolve_model(args.tend | nbody_system.time)
        lap("integ", t)

        t = time.perf_counter()
        arrs = particle_arrays(code.particles.copy(), key2id)
        saved = dict(
            c0_t=np.array([code.model_time.value_in(nbody_system.time)]),
            c0_ke=np.array(
                [code.kinetic_energy.value_in(nbody_system.energy)]),
            c0_pe=np.array(
                [code.potential_energy.value_in(nbody_system.energy)]),
        )
        for k, v in arrs.items():
            saved[f"c0_{k}"] = v
        lap("get", t)

        t = time.perf_counter()
        code.cleanup_code()
    finally:
        code.stop()
    lap("stop", t)
    meta["total_wall_s"] = sum(wall.values())

    np.savez(outdir / "state.npz", **saved)
    meta["model_time"] = float(saved["c0_t"][0])
    meta["E_final"] = float(saved["c0_ke"][0] + saved["c0_pe"][0])
    meta["identifiers"] = (
        grep_lines(outdir / "err.out", ("Opening", "GPUIRR", "GPUNB"))
        + grep_lines(outdir / "run.out", ("NBODY7 internal MPI",
                                          "Rank-0 I/O guard",
                                          "Irregular force:",
                                          "OMP_NUM_THREADS not set"))
    )
    with open(outdir / "meta.json", "w") as fh:
        json.dump(meta, fh, indent=2)
    print(f"saved {outdir/'state.npz'}  model_time={meta['model_time']:.6f} "
          f"E={meta['E_final']:.12f}  total={meta['total_wall_s']:.1f}s")


def cmd_summary(args):
    rows = []
    for d in args.dirs:
        try:
            with open(Path(d) / "meta.json") as fh:
                m = json.load(fh)
        except OSError:
            continue
        rows.append((m["N"], m["workers"], m["wall_s"],
                     m["total_wall_s"], Path(d).name))
    rows.sort(key=lambda r: (r[0], r[1], r[4]))
    base = {}
    for N, w, ws, tot, _ in rows:
        if w == 1 and N not in base:
            base[N] = (ws, tot)
    hdr = (f"{'N':>6} {'np':>3} " + " ".join(f"{p:>8}" for p in PHASES)
           + f" {'total':>8} {'S_start':>7} {'S_integ':>7} {'S_total':>7}"
           "  run")
    print(hdr)
    for N, w, ws, tot, name in rows:
        b = base.get(N)
        s = ["", "", ""]
        if b:
            s = [f"{b[0]['startup'] / ws['startup']:.2f}",
                 f"{b[0]['integ'] / ws['integ']:.2f}",
                 f"{b[1] / tot:.2f}"]
        print(f"{N:>6} {w:>3} " + " ".join(f"{ws[p]:8.2f}" for p in PHASES)
              + f" {tot:8.2f} {s[0]:>7} {s[1]:>7} {s[2]:>7}  {name}")
    print("S_* = speed-up vs the first np=1 run of the same N "
          "(startup, integration, total wall)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="time one run")
    r.add_argument("--N", type=int, required=True)
    r.add_argument("--tend", type=float, required=True)
    r.add_argument("--outdir", required=True)
    r.add_argument("--workers", type=int, default=1)
    r.add_argument("--mode", default="cpu")
    r.add_argument("--seed", type=int, default=20261215)
    r.add_argument("--qe", type=float, default=1.0e-2)
    r.add_argument("--dtadj", type=float, default=0.25,
                   help="DTADJ = DELTAT (N-body time units)")
    r.add_argument("--set", action="append", default=[],
                   metavar="NAME=VALUE",
                   help="override an Nbody7 parameter (N-body units), "
                        "e.g. --set RMIN=2e-4; repeatable")
    r.add_argument("--allow-omp", action="store_true",
                   help="run even if OMP_NUM_THREADS is not 1")
    r.set_defaults(func=cmd_run)
    s = sub.add_parser("summary", help="tabulate timings of run dirs")
    s.add_argument("dirs", nargs="+")
    s.set_defaults(func=cmd_summary)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
