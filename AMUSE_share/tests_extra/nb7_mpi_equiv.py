"""Bit-identity driver for the AMUSE-NBODY7 MPI work.

Runs one deterministic test case through the AMUSE NBODY7 worker into a
fresh directory and saves the particle state at every checkpoint, then
compares two such runs bit for bit. Used to show that

  * the serial worker reproduces itself run-to-run (determinism),
  * a worker rebuilt from newer NBODY7 source gives the same numbers, and
  * the MPI worker gives the same numbers for any number of ranks.

Bit-identity needs one OpenMP thread per process: run with
OMP_NUM_THREADS=1 in the environment (the script refuses otherwise,
unless --allow-omp is given).

Usage::

    OMP_NUM_THREADS=1 python nb7_mpi_equiv.py run --case plummer \\
        --outdir /path/to/fresh/dir [--mode cpu] [--workers N] \\
        [--set NAME=VALUE ...]
    python nb7_mpi_equiv.py compare DIR_A DIR_B

Cases:
  plummer  N=1000 equal-mass Plummer, virial equilibrium, to T=10.
  imf      N=500 Salpeter masses (0.1-10, mass ratio 100): mass
           segregation forms close pairs, so the KS regularisation code
           is exercised (about 20 KS regularisations by T=3). To T=10.

Both cases pin RMIN = 0.01 and DTMIN = 1e-4, the interface defaults
until Dec 2026, so that they keep exercising KS regularisation (plummer:
54 KS regularisations by T=10) and stay comparable with references made
before the defaults changed to RMIN = 1e-4, DTMIN = 1e-5. Use
``--set RMIN=1e-4 --set DTMIN=1e-5`` to run them with the new values.

Note: in AMUSE mode NBODY7's SCALE hard-sets the virial ratio Q=0.5
(GPU2/scale.f, the copy the AMUSE build compiles) and rescales every
model to equilibrium, so a cold collapse cannot yet be set up through
this interface.

Each run directory gets state.npz (per checkpoint: model time, kinetic
and potential energy, and per particle its index in the initial
conditions plus mass, position and velocity, ordered by that index;
AMUSE particle keys are random per session, so they are not used), meta.json, and the worker's run.out / err.out plus the
usual NBODY7 output files (the worker runs with this directory as cwd).
"""
import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

CASES = {
    "plummer": dict(
        N=1000, seed=20261214, imf=False,
        checkpoints=[0.25, 0.5, 1.0, 2.0, 5.0, 10.0],
        QE=1.0e-2, DTADJ=0.25, DELTAT=0.25, RMIN=1.0e-2, DTMIN=1.0e-4,
    ),
    "imf": dict(
        N=500, seed=20261215, imf=True,
        checkpoints=[0.5, 1.0, 2.0, 5.0, 10.0],
        QE=1.0e-1, DTADJ=0.25, DELTAT=0.25, RMIN=1.0e-2, DTMIN=1.0e-4,
    ),
}

STATE_FIELDS = ("t", "ke", "pe", "id", "mass", "pos", "vel")


def build_ic(c):
    from amuse.units import nbody_system
    from amuse.ic.plummer import new_plummer_model
    from amuse.ic.salpeter import new_powerlaw_mass_distribution_nbody

    np.random.seed(c["seed"])
    p = new_plummer_model(c["N"])
    if c["imf"]:
        p.mass = new_powerlaw_mass_distribution_nbody(
            c["N"],
            mass_min=0.1 | nbody_system.mass,
            mass_max=10.0 | nbody_system.mass,
        )
        p.move_to_center()
        p.scale_to_standard()
    return p


def particle_arrays(particles, key2id):
    """Per-particle arrays ordered by each particle's index in the IC.

    AMUSE draws particle keys at random in every session, so two runs of
    the same case have different keys; the IC index is the stable label.
    """
    from amuse.units import nbody_system

    ids = np.array([key2id[k] for k in particles.key], dtype=np.int64)
    order = np.argsort(ids, kind="stable")
    mass = particles.mass.value_in(nbody_system.mass)
    pos = particles.position.value_in(nbody_system.length)
    vel = particles.velocity.value_in(nbody_system.speed)
    return dict(
        id=ids[order],
        mass=np.asarray(mass)[order],
        pos=np.asarray(pos)[order],
        vel=np.asarray(vel)[order],
    )


def ic_hash(arrs):
    h = hashlib.sha256()
    for k in ("id", "mass", "pos", "vel"):
        h.update(np.ascontiguousarray(arrs[k]).tobytes())
    return h.hexdigest()


def grep_lines(path, needles):
    out = []
    try:
        with open(path, errors="replace") as fh:
            for line in fh:
                if any(n in line for n in needles):
                    out.append(line.rstrip())
    except OSError:
        pass
    return out


def cmd_run(args):
    omp = os.environ.get("OMP_NUM_THREADS")
    if omp != "1" and not args.allow_omp:
        sys.exit("refusing to run: set OMP_NUM_THREADS=1 "
                 "(or pass --allow-omp)")

    c = CASES[args.case]
    outdir = Path(args.outdir).resolve()
    if outdir.exists() and any(outdir.iterdir()):
        sys.exit(f"refusing to run: {outdir} exists and is not empty")
    outdir.mkdir(parents=True, exist_ok=True)

    from amuse.units import nbody_system
    from amuse.community.nbody7 import Nbody7

    ic = build_ic(c)
    key2id = {k: i for i, k in enumerate(np.asarray(ic.key))}
    ic_arrs = particle_arrays(ic, key2id)

    # NBODY7 writes its output files into the worker's cwd, which the
    # spawned worker inherits from this process.
    os.chdir(outdir)

    kw = dict(
        mode=args.mode,
        redirection="file",
        redirect_stdout_file=str(outdir / "run.out"),
        redirect_stderr_file=str(outdir / "err.out"),
    )
    if args.workers > 1:
        kw["number_of_workers"] = args.workers

    overrides = {}
    for item in args.set:
        name, _, value = item.partition("=")
        overrides[name] = float(value)

    meta = dict(
        case=args.case, params=c, overrides=overrides,
        mode=args.mode, workers=args.workers,
        OMP_NUM_THREADS=omp, ic_sha256=ic_hash(ic_arrs),
        python=sys.executable, started=time.strftime("%Y-%m-%d %H:%M:%S"),
        evolve_wall_s=[],
    )

    saved = {}
    t_start = time.perf_counter()
    code = Nbody7(**kw)
    try:
        code.parameters.QE = c["QE"]
        code.parameters.DTADJ = c["DTADJ"]
        code.parameters.DELTAT = c["DELTAT"]
        code.parameters.TCRIT = 1.0e3
        code.parameters.RMIN = c["RMIN"]
        code.parameters.DTMIN = c["DTMIN"]
        for name, value in overrides.items():
            setattr(code.parameters, name, value)
        code.particles.add_particles(ic)
        for i, T in enumerate(c["checkpoints"]):
            t0 = time.perf_counter()
            code.evolve_model(T | nbody_system.time)
            meta["evolve_wall_s"].append(time.perf_counter() - t0)
            arrs = particle_arrays(code.particles.copy(), key2id)
            saved[f"c{i}_t"] = np.array(
                [code.model_time.value_in(nbody_system.time)])
            saved[f"c{i}_ke"] = np.array(
                [code.kinetic_energy.value_in(nbody_system.energy)])
            saved[f"c{i}_pe"] = np.array(
                [code.potential_energy.value_in(nbody_system.energy)])
            for k, v in arrs.items():
                saved[f"c{i}_{k}"] = v
            e = saved[f"c{i}_ke"][0] + saved[f"c{i}_pe"][0]
            print(f"  T={T:<5} model_time={saved[f'c{i}_t'][0]:.6f} "
                  f"N={len(arrs['id'])} E={e:.12f} "
                  f"wall={meta['evolve_wall_s'][-1]:.1f}s", flush=True)
        code.cleanup_code()
    finally:
        code.stop()
    meta["total_wall_s"] = time.perf_counter() - t_start

    np.savez(outdir / "state.npz", **saved)
    meta["identifiers"] = (
        grep_lines(outdir / "err.out", ("Opening", "GPUIRR", "GPUNB"))
        + grep_lines(outdir / "run.out", ("NBODY7 internal MPI",
                                          "Rank-0 I/O guard",
                                          "Irregular force:"))
    )
    with open(outdir / "meta.json", "w") as fh:
        json.dump(meta, fh, indent=2)
    print(f"saved {outdir/'state.npz'}  ic_sha256={meta['ic_sha256'][:16]}  "
          f"total={meta['total_wall_s']:.1f}s")
    for line in meta["identifiers"]:
        print(f"  id: {line.strip()}")


def cmd_compare(args):
    a_dir, b_dir = Path(args.a), Path(args.b)
    a = np.load(a_dir / "state.npz")
    b = np.load(b_dir / "state.npz")
    ma = json.load(open(a_dir / "meta.json"))
    mb = json.load(open(b_dir / "meta.json"))

    ok = True
    if ma["ic_sha256"] != mb["ic_sha256"]:
        print("IC DIFFERS: the two runs did not start from the same state")
        ok = False

    keys = sorted(set(a.files) | set(b.files))
    n_same = 0
    for k in keys:
        if k not in a.files or k not in b.files:
            print(f"  {k}: present in only one run")
            ok = False
            continue
        x, y = a[k], b[k]
        if x.shape != y.shape or x.dtype != y.dtype:
            print(f"  {k}: shape/dtype {x.shape}/{x.dtype} vs "
                  f"{y.shape}/{y.dtype}")
            ok = False
            continue
        if x.tobytes() == y.tobytes():
            n_same += 1
            continue
        ok = False
        if np.issubdtype(x.dtype, np.floating):
            d = np.abs(x - y)
            scale = np.maximum(np.abs(x), np.abs(y))
            rel = np.divide(d, scale, out=np.zeros_like(d), where=scale > 0)
            nbad = int(np.count_nonzero(x != y))
            print(f"  {k}: DIFFERS  {nbad}/{x.size} values, "
                  f"max|d|={d.max():.3e}, max rel={rel.max():.3e}")
        else:
            print(f"  {k}: DIFFERS  {int(np.count_nonzero(x != y))}/{x.size}")

    print(f"{n_same}/{len(keys)} arrays bit-identical")
    print("RESULT: BIT-IDENTICAL" if ok else "RESULT: DIFFERENT")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run", help="run one case into a fresh directory")
    r.add_argument("--case", choices=sorted(CASES), required=True)
    r.add_argument("--outdir", required=True)
    r.add_argument("--mode", default="cpu")
    r.add_argument("--workers", type=int, default=1)
    r.add_argument("--set", action="append", default=[],
                   metavar="NAME=VALUE",
                   help="override an Nbody7 parameter (N-body units) "
                        "after the case settings; repeatable")
    r.add_argument("--allow-omp", action="store_true",
                   help="run even if OMP_NUM_THREADS is not 1")

    c = sub.add_parser("compare", help="bitwise-compare two run dirs")
    c.add_argument("a")
    c.add_argument("b")

    args = ap.parse_args()
    if args.cmd == "run":
        cmd_run(args)
        return 0
    return cmd_compare(args)


if __name__ == "__main__":
    sys.exit(main())
