"""Run and resume the manuscript calculations on a CPU workstation or server."""

import argparse
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
CODE = HERE.parent
PROJECT = CODE.parent
for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[key] = os.environ.get("PAPER_BLAS_THREADS", "1")
os.environ.setdefault("MPLBACKEND", "Agg")


@contextmanager
def run_lock(directory):
    with (directory / ".run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def save_json(path, value):
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as f:
        json.dump(value, f, indent=2)
        f.write("\n")
    Path(f.name).replace(path)


def sample_run(args, out, n, k, validation_only=False):
    from analyze_pairs import analyze

    julia = os.environ.get("JULIA", "julia")
    version = subprocess.check_output([julia, "--version"], text=True).strip()
    sources = [HERE / "benchmark.jl", *sorted((HERE / "julia").glob("*"))]
    config = dict(
        n=n,
        k=k,
        seed=args.seed,
        chunk=args.chunk,
        threads=args.threads,
        julia=version,
        time=1,
        krylov_dimension=30,
        tolerance=1e-9,
        check_dimension=45,
        check_tolerance=1e-12,
        upstream_commit="aad79b58eed7f6ea6dcb70b7ce27006ab464fd28",
        sources={
            str(p.relative_to(HERE)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sources
            if p.is_file()
        },
    )
    manifest = out / "run.json"
    raw = out / "chunks"
    if manifest.exists() and json.loads(manifest.read_text()) != config:
        raise ValueError(
            "Existing configuration differs. Use a fresh output directory or the original settings."
        )
    if not manifest.exists() and raw.exists() and any(raw.iterdir()):
        raise ValueError("Chunks in this directory have no matching configuration.")
    save_json(manifest, config)
    raw.mkdir(exist_ok=True)
    workers = []
    try:
        jobs = (
            1 if validation_only else min(args.jobs, (k + args.chunk - 1) // args.chunk)
        )
        for rank in range(1, jobs + 1):
            workers.append(
                subprocess.Popen(
                    [
                        julia,
                        "--startup-file=no",
                        f"--threads={args.threads}",
                        f"--project={HERE / 'julia'}",
                        str(HERE / "benchmark.jl"),
                        str(raw),
                        *map(str, (n, k, args.seed, args.chunk, rank, jobs)),
                        *(["validation"] if validation_only else []),
                    ]
                )
            )
        while any(child.poll() is None for child in workers):
            if any(child.returncode not in (0, None) for child in workers):
                raise RuntimeError(
                    "Julia worker failed. Completed chunks are available for resumption."
                )
            time.sleep(0.3)
        if any(child.returncode for child in workers):
            raise RuntimeError("Julia worker failed.")
    finally:
        for child in workers:
            if child.poll() is None:
                child.terminate()
        for child in workers:
            child.wait()
    if validation_only:
        shutil.copy2(raw / "validation_inputs.csv", out / "validation_inputs.csv")
        return
    return analyze(raw, out, n, k, args.seed, args.chunk, CODE / "log")


def small(out):
    import block_figure
    import magnetization
    import haar_figures
    import haar_scaling
    import size_study

    tables, plot = out / "tables", out / "plot"
    tables.mkdir(exist_ok=True)
    plot.mkdir(exist_ok=True)
    block_figure.generate(out / "figura.pdf")
    magnetization.generate(plot, tables, CODE / "data")
    haar_figures.generate(plot, tables)
    haar_scaling.generate(tables)
    size_study.generate(tables)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "mode",
        choices=("small", "smoke", "n20", "all", "independent", "validation", "replot"),
    )
    p.add_argument("--out", type=Path)
    p.add_argument(
        "--input",
        type=Path,
        help="Directory with run.json and trajectories.csv for replot",
    )
    p.add_argument(
        "--samples", type=int, default=8192, help="Even sample count for n20, minimum 4"
    )
    p.add_argument("--seed", type=int, default=1234)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--chunk", type=int, default=16)
    args = p.parse_args()
    if (
        min(args.jobs, args.threads, args.chunk) < 1
        or args.seed < 0
        or args.samples < 4
        or args.samples % 2
        or args.seed + max(args.samples, 8) >= 2**63
    ):
        p.error(
            "Use positive worker/chunk sizes, an even sample count >=4, and a nonnegative 63-bit seed."
        )
    if args.mode == "all" and args.samples not in (32, 8192):
        p.error("The manuscript supports the pilot (32) and production (8192) presets.")
    out = (args.out or CODE / "runs" / args.mode).resolve()
    out.mkdir(exist_ok=True, parents=True)
    with run_lock(out):
        if args.mode == "all":
            from figure_release import install

            result_dirs = [out / "small", out / "benchmark"]
            for d in result_dirs:
                d.mkdir(exist_ok=True)
            with run_lock(result_dirs[0]):
                small(result_dirs[0])
            with run_lock(result_dirs[1]):
                sample_run(args, result_dirs[1], 20, args.samples)
            with run_lock(CODE):
                install(result_dirs[0], result_dirs[1], CODE / "figures")
        elif args.mode == "small":
            small(out)
        elif args.mode == "validation":
            sample_run(args, out, 20, 8192, validation_only=True)
        elif args.mode == "replot":
            from analyze_pairs import analyze

            if not args.input:
                p.error("replot requires --input RUN_DIRECTORY")
            params = json.loads((args.input / "run.json").read_text())
            analyze(
                args.input / "trajectories.csv",
                out,
                params["n"],
                params["k"],
                params["seed"],
                params["chunk"],
                CODE / "log",
            )
        elif args.mode == "independent":
            import krylov_check

            krylov_check.run(out)
        else:
            sample_run(
                args,
                out,
                8 if args.mode == "smoke" else 20,
                8 if args.mode == "smoke" else args.samples,
            )
    print(f"Completed {args.mode}: {out}", flush=True)


if __name__ == "__main__":
    main()
