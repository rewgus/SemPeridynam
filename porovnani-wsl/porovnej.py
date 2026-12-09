#!/usr/bin/env python3
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from datetime import datetime
from time import perf_counter


ROOT = Path(__file__).resolve().parent
CASE = ROOT / "pripad"
RUNTIME = ROOT / "runtime"
SOLVERS = ("SemPeridynam", "LAMMPS", "PeriPy", "Peridynamics.jl", "Peridigm")
STEPS = 50000
IMAGE = (
    "docker.io/peridigm/peridigm@"
    "sha256:58b5acc40a4f2bc97dbffa783ed650953e6e65356cb0bf6706a3338eccc1a9b5"
)
JULIA = "1.10.14"
LAMMPS_TAG = "stable_22Jul2025_update4"
CXX_FLAGS = ["-O3", "-std=gnu++17", "-ffp-contract=off"]
SEM_FLAGS = [*CXX_FLAGS, "-static"]
SEM_REVISION = "28d7f5d380c71d5bb140329a251aed2d3bde16eb"
THREADS = {
    name: "1" for name in (
        "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS", "POCL_CPU_MAX_CU_COUNT", "POCL_MAX_PTHREAD_COUNT",
    )
}
FIELDS = ("environment", "solver", "backend", "kind", "repeat", "steps", "wall_s",
          "loop_s", "broken_bonds")
PERIDIGM_TIME = """set -eu
TIMEFORMAT='PERIDIGM_WALL_S %R'
time Peridigm plate-time.yaml
"""


def require(name):
    executable = shutil.which(name)
    if not executable:
        raise RuntimeError(f"Chybí {name}. Spusť python3 porovnej.py --setup v Ubuntu ve WSL.")
    return executable


def checked(args, **kwargs):
    result = subprocess.run(args, **kwargs)
    if result.returncode:
        raise RuntimeError(f"Příkaz selhal ({result.returncode}): {args[0]}")


def install_packages(args, selected):
    packages = ["ca-certificates", "curl", "python3-matplotlib"]
    if any(name in selected for name in ("SemPeridynam", "LAMMPS")):
        packages.append("build-essential")
    if "LAMMPS" in selected:
        packages += ["cmake", "ninja-build"]
    if "PeriPy" in selected:
        packages += ["python3-numpy", "ocl-icd-libopencl1", "pocl-opencl-icd"]
    if "Peridigm" in selected and not args.peridigm and args.engine != "docker":
        if args.engine == "podman" or not shutil.which("docker"):
            packages += ["podman", "uidmap", "fuse-overlayfs", "slirp4netns"]
    sudo = [require("sudo")] if os.getuid() else []
    apt = require("apt-get")
    checked([*sudo, apt, "update"])
    checked([*sudo, apt, "install", "-y", "--no-install-recommends", *packages])


def download(url, path):
    if not path.is_file():
        temporary = path.with_suffix(path.suffix + ".part")
        print(f"Stahuji {path.name}", flush=True)
        checked([require("curl"), "--fail", "--location", "--retry", "2",
                 "--connect-timeout", "20", "--output", str(temporary), url])
        temporary.replace(path)
    return path


def unpack(archive, dest):
    with tempfile.TemporaryDirectory(prefix="rozbal-", dir=dest.parent) as tmp:
        staged = Path(tmp) / "soubory"
        staged.mkdir()
        checked([require("tar"), "-xzf", str(archive), "--strip-components=1", "-C", str(staged)])
        staged.replace(dest)


def julia_executable():
    directory = RUNTIME / f"julia-{JULIA}"
    executable = directory / "bin" / "julia"
    if not executable.is_file():
        base = "https://julialang-s3.julialang.org/bin"
        name = f"julia-{JULIA}-linux-x86_64.tar.gz"
        checksum_file = download(f"{base}/checksums/julia-{JULIA}.sha256", RUNTIME / f"julia-{JULIA}.sha256")
        expected = next((fields[0] for line in checksum_file.read_text().splitlines()
                         if len(fields := line.split()) == 2 and fields[1].lstrip("*") == name), None)
        if expected is None:
            raise RuntimeError(f"V kontrolních součtech Julie chybí {name}.")
        archive = download(f"{base}/linux/x64/1.10/{name}", RUNTIME / name)
        with archive.open("rb") as file:
            digest = hashlib.sha256()
            for block in iter(lambda: file.read(1024 * 1024), b""):
                digest.update(block)
        if digest.hexdigest() != expected.lower():
            archive.unlink()
            raise RuntimeError("Nesouhlasí kontrolní součet archivu Julie. Zopakuj spuštění.")
        unpack(archive, directory)
    return executable


def build_lammps(jobs):
    install = RUNTIME / "lammps-install"
    library = install / "lib" / "liblammps.so"
    include = install / "include" / "lammps"
    if not (library.is_file() and (include / "library.h").is_file()):
        source = RUNTIME / "lammps-source"
        if not (source / "cmake" / "CMakeLists.txt").is_file():
            url = f"https://codeload.github.com/lammps/lammps/tar.gz/refs/tags/{LAMMPS_TAG}"
            unpack(download(url, RUNTIME / f"lammps-{LAMMPS_TAG}.tar.gz"), source)
        build = RUNTIME / "lammps-build"
        log_path = RUNTIME / "lammps-build.log"
        cmake = require("cmake")
        require("ninja")
        print(f"Překládám LAMMPS ({jobs} úlohy). Protokol: {log_path}", flush=True)
        with log_path.open("w", encoding="utf-8") as log:
            for command in (
                [cmake, "-S", str(source / "cmake"), "-B", str(build), "-G", "Ninja",
                 "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_CXX_FLAGS=-ffp-contract=off",
                 "-DBUILD_MPI=off", "-DBUILD_OMP=off", "-DBUILD_SHARED_LIBS=on", "-DPKG_PERI=on",
                 f"-DCMAKE_INSTALL_PREFIX={install}", "-DCMAKE_INSTALL_LIBDIR=lib"],
                [cmake, "--build", str(build), "--parallel", str(jobs)],
                [cmake, "--install", str(build)],
            ):
                if subprocess.run(command, stdout=log, stderr=subprocess.STDOUT).returncode:
                    raise RuntimeError(f"Selhalo sestavení LAMMPS. Podrobnosti jsou v {log_path}.")
    driver = RUNTIME / "lammps-pmb"
    checked([require("g++"), *CXX_FLAGS, f"-I{include}", str(CASE / "run_lammps_matched.cpp"),
             f"-L{library.parent}", "-llammps", f"-Wl,-rpath,{library.parent}", "-o", str(driver)])
    return driver


def peridigm_command(args, working, env):
    deck = (working / "plate-time.yaml").read_text(encoding="utf-8")
    if re.search(r"^\s*Output[^\n:]*:", deck, re.MULTILINE):
        raise RuntimeError("V úloze Peridigm musí být vypnutý export.")
    times = dict(re.findall(r"^\s*(Initial Time|Final Time|Fixed dt):\s*([^#\s]+)", deck, re.MULTILINE))
    if times.keys() != {"Initial Time", "Final Time", "Fixed dt"} or (
        float(times["Initial Time"]), float(times["Final Time"]), float(times["Fixed dt"])
    ) != (0.0, 0.005, 1e-7):
        raise RuntimeError("Vstup Peridigm musí používat krok 10⁻⁷ s a koncový čas 5 ms.")
    if args.peridigm:
        executable = require(os.path.expanduser(args.peridigm))
        return [os.path.abspath(executable), "plate-time.yaml"], False, "CPU"
    engines = ("podman", "docker") if args.engine == "auto" else (args.engine,)
    for engine in engines:
        if not (executable := shutil.which(engine)):
            continue
        try:
            info = subprocess.run([executable, "info"], stdout=subprocess.DEVNULL,
                                  stderr=subprocess.DEVNULL, timeout=20)
        except subprocess.TimeoutExpired:
            continue
        if info.returncode == 0:
            break
    else:
        raise RuntimeError("Peridigm potřebuje funkční Podman nebo Docker. Spusť porovnej.py --setup.")
    if subprocess.run([executable, "image", "inspect", IMAGE], stdout=subprocess.DEVNULL,
                      stderr=subprocess.DEVNULL).returncode != 0:
        print(f"Stahuji obraz Peridigm pomocí {engine}.", flush=True)
        checked([executable, "pull", IMAGE])
    command = [executable, "run", "--rm", "--network", "none"]
    if engine == "podman" and os.getuid():
        command += ["--userns=keep-id", "--cgroups=disabled"]
    command += ["--user", f"{os.getuid()}:{os.getgid()}", "--workdir", "/output",
                "--mount", f"type=bind,source={working},target=/output",
                "--env", "HOME=/output", "--env", "LC_ALL=C"]
    for key in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        command += ["--env", f"{key}={env[key]}"]
    command += ["--entrypoint", "/bin/bash", IMAGE, "-c", PERIDIGM_TIME]
    return command, True, f"CPU / {engine}"


def prepare_commands(args, selected, working, env):
    commands = {}
    if "SemPeridynam" in selected:
        sem = RUNTIME / "sem"
        checked([require("g++"), *SEM_FLAGS, "sem_benchmark.cpp", "solver.cpp", "io.cpp",
                 "-o", str(sem)], cwd=ROOT / "sem")
        commands["SemPeridynam"] = ([str(sem), "timing"], False, "CPU")
    if "LAMMPS" in selected:
        commands["LAMMPS"] = ([str(build_lammps(args.jobs)), "--steps", str(STEPS)], False, "CPU / externí PMB")
    if "PeriPy" in selected:
        checked([sys.executable, "-c", "import numpy"])
        commands["PeriPy"] = ([sys.executable, str(CASE / "run_peripy.py")], False, "CPU / PoCL")
    if "Peridynamics.jl" in selected:
        commands["Peridynamics.jl"] = (
            [str(julia_executable()), "--startup-file=no", "--threads=1", str(CASE / "run_julia.jl")],
            False, "CPU / jádro",
        )
    if "Peridigm" in selected:
        commands["Peridigm"] = peridigm_command(args, working, env)
    return commands


def parse_report(solver, text, wall, container):
    number = r"([0-9.eE+-]+)"
    loop = re.search(r"\bloop_seconds\s+" + number, text)
    break_count = re.search(r"\b(?:final_)?broken_bonds\s+(\d+)", text)
    if solver == "Peridigm":
        reported = re.search(r"total number of time steps\s*[:=]?\s*(\d+)", text, re.IGNORECASE)
        if reported and int(reported[1]) != STEPS:
            raise ValueError(f"Peridigm hlásí {reported[1]} kroků.")
        ranks = re.search(r"MPI initialized on\s+(\d+)\s+processors?", text, re.IGNORECASE)
        if ranks and int(ranks[1]) != 1:
            raise ValueError(f"Peridigm hlásí {ranks[1]} MPI procesů.")
        if container:
            measured = re.search(r"^PERIDIGM_WALL_S\s+" + number, text, re.MULTILINE)
            if not measured:
                raise ValueError("Chybí čas Peridigm naměřený uvnitř kontejneru.")
            wall = float(measured[1])
        if not math.isfinite(wall) or wall <= 0:
            raise ValueError("Neplatná naměřená doba běhu Peridigm.")
        return wall, None, None
    if solver == "PeriPy":
        state = next((json.loads(line) for line in reversed(text.splitlines()) if line.startswith("{")), {})
        steps = state.get("steps")
        elapsed = state.get("loop_seconds")
        broken = state.get("broken_bonds")
    else:
        step_report = re.search(r"\bsteps\s+(\d+),", text)
        steps = int(step_report[1]) if step_report else None
        if solver == "LAMMPS":
            loop = re.search(r"Loop time of\s+" + number, text)
        elapsed = float(loop[1]) if loop else None
        broken = int(break_count[1]) if break_count else None
    if steps != STEPS or not broken or elapsed is None or not math.isfinite(elapsed) or elapsed <= 0:
        raise ValueError(f"{solver}: chybí potvrzení 50 000 kroků nebo porušení vazeb.")
    return wall, elapsed, broken


def measure(solver, spec, trial, out, working, env):
    args, container, backend = spec
    log_path = out / f"{solver}-{trial}.log"
    with log_path.open("wb") as log:
        start = perf_counter()
        result = subprocess.run(args, cwd=working, env=env, stdout=log, stderr=subprocess.STDOUT)
        wall = perf_counter() - start
    report = log_path.read_text(encoding="utf-8", errors="replace")
    if result.returncode:
        print("\n".join(report.splitlines()[-16:]), file=sys.stderr)
        raise RuntimeError(f"{solver} skončil s kódem {result.returncode}. Protokol: {log_path}")
    try:
        wall, loop, broken = parse_report(solver, report, wall, container)
    except ValueError as error:
        raise RuntimeError(f"{error} Protokol: {log_path}") from error
    return dict(zip(FIELDS, ("WSL2", solver, backend, "run", trial, STEPS,
                             f"{wall:.6f}", loop, broken)))


def summary(out, data, selected):
    baselines = {name: [float(row["wall_s"]) for row in data if row["solver"] == name] for name in selected}
    reference = statistics.median(baselines["SemPeridynam"]) if "SemPeridynam" in baselines else None
    lines = [
        "# Výpočetní časy ve WSL2",
        "",
        f"Prostředí: {platform.release()}, {platform.machine()}.",
        "Celkový čas zahrnuje start řešiče, přípravu sítě a 50 000 kroků bez exportu.",
        "",
        "| Řešič | Medián [s] | Minimum [s] | Maximum [s] | Poměr k SemPeridynam |",
        "|---|---:|---:|---:|---:|",
    ]
    for name in selected:
        values = baselines[name]
        mid = statistics.median(values)
        ratio = f"{mid/reference:.2f}" if reference else "–"
        lines.append(f"| {name} | {mid:.1f} | {min(values):.1f} | {max(values):.1f} | {ratio} |")
    (out / "porovnani.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines), flush=True)


def run_benchmark(args):
    selected = tuple(name for name in SOLVERS if name in args.only)
    if args.setup:
        install_packages(args, selected)
    env = os.environ | THREADS | {
        "LC_ALL": "C",
        "JULIA_NUM_THREADS": "1",
        "JULIA_DEPOT_PATH": str(RUNTIME / "julia-depot") + os.pathsep,
    }
    output_parent = ROOT / "vysledky"
    output_parent.mkdir(exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    out = Path(tempfile.mkdtemp(prefix=f"wsl-{stamp}-", dir=output_parent))
    print(f"Výsledky: {out}", flush=True)
    working = out / "pripad"
    working.mkdir()
    for name in ("plate.txt", "nodes-left.txt", "nodes-right.txt", "plate-time.yaml",
                 "plate-peri.data", "plate-harmonic.data", "lammps-matched.in"):
        shutil.copyfile(CASE / name, working / name)
    commands = prepare_commands(args, selected, working, env)
    build = {
        "kernel": platform.release(),
        "machine": platform.machine(),
        "distribution": platform.freedesktop_os_release().get("PRETTY_NAME"),
        "python": platform.python_version(),
        "thread_limits": THREADS,
        "sem_revision": SEM_REVISION if "SemPeridynam" in commands else None,
        "sem_cxx_flags": SEM_FLAGS if "SemPeridynam" in commands else None,
        "peridigm_image": IMAGE if commands.get("Peridigm", (None, False))[1] else None,
        "lammps_source": LAMMPS_TAG if "LAMMPS" in commands else None,
        "julia": JULIA if "Peridynamics.jl" in commands else None,
        "lammps_driver_cxx_flags": CXX_FLAGS if "LAMMPS" in commands else None,
        "commands": {name: spec[0] for name, spec in commands.items()},
    }
    if any(name in commands for name in ("LAMMPS", "SemPeridynam")):
        build["g++"] = subprocess.check_output([require("g++"), "--version"], text=True).splitlines()[0]
    (out / "prostredi.json").write_text(json.dumps(build, indent=2) + "\n", encoding="utf-8")
    csv_path = out / "casy.csv"
    rows = []
    with csv_path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=FIELDS)
        writer.writeheader()
        for trial in range(1, args.runs + 1):
            for name in selected:
                print(f"{name}, běh {trial}/{args.runs}", flush=True)
                observation = measure(name, commands[name], trial, out, working, env)
                rows.append(observation)
                writer.writerow(observation)
                file.flush()
                print(f"  {observation['wall_s']} s", flush=True)
    summary(out, rows, selected)
    checked([sys.executable, str(ROOT / "graf.py"), str(csv_path), "--out", str(out / "porovnani")])


def main():
    parser = argparse.ArgumentParser(description="Porovnej peridynamické řešiče ve WSL2.")
    parser.add_argument("--setup", action="store_true", help="Doinstaluje potřebné balíky Ubuntu přes APT.")
    parser.add_argument("--runs", type=int, default=3, help="Počet sériových opakování, výchozí 3.")
    parser.add_argument("--jobs", type=int, default=2, help="Souběžné úlohy při sestavování LAMMPS.")
    parser.add_argument("--only", nargs="+", choices=SOLVERS, default=SOLVERS)
    parser.add_argument("--engine", choices=("auto", "podman", "docker"), default="auto")
    parser.add_argument("--peridigm", help="Cesta k již nainstalovanému Peridigm pro Linux.")
    args = parser.parse_args()
    if not (1 <= args.runs <= 30 and args.jobs > 0):
        parser.error("--runs musí být od 1 do 30 a --jobs kladné.")
    if sys.platform != "linux" or platform.machine() != "x86_64":
        parser.error("Spusť program v Ubuntu ve WSL2 na x86-64.")
    import fcntl
    RUNTIME.mkdir(exist_ok=True)
    try:
        with (RUNTIME / "porovnani.lock").open("a") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as error:
                raise RuntimeError("V této složce už běží porovnání.") from error
            run_benchmark(args)
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
