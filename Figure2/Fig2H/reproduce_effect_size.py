#!/usr/bin/env python3
"""Run the four Keystone B5 permutation tests from a prepared MAG trait table."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory


def find_rscript(option):
    if option is not None:
        return option.resolve(strict=True)
    exe = shutil.which("Rscript")
    if exe:
        return Path(exe).resolve()
    if os.name == "nt":
        import winreg

        for hive in (winreg.HKEY_CURRENT_USER, winreg.HKEY_LOCAL_MACHINE):
            try:
                with winreg.OpenKey(hive, r"SOFTWARE\R-core\R") as key:
                    install, _ = winreg.QueryValueEx(key, "InstallPath")
            except OSError:
                continue
            candidate = Path(install) / "bin" / "Rscript.exe"
            if candidate.is_file():
                return candidate.resolve()
    raise RuntimeError("Rscript was not found. Set --rscript to its absolute path.")


def rscript_for_workdir(exe, workdir):
    if os.name != "nt" or str(exe).isascii() or not str(workdir).isascii():
        return exe

    # Keep R's base packages accessible on Windows installations with a
    # non-ASCII R_HOME.
    install = next((p for p in exe.parents if (p / "library" / "base").is_dir()), None)
    if install is None:
        return exe
    runtime = workdir / "runtime"
    for part in ("bin", "etc"):
        shutil.copytree(install / part, runtime / part)
    for pkg in ("base", "compiler", "datasets", "graphics", "grDevices",
                "methods", "stats", "tools", "utils"):
        shutil.copytree(install / "library" / pkg, runtime / "library" / pkg)
    return runtime / exe.relative_to(install)


def main():
    directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=directory / "permutation_MAG_traits.tsv",
                        help="TSV with MAG-level group labels and the four metric values.")
    parser.add_argument("--output", type=Path, default=directory / "permutation_results.csv",
                        help="Path for the four permutation results.")
    parser.add_argument("--rscript", type=Path, help="Absolute path to Rscript.")
    args = parser.parse_args()

    input_path = args.input.resolve(strict=True)
    output_path = args.output.resolve()
    if output_path.exists():
        raise FileExistsError(output_path)
    if not output_path.parent.is_dir():
        raise NotADirectoryError(output_path.parent)

    with TemporaryDirectory(prefix="permutation-") as scratch:
        workdir = Path(scratch)
        core = directory / "effect_size_resampling.R"
        local_input = workdir / "traits.tsv"
        local_output = workdir / "results.csv"
        shutil.copyfile(core, workdir / core.name)
        shutil.copyfile(input_path, local_input)
        executable = rscript_for_workdir(find_rscript(args.rscript), workdir)
        subprocess.run([str(executable), "--vanilla", core.name, local_input.name, local_output.name],
                       cwd=workdir, check=True)
        with local_output.open("rb") as result, output_path.open("xb") as output:
            shutil.copyfileobj(result, output)
    print(f"Saved {output_path}")


if __name__ == "__main__":
    main()
