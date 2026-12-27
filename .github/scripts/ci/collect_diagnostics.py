#!/usr/bin/env python3
"""Best-effort CI diagnostics collector.

Never dumps the full environment or secret-bearing variables.
"""

import os
import platform
import shutil
import subprocess
import sys
from collections import deque
from pathlib import Path
from typing import TextIO

import click

from logging_config import configure_logging

SAFE_ENV_ALLOWLIST = (
    "RUNNER_OS",
    "RUNNER_ARCH",
    "CCACHE_DIR",
    "CCACHE_BASEDIR",
    "CCACHE_MAXSIZE",
    "CCACHE_COMPRESS",
    "CCACHE_NOHASHDIR",
    "CTEST_OUTPUT_ON_FAILURE",
    "OMPI_MCA_rmaps_base_oversubscribe",
    "OOMPH_DELETE_VALIDATION_DIRECTORY_AFTER_SUCCESSFUL_TEST",
    "OOMPH_MUMPS_TARBALL_PATH",
    "GITHUB_RUN_ID",
    "GITHUB_RUN_ATTEMPT",
    "GITHUB_EVENT_NAME",
    "GITHUB_REF_NAME",
    "GITHUB_SHA",
)


def emit(out: TextIO, text: str = "") -> None:
    out.write(f"{text}\n")


def section(out: TextIO, title: str) -> None:
    emit(out, f"\n=== {title} ===")


def run_first_line(cmd: list[str]) -> str:
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=15)
        output = (res.stdout or res.stderr).strip()
        return output.splitlines()[0] if output else ""
    except (OSError, subprocess.SubprocessError):
        return ""


def run_full(cmd: list[str]) -> str:
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=30)
        return (res.stdout + res.stderr).rstrip()
    except (OSError, subprocess.SubprocessError):
        return ""


def dir_size_bytes(path: Path) -> int:
    if path.is_symlink():
        return 0
    if path.is_file():
        try:
            return path.stat().st_size
        except OSError:
            return 0
    total = 0
    for root, _dirs, files in os.walk(path, followlinks=False):
        for fname in files:
            fpath = Path(root) / fname
            try:
                if not fpath.is_symlink():
                    total += fpath.stat().st_size
            except OSError:
                continue
    return total


def report_largest_entries(out: TextIO, directory: Path) -> None:
    if not directory.is_dir():
        emit(out, f"Directory not present: {directory}")
        return
    emit(out, f"Largest entries in {directory}:")
    try:
        entries = [(dir_size_bytes(entry), entry) for entry in directory.iterdir()]
    except OSError:
        return
    for size, entry in sorted(entries, key=lambda item: item[0])[-20:]:
        emit(out, f"{size / (1024 * 1024):10.1f} MiB  {entry}")


def collect(out: TextIO, build_dir: Path, tpl_logs_dir: Path) -> None:
    section(out, "System & OS")
    emit(out, platform.platform())
    os_release = Path("/etc/os-release")
    if os_release.is_file():
        try:
            emit(out, os_release.read_text(encoding="utf-8", errors="replace").rstrip())
        except OSError:
            pass
    elif shutil.which("sw_vers"):
        emit(out, run_full(["sw_vers"]))

    section(out, "Tool Versions")
    for tool in ("cmake", "ninja", "ccache", "gcc", "g++", "gfortran", "python3", "mpicxx"):
        if shutil.which(tool):
            first = run_first_line([tool, "--version"])
            emit(out, f"{tool}: {first}")

    section(out, "Disk Usage")
    if shutil.which("df"):
        emit(out, run_full(["df", "-h", "."]))
    else:
        usage = shutil.disk_usage(".")
        emit(out, f"total={usage.total} used={usage.used} free={usage.free}")

    section(out, "ccache Statistics")
    if shutil.which("ccache"):
        emit(out, run_full(["ccache", "-s"]))
    else:
        emit(out, "ccache not installed.")

    section(out, "Build Directory Sizes")
    report_largest_entries(out, build_dir)
    report_largest_entries(out, Path("build"))
    report_largest_entries(out, Path("external_distributions/build"))

    section(out, "Failing CTest Logs")
    failed_list = build_dir / "Testing" / "Temporary" / "LastTestsFailed.log"
    last_test_log = build_dir / "Testing" / "Temporary" / "LastTest.log"
    if failed_list.is_file():
        emit(out, f"--- {failed_list} ---")
        try:
            emit(out, failed_list.read_text(encoding="utf-8", errors="replace").rstrip())
        except OSError:
            pass
    else:
        emit(out, f"No LastTestsFailed.log found at {failed_list}")
    if last_test_log.is_file():
        emit(out, f"--- tail -n 120 {last_test_log} ---")
        try:
            with last_test_log.open("r", encoding="utf-8", errors="replace") as handle:
                out.writelines(deque(handle, maxlen=120))
        except OSError:
            pass

    section(out, "Third-Party Library Logs")
    if tpl_logs_dir.is_dir():
        files = sorted(
            str(p)
            for p in tpl_logs_dir.rglob("*")
            if p.is_file() and len(p.relative_to(tpl_logs_dir).parts) <= 2
        )
        for path in files:
            emit(out, path)
    else:
        emit(out, f"No TPL logs directory found at {tpl_logs_dir}")

    section(out, "Safe Environment Allowlist")
    for var in SAFE_ENV_ALLOWLIST:
        if var in os.environ:
            emit(out, f"{var}={os.environ[var]}")


class _Tee:
    def __init__(self, first: TextIO, second: TextIO) -> None:
        self._first = first
        self._second = second

    def write(self, data: str) -> int:
        self._first.write(data)
        return self._second.write(data)

    def flush(self) -> None:
        self._first.flush()
        self._second.flush()


@click.command(help=__doc__)
@click.option(
    "--build-dir", default="demo_drivers/build", show_default=True, help="Demo drivers build dir."
)
@click.option(
    "--tpl-logs-dir",
    default="external_distributions/build/logs",
    show_default=True,
    help="Third-party library logs dir.",
)
@click.option("--output-file", default="", help="Optional path to also write diagnostics report.")
@click.option("-v", "--verbose", is_flag=True, help="Enable debug logging.")
def cli(build_dir: str, tpl_logs_dir: str, output_file: str, verbose: bool) -> None:
    logger = configure_logging("collect-diagnostics", verbose=verbose)
    try:
        if output_file:
            out_path = Path(output_file)
            out_path.parent.mkdir(parents=True, exist_ok=True)
            with out_path.open("w", encoding="utf-8") as handle:
                collect(_Tee(sys.stdout, handle), Path(build_dir), Path(tpl_logs_dir))
            logger.info("Diagnostics written to '{}'.", out_path)
        else:
            collect(sys.stdout, Path(build_dir), Path(tpl_logs_dir))
    except Exception as exc:  # noqa: BLE001 - best-effort diagnostics must never fail CI
        logger.warning("Diagnostics collection encountered an error: {}", exc)


if __name__ == "__main__":
    cli()
