#!/usr/bin/env python3
"""Run oomph-lib CTest self-tests in full or selected mode."""

import os
import shlex
import subprocess
import sys
from pathlib import Path

import click

from check_required_inputs import (
    ValidationError,
    check_demo_dir,
    check_mode,
    check_non_empty,
    check_positive_int,
    check_safe_token,
)
from logging_config import configure_logging


def detect_jobs() -> int:
    return os.cpu_count() or 1


def resolve_test_dir(build_root: Path, mode: str, test_dir: str) -> Path:
    if not build_root.is_dir():
        raise ValidationError(f"Demo drivers build root does not exist: '{build_root}'")

    resolved_root = build_root.resolve()
    if mode == "selected" or test_dir:
        check_demo_dir(test_dir)
        candidate = resolved_root / test_dir
    else:
        candidate = resolved_root

    resolved_target = candidate.resolve()
    if resolved_target != resolved_root and not resolved_target.is_relative_to(resolved_root):
        raise ValidationError(
            f"Resolved test directory '{resolved_target}' escapes build root '{resolved_root}'."
        )

    if not resolved_target.is_dir():
        raise ValidationError(f"No corresponding CTest build directory exists: '{resolved_target}'")

    if not (resolved_target / "CTestTestfile.cmake").is_file():
        raise ValidationError(
            f"Directory is not a valid CTest directory (missing CTestTestfile.cmake): '{resolved_target}'"
        )

    return resolved_target


def run_ctest_with_log(cmd: list[str], log_file: Path) -> int:
    log_file.parent.mkdir(parents=True, exist_ok=True)
    with (
        log_file.open("w", encoding="utf-8") as log_handle,
        subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
        ) as proc,
    ):
        assert proc.stdout is not None
        for line in proc.stdout:
            sys.stdout.write(line)
            log_handle.write(line)
        return proc.wait()


def run_summary(logger, summary_script: Path, validation_log: Path) -> None:
    if not summary_script.is_file():
        logger.warning("Summary script not found at '{}'; skipping summary.", summary_script)
        return
    if not validation_log.is_file():
        logger.warning("Validation log not found at '{}'; skipping summary.", validation_log)
        return

    logger.info("Generating validation summary from '{}'...", validation_log)
    result = subprocess.run([sys.executable, str(summary_script), str(validation_log)], check=False)
    if result.returncode != 0:
        logger.warning("Validation summary generator exited with status {}.", result.returncode)


@click.command(help=__doc__)
@click.option("--mode", required=True, help="Test execution mode: full or selected.")
@click.option(
    "--test-dir",
    default="",
    help="Subdirectory below demo_drivers (required for selected mode).",
)
@click.option(
    "--build-root", default="demo_drivers/build", show_default=True, help="Demo drivers build root."
)
@click.option("--preset", default="ci", show_default=True, help="CTest preset name.")
@click.option("--jobs", default="", help="Parallelism count (default: OS CPU count).")
@click.option(
    "--log-file", default="ctest-output.log", show_default=True, help="CTest combined output log."
)
@click.option(
    "--validation-log", default="validation.log", show_default=True, help="Path to validation.log."
)
@click.option(
    "--summary-script",
    default=".github/generate_validation_log_summary.py",
    show_default=True,
    help="Path to summary Python script.",
)
@click.option("--dry-run", is_flag=True, help="Print validated command without running CTest.")
@click.option("-v", "--verbose", is_flag=True, help="Enable debug logging.")
def cli(
    mode: str,
    test_dir: str,
    build_root: str,
    preset: str,
    jobs: str,
    log_file: str,
    validation_log: str,
    summary_script: str,
    dry_run: bool,
    verbose: bool,
) -> None:
    logger = configure_logging("self-test", verbose=verbose)
    try:
        check_mode("mode", mode)
        check_safe_token("preset", preset)
        check_non_empty("build-root", build_root)
        check_non_empty("log-file", log_file)
        check_non_empty("validation-log", validation_log)

        resolved_jobs = jobs or str(detect_jobs())
        check_positive_int("jobs", resolved_jobs)

        resolved_test_dir = resolve_test_dir(Path(build_root), mode, test_dir)
    except ValidationError as exc:
        logger.error("{}", exc)
        sys.exit(1)

    ctest_cmd = [
        "ctest",
        "--preset",
        preset,
        "--test-dir",
        str(resolved_test_dir),
        "--no-tests=error",
        "-j",
        resolved_jobs,
    ]

    logger.info("Running CTest (mode={}, jobs={}, log={})", mode, resolved_jobs, log_file)
    logger.info("Command: {}", shlex.join(ctest_cmd))

    if dry_run:
        logger.info("Dry run complete; skipping CTest execution.")
        return

    ctest_rc = run_ctest_with_log(ctest_cmd, Path(log_file))
    logger.info("CTest exited with status {}.", ctest_rc)
    run_summary(logger, Path(summary_script), Path(validation_log))
    sys.exit(ctest_rc)


if __name__ == "__main__":
    cli()
