#!/usr/bin/env python3
"""Generate safe, unique CI artifact names."""

import sys

import click

from check_required_inputs import ValidationError, check_on_off, check_safe_token
from logging_config import configure_logging


def validation_artifact_name(os_name: str, arch: str, mpi: str, tpl: str) -> str:
    check_safe_token("os", os_name)
    check_safe_token("arch", arch)
    check_on_off("mpi", mpi)
    check_on_off("tpl", tpl)
    return f"validation-{os_name}-{arch}-mpi-{mpi}-tpl-{tpl}"


def tpl_logs_artifact_name(os_name: str, arch: str, mpi: str) -> str:
    check_safe_token("os", os_name)
    check_safe_token("arch", arch)
    check_on_off("mpi", mpi)
    return f"tpl-logs-{os_name}-{arch}-mpi-{mpi}"


def test_results_artifact_name(run_id: str, job_index: str) -> str:
    check_safe_token("run-id", run_id)
    check_safe_token("job-index", job_index)
    return f"test-results-{run_id}-{job_index}"


@click.group(help=__doc__)
@click.option("-v", "--verbose", is_flag=True, help="Enable debug logging.")
@click.pass_context
def cli(ctx: click.Context, verbose: bool) -> None:
    ctx.obj = configure_logging("artifact-name", verbose=verbose)


@cli.command("validation")
@click.option("--os", "os_name", required=True, help="Runner OS identifier.")
@click.option("--arch", required=True, help="Runner architecture identifier.")
@click.option("--mpi", required=True, help="MPI flag (ON or OFF).")
@click.option("--tpl", required=True, help="TPL flag (ON or OFF).")
@click.pass_obj
def cmd_validation(logger, os_name: str, arch: str, mpi: str, tpl: str) -> None:
    try:
        click.echo(validation_artifact_name(os_name, arch, mpi, tpl))
    except ValidationError as exc:
        logger.error("{}", exc)
        sys.exit(1)


@cli.command("tpl-logs")
@click.option("--os", "os_name", required=True, help="Runner OS identifier.")
@click.option("--arch", required=True, help="Runner architecture identifier.")
@click.option("--mpi", required=True, help="MPI flag (ON or OFF).")
@click.pass_obj
def cmd_tpl_logs(logger, os_name: str, arch: str, mpi: str) -> None:
    try:
        click.echo(tpl_logs_artifact_name(os_name, arch, mpi))
    except ValidationError as exc:
        logger.error("{}", exc)
        sys.exit(1)


@cli.command("test-results")
@click.option("--run-id", required=True, help="Workflow run ID.")
@click.option("--job-index", required=True, help="Matrix job index.")
@click.pass_obj
def cmd_test_results(logger, run_id: str, job_index: str) -> None:
    try:
        click.echo(test_results_artifact_name(run_id, job_index))
    except ValidationError as exc:
        logger.error("{}", exc)
        sys.exit(1)


if __name__ == "__main__":
    cli()
