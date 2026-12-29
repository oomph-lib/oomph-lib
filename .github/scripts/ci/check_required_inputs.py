#!/usr/bin/env python3
"""Validate required CI inputs, flags, and relative test paths."""

import re
import sys

import click

from logging_config import configure_logging

_VERSION_RE = re.compile(r"^[0-9]+(\.[0-9]+){1,3}$")
_POSITIVE_INT_RE = re.compile(r"^[1-9][0-9]*$")
_SAFE_TOKEN_RE = re.compile(r"^[A-Za-z0-9._-]+$")


class ValidationError(ValueError):
    """Raised when a CI input fails validation."""


def check_non_empty(name: str, value: str) -> str:
    if not value:
        raise ValidationError(f"Input '{name}' must not be empty.")
    return value


def check_on_off(name: str, value: str) -> str:
    if value not in {"ON", "OFF"}:
        raise ValidationError(f"Input '{name}' must be 'ON' or 'OFF', got '{value}'.")
    return value


def check_version(name: str, value: str) -> str:
    check_non_empty(name, value)
    if not _VERSION_RE.match(value):
        raise ValidationError(
            f"Input '{name}' must be a numeric dot-separated version (e.g. 5.8.1), got '{value}'."
        )
    return value


def check_mode(name: str, value: str) -> str:
    if value not in {"full", "selected"}:
        raise ValidationError(f"Input '{name}' must be 'full' or 'selected', got '{value}'.")
    return value


def check_positive_int(name: str, value: str) -> str:
    if not _POSITIVE_INT_RE.match(value):
        raise ValidationError(f"Input '{name}' must be a positive integer, got '{value}'.")
    return value


def check_safe_token(name: str, value: str) -> str:
    check_non_empty(name, value)
    if not _SAFE_TOKEN_RE.match(value):
        raise ValidationError(
            f"Input '{name}' contains unsafe characters (allowed: A-Z a-z 0-9 . _ -), got '{value}'."
        )
    return value


def check_demo_dir(value: str) -> str:
    check_non_empty("test_dir", value)
    if any(ch in value for ch in ("\x00", "\n", "\r", "\t", "\\")):
        raise ValidationError(
            "Input 'test_dir' contains forbidden control characters or backslashes."
        )
    if value.startswith("/"):
        raise ValidationError(
            f"Input 'test_dir' must be a relative path under demo_drivers, not '{value}'."
        )
    if ".." in value.split("/"):
        raise ValidationError(
            f"Input 'test_dir' must not contain '..' path traversal segments: '{value}'."
        )
    return value


def _run_check(logger, fn) -> None:
    try:
        fn()
    except ValidationError as exc:
        logger.error("{}", exc)
        sys.exit(1)


@click.group(help=__doc__)
@click.option("-v", "--verbose", is_flag=True, help="Enable debug logging.")
@click.pass_context
def cli(ctx: click.Context, verbose: bool) -> None:
    ctx.obj = configure_logging("check-inputs", verbose=verbose)


@cli.command("non-empty")
@click.argument("name")
@click.argument("value")
@click.pass_obj
def cmd_non_empty(logger, name: str, value: str) -> None:
    _run_check(logger, lambda: check_non_empty(name, value))


@cli.command("on-off")
@click.argument("name")
@click.argument("value")
@click.pass_obj
def cmd_on_off(logger, name: str, value: str) -> None:
    _run_check(logger, lambda: check_on_off(name, value))


@cli.command("version")
@click.argument("name")
@click.argument("value")
@click.pass_obj
def cmd_version(logger, name: str, value: str) -> None:
    _run_check(logger, lambda: check_version(name, value))


@cli.command("mode")
@click.argument("name")
@click.argument("value")
@click.pass_obj
def cmd_mode(logger, name: str, value: str) -> None:
    _run_check(logger, lambda: check_mode(name, value))


@cli.command("positive-int")
@click.argument("name")
@click.argument("value")
@click.pass_obj
def cmd_positive_int(logger, name: str, value: str) -> None:
    _run_check(logger, lambda: check_positive_int(name, value))


@cli.command("safe-token")
@click.argument("name")
@click.argument("value")
@click.pass_obj
def cmd_safe_token(logger, name: str, value: str) -> None:
    _run_check(logger, lambda: check_safe_token(name, value))


@cli.command("demo-dir")
@click.argument("value")
@click.pass_obj
def cmd_demo_dir(logger, value: str) -> None:
    _run_check(logger, lambda: check_demo_dir(value))


if __name__ == "__main__":
    cli()
