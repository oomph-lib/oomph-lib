"""Common logging configuration for oomph-lib Python scripts using loguru."""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import TextIO

from loguru import logger as _base_logger

LOG_FORMAT = (
    "<bold>oomph-lib-ci</bold> "
    "<green>{time:HH:mm:ss}</green> "
    "[<level>{level:<7}</level>] "
    "<cyan>{extra[name]}</cyan>: "
    "<level>{message}</level>"
)


def _supports_color(stream: TextIO) -> bool:
    if os.environ.get("NO_COLOR"):
        return False
    isatty = getattr(stream, "isatty", None)
    return bool(isatty and isatty())


def get_logger(
    name: str,
    *,
    verbose: bool = False,
    stream: TextIO | None = None,
    use_color: bool | None = None,
    log_file: str | Path | None = None,
):
    """Configure and return a bound loguru logger for oomph-lib tooling.

    Defaults to stderr so stdout remains clean for machine-readable output.
    Color is enabled automatically for TTY streams unless ``NO_COLOR`` is set
    or ``use_color`` is explicitly provided.
    """
    target_stream = sys.stderr if stream is None else stream
    colorize = _supports_color(target_stream) if use_color is None else use_color
    level = "DEBUG" if verbose else "INFO"

    _base_logger.remove()
    _base_logger.configure(extra={"name": name})
    _base_logger.add(
        target_stream,
        level=level,
        format=LOG_FORMAT,
        colorize=colorize,
        backtrace=verbose,
        diagnose=False,
    )

    if log_file is not None:
        log_path = Path(log_file)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        _base_logger.add(
            log_path,
            level=level,
            format=LOG_FORMAT,
            colorize=False,
            encoding="utf-8",
            backtrace=verbose,
            diagnose=False,
        )

    return _base_logger.bind(name=name)
