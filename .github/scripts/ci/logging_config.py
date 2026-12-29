"""Shared logging wrapper for oomph-lib CI helpers.
"""

import os
import sys
from pathlib import Path
from typing import TextIO

_REPO_SCRIPTS = Path(__file__).resolve().parents[3] / "scripts"
if (_REPO_SCRIPTS / "oomph_logger.py").is_file() and str(_REPO_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_REPO_SCRIPTS))

try:
    """Attempt an import of the generic oomph python logger (in future this can become common accross ./scripts),
       otherwise inehrit a base logger of simillar structure."""
    from oomph_logger import get_logger as _get_logger
except ImportError:
    from loguru import logger as _base_logger

    _LOG_FORMAT = (
        "<bold>oomph-lib-ci</bold> "
        "<green>{time:HH:mm:ss}</green> "
        "[<level>{level:<7}</level>] "
        "<cyan>{extra[name]}</cyan>: "
        "<level>{message}</level>"
    )

    def _get_logger(
        name: str,
        *,
        verbose: bool = False,
        stream: TextIO | None = None,
        use_color: bool | None = None,
        log_file: str | Path | None = None,
    ):
        target = sys.stderr if stream is None else stream
        isatty = getattr(target, "isatty", None)
        colorize = (
            (not os.environ.get("NO_COLOR") and bool(isatty and isatty()))
            if use_color is None
            else use_color
        )
        level = "DEBUG" if verbose else "INFO"

        _base_logger.remove()
        _base_logger.configure(extra={"name": name})
        _base_logger.add(
            target,
            level=level,
            format=_LOG_FORMAT,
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
                format=_LOG_FORMAT,
                colorize=False,
                encoding="utf-8",
                backtrace=verbose,
                diagnose=False,
            )

        return _base_logger.bind(name=name)


def configure_logging(name: str, verbose: bool = False):
    """Configure and return a bound loguru stderr logger."""
    return _get_logger(name, verbose=verbose)
