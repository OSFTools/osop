# (C) Crown Copyright, Met Office. All rights reserved.
#
# This file is part of osop and is released under the BSD 3-Clause license.
# See LICENSE in the root of the repository for full licensing details.
"""Helpers for consistent script logging configuration."""

from __future__ import annotations

from datetime import datetime
import logging
from pathlib import Path
from typing import Iterable


def build_logfile_path(
    logdir: str | Path,
    prefix: str,
    parts: Iterable[object] = (),
    timestamp: datetime | None = None,
) -> Path:
    """Build a timestamped log path from a directory and filename components.

    Parameters
    ----------
    logdir : str or pathlib.Path
        Directory where log files should be written.
    prefix : str
        Base filename prefix.
    parts : iterable, optional
        Additional filename components to append after ``prefix``.
    timestamp : datetime, optional
        Timestamp used in the filename. Defaults to current local time.

    Returns
    -------
    pathlib.Path
        Full path to a timestamped logfile.
    """
    timestamp_value = timestamp or datetime.today()
    component_str = "_".join(str(part) for part in parts if str(part))
    if component_str:
        stem = f"{prefix}_{component_str}"
    else:
        stem = prefix

    return Path(logdir) / f"{stem}_{timestamp_value.strftime('%Y.%m.%d_%H.%M.%S')}.txt"


def configure_script_logging(
    logfile: Path,
    *,
    level: int = logging.INFO,
    capture_warnings: bool = False,
) -> Path:
    """Configure root logging for a script entrypoint.

    Parameters
    ----------
    logfile : str or pathlib.Path
        Logfile path to write to.
    level : int, optional
        Logging level for the root logger.
    capture_warnings : bool, optional
        If True, route ``warnings.warn`` messages into logging.

    Returns
    -------
    pathlib.Path
        Resolved logfile path.
    """
    logfile = Path(logfile)
    logfile.parent.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=level,
        filename=logfile,
        encoding="utf-8",
        filemode="w",
        format="{asctime} - {levelname} - {message}",
        style="{",
        datefmt="%Y.%m.%d %H.%M",
        force=True,
    )
    if capture_warnings:
        logging.captureWarnings(True)
    return logfile
