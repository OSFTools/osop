# (C) Crown Copyright, Met Office. All rights reserved.
#
# This file is part of osop and is released under the BSD 3-Clause license.
# See LICENSE in the root of the repository for full licensing details.
"""Tests for script logging setup helpers."""

from datetime import datetime
import logging

from osop.logging_utils import build_logfile_path, configure_script_logging


def _reset_root_handlers():
    root_logger = logging.getLogger()
    for handler in list(root_logger.handlers):
        root_logger.removeHandler(handler)
        handler.close()


def test_build_logfile_path_renders_expected_name(tmp_path):
    log_path = build_logfile_path(
        tmp_path,
        "products_log",
        ("2m_temperature", "ecmwf", 5),
        timestamp=datetime(2026, 12, 7, 11, 59, 0),
    )

    assert (
        log_path
        == tmp_path / "products_log_2m_temperature_ecmwf_5_2026.12.07_11.59.00.txt"
    )


def test_configure_script_logging_writes_to_file(tmp_path):
    logfile = tmp_path / "logs" / "test.log"
    _reset_root_handlers()
    try:
        configure_script_logging(logfile)
        logging.getLogger("test-logger").info("hello logging helper")
        logging.shutdown()
    finally:
        _reset_root_handlers()

    assert logfile.exists()
    assert "hello logging helper" in logfile.read_text(encoding="utf-8")
