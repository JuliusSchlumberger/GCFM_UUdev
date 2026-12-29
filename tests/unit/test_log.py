"""Tests for the rule log set-up in src.log."""

import logging

from src.log import WARNING_MARK, setup_logging


def test_setup_logging_marks_only_warnings(tmp_path):
    path = tmp_path / "rule.log"
    root = logging.getLogger()
    saved_handlers, saved_level = root.handlers[:], root.level
    try:
        log = setup_logging(str(path))
        log.info("plain")
        log.warning("watch out")
        for handler in root.handlers:
            handler.close()
    finally:
        root.handlers[:] = saved_handlers
        root.setLevel(saved_level)
    lines = path.read_text(encoding="utf-8").splitlines()
    assert lines == ["plain", WARNING_MARK + "watch out"]
