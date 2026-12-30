"""Warning categories for messages that belong in a run's ``results.txt``.

Library code raises ``warnings.warn(msg, FlaapWarning)`` (a result that may be wrong or degraded) or
``warnings.warn(msg, FlaapNotice)`` (an automatic choice the user should know about).  The launcher
(:func:`flaap.launcher.runner.run`) records both while a route runs, logs them and writes them to the
``warnings`` / ``notices`` summary entries; outside the launcher they behave as ordinary Python warnings.
"""
from __future__ import annotations

import warnings


class FlaapWarning(UserWarning):
    """A computed result may be inaccurate (fit error, extrapolation, degenerate spline, ...)."""


class FlaapNotice(UserWarning):
    """FLAAP made an automatic choice the user should know about (e.g. spline type switched)."""


def warn(msg: str, notice: bool = False, stacklevel: int = 2):
    warnings.warn(msg, FlaapNotice if notice else FlaapWarning, stacklevel=stacklevel + 1)


def say(verbose, line: str):
    """A progress line of a solver that has a true ``verbose``: a function takes the line (the launcher passes the
    log of the run), any other value prints it."""
    (verbose if callable(verbose) else print)(line)
