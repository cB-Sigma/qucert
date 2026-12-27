"""qucert: an independent checker for qassert proof certificates (format 1.x).

Written from the format specification alone; shares no code with qassert.
Standard library only.
"""

from ._version import __version__
from .checker import check, check_bytes
from .errors import Limits, Result

__all__ = ["check", "check_bytes", "Limits", "Result", "__version__"]
