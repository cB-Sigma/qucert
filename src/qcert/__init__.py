"""qcert: an independent checker for qassert proof certificates (format 1.x).

Written from the format specification alone; shares no code with qassert.
Standard library only.
"""

from .checker import check, check_bytes
from .errors import Limits, Result

__version__ = "0.1.0"
__all__ = ["check", "check_bytes", "Limits", "Result", "__version__"]
