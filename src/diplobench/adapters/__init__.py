"""Caller output adapters.

Importing this package registers every bundled adapter. Third-party
adapters register themselves by applying :func:`register` to a
:class:`CallerAdapter` subclass at import time.
"""

from __future__ import annotations

# Imported for their registration side effects. Order sets nothing
# except the order adapters appear in error messages.
from . import aldy, pharmcat, pharminform, stellarpgx, table  # noqa: F401
from .base import (
    AdapterError,
    CallerAdapter,
    CallSet,
    available_adapters,
    get_adapter,
    register,
)

__all__ = [
    "AdapterError",
    "CallerAdapter",
    "CallSet",
    "available_adapters",
    "get_adapter",
    "register",
]
