"""Name every option a library call accepts.

A recorded campaign keeps the values its library used. This helper
passes each accepted keyword by name, so the call does not leave a
library default unstated. A keyword the installed library does not
accept is left out.
"""

from __future__ import annotations

import inspect


def accepted(factory, **stated):
    """Return the stated keywords the factory accepts."""
    try:
        signature = inspect.signature(factory)
    except (TypeError, ValueError):
        return dict(stated)
    parameters = signature.parameters
    if any(item.kind == inspect.Parameter.VAR_KEYWORD for item in parameters.values()):
        return dict(stated)
    return {name: value for name, value in stated.items() if name in parameters}
