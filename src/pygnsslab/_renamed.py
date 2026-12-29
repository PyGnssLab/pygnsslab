"""Old names that still work.

A name of the public interface that changes keeps working for some time: the old one is translated into the new one, with a
``FutureWarning`` that names it (``docs/interface.md``).
"""

from __future__ import annotations

import functools
import warnings


def _warn(where: str, old: str, new: str, level: int = 3) -> None:
    warnings.warn(f"{where}: {old!r} is now called {new!r}; the old name will be removed in version 2.0", FutureWarning, stacklevel=level)


def _translate(where: str, names: dict, given: dict) -> dict:
    for old, new in names.items():
        if old in given:
            if new in given:
                raise TypeError(f"{where}: {new!r} and its old name {old!r} are both given")
            _warn(where, old, new, 4)
            given[new] = given.pop(old)
    return given


def old_order(where: str, order: str) -> None:
    """Warning of a function that was called with its first two arguments in the order of earlier versions."""
    warnings.warn(f"{where}: the order of the arguments is now ({order}, ...); the old order will not work in version 2.0", FutureWarning, stacklevel=3)


def renamed_arguments(**names):
    """Decorator of a function: ``old="new"`` for every argument that got another name."""
    def wrap(function):
        @functools.wraps(function)
        def call(*args, **kwargs):
            return function(*args, **_translate(function.__name__ + "()", names, kwargs))
        return call
    return wrap


def renamed_fields(**names):
    """Decorator of a data class with settings: ``old="new"`` for every field that got another name."""
    def wrap(cls):
        init = cls.__init__

        @functools.wraps(init)
        def __init__(self, *args, **kwargs):
            init(self, *args, **_translate(cls.__name__, names, kwargs))

        def alias(old, new):
            def get(self):
                _warn(cls.__name__, old, new)
                return getattr(self, new)

            def put(self, value):
                _warn(cls.__name__, old, new)
                setattr(self, new, value)

            return property(get, put, doc=f"old name of ``{new}``")

        cls.__init__ = __init__
        for old, new in names.items():
            setattr(cls, old, alias(old, new))
        cls._renamed = dict(names)
        return cls
    return wrap
