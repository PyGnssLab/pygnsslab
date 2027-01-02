"""Download of GNSS data and products from public archives."""

import warnings

from .http import DownloadError, HttpClient, ServerUnavailable
from .manager import Archive, Downloader, default_cache_dir

__all__ = ["Archive", "Downloader", "DownloadError", "HttpClient", "ServerUnavailable", "default_cache_dir", "say_if_silent"]


def say_if_silent(exc: Exception, without: str) -> None:
    """For programs that can go on without a file: a warning if it is missing only because a server did not answer."""
    if isinstance(exc, ServerUnavailable):
        warnings.warn(f"{without}, because {exc}", stacklevel=3)
