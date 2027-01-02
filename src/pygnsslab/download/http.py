"""Minimal HTTP(S) client for GNSS archives (standard library only).

Honours the usual proxy and certificate environment variables
(``HTTPS_PROXY``, ``SSL_CERT_FILE``).  NASA Earthdata (CDDIS) logins are
taken from ``~/.netrc`` (machine ``urs.earthdata.nasa.gov``) or from the
environment variables ``EARTHDATA_USERNAME`` and ``EARTHDATA_PASSWORD``.
"""

from __future__ import annotations

import base64
import html
import http.client
import http.cookiejar
import netrc
import os
import re
import shutil
import ssl
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional

USER_AGENT = "pygnsslab"
_HREF = re.compile(r'href\s*=\s*["\']([^"\'#?]+)["\']', re.IGNORECASE)


class DownloadError(IOError):
    """A file could not be retrieved."""


class ServerUnavailable(DownloadError):
    """The server did not answer, or the connection broke off: the file may well exist."""


EARTHDATA_HOST = "urs.earthdata.nasa.gov"


def earthdata_credentials():
    """``(user, password)`` of the NASA Earthdata login, or ``None``."""
    try:
        auth = netrc.netrc().authenticators(EARTHDATA_HOST)
    except (FileNotFoundError, netrc.NetrcParseError, OSError):
        auth = None
    if auth and auth[0] and auth[2]:
        return auth[0], auth[2]
    user, password = os.environ.get("EARTHDATA_USERNAME"), os.environ.get("EARTHDATA_PASSWORD")
    if user and password:
        return user, password
    return None


class _EarthdataAuth(urllib.request.BaseHandler):
    """Sends the Earthdata login with every request to the login server.

    The server answers an unauthenticated request with a login page (HTTP
    200) instead of a challenge, so the credentials are sent up front; the
    CDDIS redirects then lead back to the file with a session cookie.
    """

    def __init__(self, user: str, password: str):
        token = base64.b64encode(f"{user}:{password}".encode()).decode("ascii")
        self._header = f"Basic {token}"

    def https_request(self, req):
        if req.host.split(":")[0].lower() == EARTHDATA_HOST:
            req.add_unredirected_header("Authorization", self._header)
        return req


def _receive(resp, out) -> str:
    """Write the answer of a server to a file; what went wrong, or an empty text.

    Python does not complain if a connection ends before the announced length."""
    try:
        shutil.copyfileobj(resp, out, 1 << 16)
    except (http.client.HTTPException, ConnectionError, TimeoutError, ssl.SSLError) as exc:
        return f"the connection broke off ({type(exc).__name__}: {exc})"
    length = resp.headers.get("Content-Length") or ""
    if length.isdigit() and out.tell() != int(length):
        return f"the connection broke off after {out.tell()} of {length} bytes"
    return ""


class HttpClient:
    """Fetch files and directory listings with retries and a listing cache."""

    def __init__(self, timeout: float = 120.0, retries: int = 4, verbose: bool = False):
        self.timeout = timeout
        self.retries = retries
        self.verbose = verbose
        self._listing: Dict[str, List[str]] = {}
        self._silent: Dict[str, float] = {}                       # server -> time when it did not answer
        handlers = [urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar())]
        # Earthdata login (CDDIS): ~/.netrc or environment variables
        auth = earthdata_credentials()
        if auth:
            handlers.append(_EarthdataAuth(*auth))
        self.has_earthdata_login = bool(auth)
        self._opener = urllib.request.build_opener(*handlers)
        self._opener.addheaders = [("User-Agent", USER_AGENT)]

    def _log(self, msg: str) -> None:
        if self.verbose:
            print(msg, flush=True)

    def _open(self, url: str):
        """The answer of the server.  :class:`DownloadError` if it says that there is no such file,
        :class:`ServerUnavailable` if it says nothing, also after some tries."""
        host, start, reason = urllib.parse.urlsplit(url).netloc, time.monotonic(), ""
        # a server that was silent a moment ago gets one short try, not the whole waiting time again
        silent = start - self._silent.get(host, -float("inf")) < 60.0
        for attempt in range(1 if silent else self.retries):
            if attempt:
                self._log(f"{host} does not answer ({reason}); trying again")
                time.sleep(1.5 * 2 ** (attempt - 1))
            try:
                resp = self._opener.open(url, timeout=min(self.timeout, 20.0) if silent else self.timeout)
                self._silent.pop(host, None)
                return resp
            except urllib.error.HTTPError as exc:
                if exc.code in (400, 401, 403, 404, 410):
                    self._silent.pop(host, None)
                    raise DownloadError(f"HTTP {exc.code} for {url}") from exc
                reason = f"HTTP {exc.code}"
            except (OSError, http.client.HTTPException) as exc:            # also URLError and timeouts
                reason = str(getattr(exc, "reason", "") or exc) or type(exc).__name__
            if time.monotonic() - start > 1.5 * self.timeout:
                break
        self._silent[host] = time.monotonic()
        raise ServerUnavailable(f"{host} does not answer ({reason}). Try again later, or check the connection to the Internet. Address: {url}")

    def exists(self, url: str) -> bool:
        """True if the URL can be opened."""
        try:
            with self._open(url) as resp:
                resp.read(1)
            return True
        except DownloadError:
            return False

    def list_dir(self, url: str) -> List[str]:
        """File and directory names of an HTML directory index.

        Returns an empty list if there is no such page (some archives do not
        offer listings).  A server that does not answer is an error
        (:class:`ServerUnavailable`), not an empty directory.
        """
        if not url.endswith("/"):
            url += "/"
        if url in self._listing:
            return self._listing[url]
        names: List[str] = []
        try:
            with self._open(url) as resp:
                text = resp.read().decode("utf-8", "replace")
        except ServerUnavailable:
            raise
        except DownloadError:
            text = ""
        except (OSError, http.client.HTTPException) as exc:
            raise ServerUnavailable(f"the connection broke off while {url} was read ({type(exc).__name__}: {exc})") from exc
        for m in _HREF.finditer(text):
            name = html.unescape(m.group(1)).strip()
            if name.startswith(("http://", "https://", "/", "..", "mailto:")):
                continue
            names.append(name)
        self._listing[url] = names
        return names

    def fetch(self, url: str, dest: Path, overwrite: bool = False) -> Path:
        """Download ``url`` to ``dest`` (atomically); existing files are kept."""
        dest = Path(dest)
        if dest.exists() and dest.stat().st_size > 0 and not overwrite:
            return dest
        dest.parent.mkdir(parents=True, exist_ok=True)
        self._log(f"downloading {url}")
        problem = ""
        for attempt in range(self.retries):
            with self._open(url) as resp:
                ctype = resp.headers.get("Content-Type", "")
                fd, tmp = tempfile.mkstemp(dir=str(dest.parent), prefix=".part-")
                try:
                    with os.fdopen(fd, "wb") as out:
                        problem = _receive(resp, out)
                    if not problem:
                        # a login page instead of the file (CDDIS without credentials)
                        if "text/html" in ctype and not dest.name.lower().endswith((".html", ".htm")):
                            with open(tmp, "rb") as fh:
                                head = fh.read(512).lower()
                            if b"<html" in head or b"<!doctype html" in head:
                                raise DownloadError(
                                    f"{url} returned an HTML page instead of the file (authentication required?)"
                                )
                        os.replace(tmp, dest)
                        return dest
                finally:
                    if os.path.exists(tmp):
                        os.unlink(tmp)
            self._log(f"{problem}; trying again")
            time.sleep(1.5 * (attempt + 1))
        raise ServerUnavailable(f"cannot fetch {url}: {problem}")
