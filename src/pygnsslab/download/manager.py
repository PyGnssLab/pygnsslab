"""Retrieval of GNSS data and products from public archives.

:class:`Downloader` resolves file names (IGS long names since GPS week 2238
and the legacy short names before), downloads the files into a local cache
and returns their paths.  Archives used:

==========  =====================================================  =========
key         content                                                login
==========  =====================================================  =========
``bkg``     BKG GNSS Data Center: observations, broadcast          no
            navigation, IGS combined products
``code``    CODE analysis centre (AIUB): final / rapid orbits,     no
            clocks, biases, ERP, SINEX, ionosphere maps, incl.
            the multi-GNSS (MGEX) solution
``igs``     files.igs.org: ANTEX, reference frame, station logs    no
``iers``    IERS Earth orientation series and leap seconds         no
``vmf``     TU Wien VMF Data Server: GPT2w / GPT3 grids, VMF3     no
            and GRAD troposphere products (grid- and site-wise)
``cddis``   NASA CDDIS: everything                                 Earthdata
==========  =====================================================  =========
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .. import extensions, gtime
from .http import DownloadError, HttpClient, ServerUnavailable

BKG = "https://igs.bkg.bund.de/root_ftp"
AIUB = "https://download.aiub.unibe.ch"
IGS_FILES = "https://files.igs.org/pub"
CDDIS = "https://cddis.nasa.gov/archive/gnss"
IERS = "https://datacenter.iers.org/data/latestVersion"
VMF = "https://vmf.geo.tuwien.ac.at"
ZENODO = "https://zenodo.org"
GEOIDS = "https://downloads.sourceforge.net/project/geographiclib/geoids-distrib"

#: first GPS week with the long product file names
LONG_NAME_WEEK = 2238

# product type -> (content code, extension) of the long file names
_LONG = {
    "sp3": ("ORB", "SP3"),
    "clk": ("CLK", "CLK"),
    "erp": ("ERP", "ERP"),
    "bia": ("OSB", "BIA"),
    "dcb": ("DCB", "BIA"),
    "snx": ("SOL", "SNX"),
    "ionex": ("GIM", "INX"),
    "tro": ("TRO", "TRO"),
    "att": ("ATT", "OBX"),
}
# product type -> legacy short-name extensions (in order of preference)
_SHORT = {
    "sp3": ("sp3", "eph"),
    "clk": ("clk_30s", "clk"),
    "erp": ("erp",),
    "bia": ("bia",),
    "snx": ("snx",),
    "ionex": ("ion",),
    "tro": ("tro",),
}
# sampling preference per product type (long names)
_SAMPLING = {
    "sp3": ("05M", "15M", "01M", "10M"),
    "clk": ("30S", "05S", "05M"),
    "att": ("30S", "15M", "05M"),
}


@dataclass
class Archive:
    """Where an archive keeps its files.

    The functions return directories, on a server with directory listings
    (``https://...``) or on this computer; the files in them have the usual
    names (IGS long names, or the legacy short ones).

    Attributes
    ----------
    observations, navigation : function (year, day of year) -> directories
    products : function (GPS week, campaign, long names?) -> directories
    centres : analysis centres whose products are looked for here if no
        archive is named, e.g. ``("COD",)``
    locate : for archives with other file names: function ``(what, **details)`` ->
        path or URL of the file, or ``None``.  ``what`` is ``"observations"``
        (details: station, date, rate), ``"navigation"`` (date, version) or
        ``"products"`` (kind, date, ac, campaign, solution)
    """

    observations: Optional[Callable[[int, int], Sequence[str]]] = None
    navigation: Optional[Callable[[int, int], Sequence[str]]] = None
    products: Optional[Callable[[int, str, bool], Sequence[str]]] = None
    centres: Sequence[str] = ()
    locate: Optional[Callable] = None

    @classmethod
    def folder(cls, path) -> "Archive":
        """All files in one folder of this computer."""
        where = [str(Path(path).expanduser().resolve())]
        return cls(lambda year, doy: where, lambda year, doy: where, lambda week, campaign, long_names: where)

    def directories(self, what: str, name: str, *args) -> List[str]:
        function = getattr(self, what)
        if function is None and self.locate is not None:
            return []
        if function is None:
            raise ValueError(f"the archive {name!r} has no {what}")
        return [str(d) for d in function(*args)]


_ARCHIVE_BKG = Archive(
    observations=lambda year, doy: [f"{BKG}/{net}/obs/{year}/{doy:03d}/" for net in ("IGS", "EUREF", "MGEX", "GREF")],
    navigation=lambda year, doy: [f"{BKG}/IGS/BRDC/{year}/{doy:03d}/"],
    products=lambda week, campaign, long_names: (
        ([f"{BKG}/IGS/products/mgex/{week:04d}/"] if campaign == "MGX" else []) if long_names
        else [f"{BKG}/IGS/products/orbits/{week:04d}/"]) + [f"{BKG}/IGS/products/{week:04d}/"],
    centres=("IGS", "CAS"),
)
_ARCHIVE_CDDIS = Archive(
    observations=lambda year, doy: [f"{CDDIS}/data/daily/{year}/{doy:03d}/{year % 100:02d}{k}/" for k in "do"],
    navigation=lambda year, doy: [f"{CDDIS}/data/daily/{year}/{doy:03d}/{year % 100:02d}{k}/" for k in "pn"],
    products=lambda week, campaign, long_names: (
        [f"{CDDIS}/products/mgex/{week:04d}/"] if campaign == "MGX" and long_names else []) + [f"{CDDIS}/products/{week:04d}/"],
)
#: without directory listings: the names of the files are formed in :meth:`Downloader.product`
_ARCHIVE_CODE = Archive(centres=("COD",))


def _local(url: str) -> Optional[Path]:
    """Path of a file or directory on this computer, ``None`` for a URL."""
    text = str(url)
    if text.startswith("file://"):
        return Path(text[7:])
    return None if "://" in text else Path(text).expanduser()


def default_cache_dir() -> Path:
    """Cache directory: ``$PYGNSSLAB_DATA`` or ``~/.pygnsslab``."""
    env = os.environ.get("PYGNSSLAB_DATA")
    return Path(env).expanduser() if env else Path.home() / ".pygnsslab"


def _date_parts(date) -> Tuple[int, int, int, int]:
    """year, day of year, GPS week, day of week."""
    t = gtime.to_datetime64(date).astype("datetime64[D]").astype("datetime64[ns]")
    year, doy = gtime.year_doy(t)
    week, dow = gtime.gps_week_dow(t)
    return int(year), int(doy), int(week), int(dow)


class Downloader:
    """Download GNSS data and products into a local cache.

    Parameters
    ----------
    cache_dir : where files are stored; defaults to ``$PYGNSSLAB_DATA`` or
        ``~/.pygnsslab``
    verbose : print each download
    offline : never access the network, only return cached files
    """

    def __init__(self, cache_dir=None, verbose: bool = False, offline: bool = False, timeout: float = 180.0, archive: str = "bkg"):
        #: archive of observations and navigation files: a name of
        #: :data:`pygnsslab.extensions.archives` or a folder with files
        self.archive = archive
        self.cache_dir = Path(cache_dir).expanduser() if cache_dir else default_cache_dir()
        self.http = HttpClient(timeout=timeout, verbose=verbose)
        self.verbose = verbose
        self.offline = offline

    # ------------------------------------------------------------------
    # generic helpers
    # ------------------------------------------------------------------
    def fetch(self, url: str, subdir: str = "misc", name: Optional[str] = None) -> Path:
        """Download any URL into ``<cache>/<subdir>/`` and return the path."""
        dest = self.cache_dir / subdir / (name or url.rstrip("/").rsplit("/", 1)[-1])
        if dest.exists() and dest.stat().st_size > 0:
            return dest
        if self.offline:
            raise DownloadError(f"{dest} is not in the cache (offline mode)")
        return self.http.fetch(url, dest)

    def _archive(self, name: Optional[str]) -> Tuple[Archive, str]:
        """Archive of this name, or a folder of this computer."""
        name = str(name or self.archive)
        if name not in extensions.archives and Path(name).expanduser().is_dir():
            return Archive.folder(name), name
        return extensions.archives.get(name), name

    def _directories(self, what: str, source: Optional[str], *args) -> List[str]:
        archive, name = self._archive(source)
        return archive.directories(what, name, *args)

    def _located(self, what: str, source: Optional[str], subdir: str, **details) -> Optional[Path]:
        """File named by the ``locate`` function of the archive, if it has one."""
        archive, _ = self._archive(source)
        found = archive.locate(what, **details) if archive.locate is not None else None
        if found is None:
            return None
        here = _local(found)
        if here is None:
            return self.fetch(str(found), subdir)
        return here if here.is_file() else None

    def _cached(self, subdir: str, pattern: str) -> Optional[Path]:
        d = self.cache_dir / subdir
        if not d.is_dir():
            return None
        rx = re.compile(pattern, re.IGNORECASE)
        hits = sorted(p for p in d.iterdir() if rx.fullmatch(p.name) and p.stat().st_size > 0)
        return hits[0] if hits else None

    def _from_listing(self, dirs: Sequence[str], pattern: str, subdir: str, rank=None) -> Optional[Path]:
        """Find the first file matching ``pattern`` in the listed directories.
        Files of this computer are used where they are.  If nothing is found and
        a server did not answer, that is the error: the file may be there."""
        rx = re.compile(pattern, re.IGNORECASE)
        for d in dirs:
            here = _local(d)
            if here is not None and here.is_dir():
                names = [n.name for n in here.iterdir() if n.is_file() and rx.fullmatch(n.name)]
                if names:
                    return here / min(names, key=rank)
        hit = self._cached(subdir, pattern)
        if hit is not None:
            return hit
        if self.offline:
            return None
        silent = None
        for d in dirs:
            if _local(d) is not None:
                continue
            try:
                names = [n for n in self.http.list_dir(d) if rx.fullmatch(n)]
                if names:
                    names.sort(key=rank if rank else None)
                    return self.http.fetch(d.rstrip("/") + "/" + names[0], self.cache_dir / subdir / names[0])
            except ServerUnavailable as exc:
                silent = silent or exc
            except DownloadError:
                continue
        if silent is not None:
            raise silent
        return None

    def _first_existing(self, urls: Iterable[str], subdir: str) -> Optional[Path]:
        """Download the first URL that exists (for archives without listings)."""
        urls = list(urls)
        for u in urls:
            dest = self.cache_dir / subdir / u.rsplit("/", 1)[-1]
            if dest.exists() and dest.stat().st_size > 0:
                return dest
        if self.offline:
            return None
        for u in urls:
            try:
                return self.http.fetch(u, self.cache_dir / subdir / u.rsplit("/", 1)[-1])
            except ServerUnavailable:
                raise                                    # not the second choice because the first could not be asked for
            except DownloadError:
                continue
        return None

    # ------------------------------------------------------------------
    # observations and navigation
    # ------------------------------------------------------------------
    def obs(self, station: str, date, rate: str = "30S", source: Optional[str] = None) -> Path:
        """Daily RINEX observation file of a station.

        ``station`` is the four-character id (``"ISTA"``) or the nine-character
        long name (``"ISTA00TUR"``).  Long-name (RINEX 3/4) files are
        preferred, legacy RINEX 2 names are the fallback.  ``source`` is an
        archive (:data:`pygnsslab.extensions.archives`) or a folder; default:
        the ``archive`` of this object.
        """
        year, doy, _, _ = _date_parts(date)
        sta = station.upper()
        sta4 = sta[:4]
        name = sta if len(sta) == 9 else sta4 + r"\d\d[A-Z]{3}"
        long_pat = name + rf"_[RSU]_{year}{doy:03d}0000_01D_{rate}_MO\.(crx|rnx)(\.gz)?"
        short_pat = rf"{sta4}{doy:03d}0\.{year % 100:02d}[do](\.Z|\.gz)?"
        subdir = f"obs/{year}/{doy:03d}"
        hit = self._located("observations", source, subdir, station=sta, date=date, rate=rate)
        if hit is not None:
            return hit
        dirs = self._obs_dirs(source, year, doy)
        # prefer the receiver-generated file (R) and Hatanaka compression
        rank = lambda n: (0 if "_R_" in n else 1, 0 if ".crx" in n else 1, n)  # noqa: E731
        hit = self._from_listing(dirs, long_pat, subdir, rank) or self._from_listing(dirs, short_pat, subdir)
        if hit is None:
            raise DownloadError(f"no observation file found for {sta} on {year}-{doy:03d} ({source or self.archive})")
        return hit

    def met(self, station: str, date, source: Optional[str] = None) -> Path:
        """Daily RINEX meteorological file of a station (few stations have one)."""
        year, doy, _, _ = _date_parts(date)
        sta = station.upper()
        name = sta if len(sta) == 9 else sta[:4] + r"\d\d[A-Z]{3}"
        pattern = name + rf"_[RSU]_{year}{doy:03d}0000_01D_\w+_MM\.rnx(\.gz)?"
        hit = self._from_listing(self._obs_dirs(source, year, doy), pattern, f"obs/{year}/{doy:03d}")
        if hit is None:
            raise DownloadError(f"no meteorological file found for {sta} on {year}-{doy:03d} ({source or self.archive})")
        return hit

    def _obs_dirs(self, source: Optional[str], year: int, doy: int) -> List[str]:
        return self._directories("observations", source, year, doy)

    def _names(self, directory: str) -> List[str]:
        here = _local(directory)
        if here is not None:
            return sorted(n.name for n in here.iterdir()) if here.is_dir() else []
        return self.http.list_dir(directory)

    def stations(self, date, source: Optional[str] = None) -> List[str]:
        """Station ids with a daily observation file on the given day."""
        year, doy, _, _ = _date_parts(date)
        out = set()
        for d in self._obs_dirs(source, year, doy):
            for n in self._names(d):
                m = re.match(r"([A-Z0-9]{9})_[RSU]_\d{11}_01D_30S_MO\.", n)
                if m:
                    out.add(m.group(1))
                    continue
                m = re.match(r"([a-z0-9]{4})\d{3}0\.\d\d[do]\.", n)
                if m:
                    out.add(m.group(1).upper())
        return sorted(out)

    def nav(self, date, version: int = 3, source: Optional[str] = None) -> Path:
        """Daily merged broadcast navigation file (all constellations).

        ``version=4`` requests the RINEX 4 file of DLR; ``version=2`` the
        legacy GPS-only ``brdc`` file.
        """
        year, doy, _, _ = _date_parts(date)
        yy = year % 100
        subdir = f"nav/{year}/{doy:03d}"
        hit = self._located("navigation", source, subdir, date=date, version=version)
        if hit is not None:
            return hit
        dirs = self._directories("navigation", source, year, doy)
        stamp = f"{year}{doy:03d}0000_01D_MN"
        patterns = {
            4: [rf"BRD400DLR_S_{stamp}\.rnx(\.gz)?"],
            3: [rf"BRDC00IGS_R_{stamp}\.rnx(\.gz)?", rf"BRDM00DLR_S_{stamp}\.rnx(\.gz)?", rf"BRDC00WRD_[RS]_{stamp}\.rnx(\.gz)?"],
            2: [rf"brdc{doy:03d}0\.{yy:02d}n(\.Z|\.gz)?"],
        }
        order = {4: (4, 3, 2), 3: (3, 4, 2), 2: (2, 3)}[version]
        for v in order:
            for pat in patterns[v]:
                hit = self._from_listing(dirs, pat, subdir)
                if hit is not None:
                    return hit
        raise DownloadError(f"no broadcast navigation file found for {year}-{doy:03d} ({source or self.archive})")

    def glonass_nav(self, date, source: Optional[str] = None) -> Path:
        """Legacy RINEX 2 GLONASS navigation file (``brdcDDD0.YYg``)."""
        year, doy, _, _ = _date_parts(date)
        hit = self._from_listing(
            self._directories("navigation", source, year, doy), rf"brdc{doy:03d}0\.{year % 100:02d}g(\.Z|\.gz)?", f"nav/{year}/{doy:03d}"
        )
        if hit is None:
            raise DownloadError(f"no GLONASS navigation file found for {year}-{doy:03d}")
        return hit

    # ------------------------------------------------------------------
    # products
    # ------------------------------------------------------------------
    def product(
        self,
        kind: str,
        date,
        ac: str = "COD",
        campaign: str = "OPS",
        solution: str = "FIN",
        source: Optional[str] = None,
    ) -> Path:
        """One daily product file.

        Parameters
        ----------
        kind : ``"sp3"``, ``"clk"``, ``"erp"``, ``"bia"`` (observable-specific
            biases), ``"dcb"`` (CAS differential code biases), ``"snx"``,
            ``"ionex"``, ``"tro"`` or ``"att"`` (attitude quaternions, ORBEX)
        ac : analysis centre, e.g. ``"IGS"``, ``"COD"``
        campaign : ``"OPS"`` (operational) or ``"MGX"`` (multi-GNSS)
        solution : ``"FIN"`` (final), ``"RAP"`` (rapid) or ``"ULT"`` (ultra-rapid)
        source : archive (:data:`pygnsslab.extensions.archives`) or folder;
            chosen automatically if omitted (an own archive that names the
            analysis centre in ``centres``, ``code`` for CODE products, ``bkg`` for the IGS combination, ``cddis`` for
            the other analysis centres if an Earthdata login is available)
        """
        kind = kind.lower()
        if kind not in _LONG:
            raise ValueError(f"unknown product type {kind!r}")
        ac = ac.upper()
        year, doy, week, dow = _date_parts(date)
        if kind == "dcb":
            ac, campaign, solution = "CAS", "OPS", "RAP"
        if source is None:
            # CODE products from AIUB, the IGS combination from BKG, those of
            # the other analysis centres (e.g. WUM) from CDDIS when an
            # Earthdata login is available
            own = [n for n, a in extensions.archives.own() if ac in a.centres]
            if own:
                source = own[0]
            elif ac in _ARCHIVE_CODE.centres:
                source = "code"
            elif ac in _ARCHIVE_BKG.centres or not getattr(self.http, "has_earthdata_login", False):
                source = "bkg"
            else:
                source = "cddis"
        subdir = f"products/{week:04d}"
        hit = self._located("products", source, subdir, kind=kind, date=date, ac=ac, campaign=campaign, solution=solution)
        if hit is not None:
            return hit
        if week >= LONG_NAME_WEEK:
            hit = self._long_product(kind, ac, campaign, solution, year, doy, week, dow, source, subdir)
        else:
            hit = self._short_product(kind, ac, campaign, solution, year, doy, week, dow, source, subdir)
        if hit is None:
            raise DownloadError(
                f"{ac} {campaign} {solution} {kind} product for {year}-{doy:03d} not found on {source}"
            )
        return hit

    def _long_product(self, kind, ac, campaign, solution, year, doy, week, dow, source, subdir):
        content, ext = _LONG[kind]
        cnum = "0"
        stamp = f"{year}{doy:03d}0000"
        prefix = f"{ac}{cnum}{campaign}{solution}"
        if self._archive(source)[0] is _ARCHIVE_CODE:
            if campaign == "MGX":
                base = [f"{AIUB}/CODE_MGEX/CODE/{year}"]
            elif solution == "FIN":
                base = [f"{AIUB}/CODE/{year}"]
            else:
                base = [f"{AIUB}/CODE", f"{AIUB}/CODE/{year}"]
            combos = {
                "sp3": [("01D", "05M")],
                "clk": [("01D", "30S"), ("01D", "05S")],
                "erp": [("01D", "01D"), ("01D", "12H"), ("03D", "12H")],
                "bia": [("01D", "01D")],
                "snx": [("01D", "01D")],
                "ionex": [("01D", "01H"), ("01D", "02H")],
                "tro": [("01D", "01H"), ("01D", "02H")],
                "att": [("01D", "30S"), ("01D", "15M")],
            }[kind]
            urls = []
            for b in base:
                for span, samp in combos:
                    name = f"{prefix}_{stamp}_{span}_{samp}_{content}.{ext}"
                    urls += [f"{b}/{name}.gz", f"{b}/{name}"]
            return self._first_existing(urls, subdir)
        dirs = self._directories("products", source, week, campaign, True)
        pat = rf"{prefix}_{stamp}_\d\d[DWLMY]_\d\d[SMHD]_{content}\.{ext}(\.gz)?"
        pref = _SAMPLING.get(kind, ())

        def rank(n):
            samp = n.split("_")[3] if n.count("_") >= 4 else ""
            return (pref.index(samp) if samp in pref else len(pref), n)

        hit = self._from_listing(dirs, pat, subdir, rank)
        if hit is None and kind == "erp":
            # weekly ERP file of the IGS combination, named after the week start
            t0 = gtime.from_gps_week(week, 0.0)
            y0, d0 = gtime.year_doy(t0)
            pat = rf"{prefix}_{int(y0)}{int(d0):03d}0000_07D_01D_ERP\.ERP(\.gz)?"
            hit = self._from_listing(dirs, pat, subdir)
        return hit

    def _short_product(self, kind, ac, campaign, solution, year, doy, week, dow, source, subdir):
        if kind not in _SHORT:
            return None
        acl = ac.lower()
        if solution == "RAP" and acl == "igs":
            acl = "igr"
        elif solution == "ULT" and acl == "igs":
            acl = "igu"
        exts = "|".join(re.escape(e) for e in _SHORT[kind])
        if self._archive(source)[0] is _ARCHIVE_CODE:
            base = f"{AIUB}/CODE/{year}"
            urls = []
            for e in _SHORT[kind]:
                e2 = {"sp3": "EPH", "eph": "EPH"}.get(e, e.upper())
                urls.append(f"{base}/COD{week:04d}{dow}.{e2}.Z")
                if kind == "erp":
                    urls.append(f"{base}/COD{week:04d}7.ERP.Z")
            if kind == "ionex":
                urls = [f"{base}/CODG{doy:03d}0.{year % 100:02d}I.Z"]
            return self._first_existing(urls, subdir)
        dirs = self._directories("products", source, week, campaign, False)
        pat = rf"{acl}{week:04d}{dow}\.({exts})(\.Z|\.gz)?"
        order = list(_SHORT[kind])

        def rank(n):
            e = n.split(".", 1)[1].rsplit(".", 1)[0].lower() if "." in n else ""
            return (order.index(e) if e in order else len(order), n)

        hit = self._from_listing(dirs, pat, subdir, rank)
        if hit is None and kind == "erp":
            hit = self._from_listing(dirs, rf"{acl}{week:04d}7\.erp(\.Z|\.gz)?", subdir)
        return hit

    def sp3(self, date, ac: str = "COD", campaign: str = "OPS", solution: str = "FIN", neighbours: bool = False) -> List[Path]:
        """Orbit file(s) of a day.  With ``neighbours=True`` the previous and
        next day are returned as well (if available), which improves the
        interpolation at the day boundaries."""
        t = gtime.to_datetime64(date).astype("datetime64[D]")
        out = []
        days = (-1, 0, 1) if neighbours else (0,)
        for d in days:
            try:
                out.append(self.product("sp3", t + np.timedelta64(d, "D"), ac, campaign, solution))
            except ServerUnavailable:
                raise
            except DownloadError:
                if d == 0:
                    raise
        return out

    def clk(self, date, ac="COD", campaign="OPS", solution="FIN") -> Path:
        return self.product("clk", date, ac, campaign, solution)

    def erp(self, date, ac="COD", campaign="OPS", solution="FIN") -> Path:
        return self.product("erp", date, ac, campaign, solution)

    def bias(self, date, ac="COD", campaign="OPS", solution="FIN") -> Path:
        """Satellite code (and phase) biases; falls back to the CAS DCB
        product when the analysis centre does not provide OSBs."""
        try:
            return self.product("bia", date, ac, campaign, solution)
        except ServerUnavailable:
            raise
        except DownloadError:
            return self.product("dcb", date)

    def sinex(self, date, ac="COD") -> Path:
        """Daily station coordinate solution (SINEX)."""
        return self.product("snx", date, ac, "OPS", "FIN")

    def euref_sinex(self, date) -> Path:
        """EPN (EUREF Permanent GNSS Network) daily combined coordinate
        solution of a day (SINEX), from the BKG archive.

        It holds the coordinates of the EPN stations, also of the many that
        are not in the global solutions of CODE or the IGS, and is the
        natural source of known coordinates for a reference station network
        in Europe (:func:`pygnsslab.pipeline.station_coordinates`).  The
        file name changed over the years (``EUR0OPSSNX``, ``EUR0OPSRAP``,
        ``EUR0E03SNX`` ...); the final solution is preferred.
        """
        year, doy, week, _ = _date_parts(date)
        pattern = rf"EUR0\w{{6}}_{year:04d}{doy:03d}0000_01D_01D_SOL\.SNX\.gz"

        def rank(n: str):
            order = ("OPSSNX", "OPSFIN", "OPSRAP")
            key = n[4:10].upper()
            return order.index(key) if key in order else len(order)

        hit = self._from_listing([f"{BKG}/EUREF/products/{week:04d}/"], pattern, f"products/{week:04d}", rank)
        if hit is None:
            raise DownloadError(f"no EPN daily SINEX solution for {year} {doy:03d} at BKG")
        return hit

    def ionex(self, date, ac="COD") -> Path:
        """Global ionosphere map (IONEX)."""
        return self.product("ionex", date, ac, "OPS", "FIN")

    def tropo(self, date, ac="COD") -> Path:
        """Station troposphere estimates (SINEX_TRO)."""
        return self.product("tro", date, ac, "OPS", "FIN")

    # ------------------------------------------------------------------
    # auxiliary files
    # ------------------------------------------------------------------
    def antex(self, date=None, name: Optional[str] = None, archived: bool = False) -> Path:
        """IGS ANTEX file matching the reference frame of the products of
        ``date`` (``igs20`` since GPS week 2238, ``igs14`` since week 1934,
        ``igs08`` before), or the file given by ``name``.

        By default the current file of the frame is returned.  With
        ``archived=True`` the version that was in use at ``date`` is taken
        from the IGS archive (e.g. ``igs20_2309.atx``): satellite antenna
        offsets are revised from time to time, and for ambiguity resolution
        they have to be those the products were computed with.
        """
        if name is None:
            if date is None:
                name = "igs20"
            else:
                week = _date_parts(date)[2]
                name = "igs20" if week >= 2238 else "igs14" if week >= 1934 else "igs08"
        name = name.lower().replace(".atx", "")
        if archived and date is not None and "_" not in name:
            hit = self._archived_antex(name, _date_parts(date)[2])
            if hit is not None:
                return hit
        urls = [f"{IGS_FILES}/station/general/{name}.atx.gz", f"{IGS_FILES}/station/general/{name}.atx"]
        hit = self._first_existing(urls, "antex")
        if hit is None:
            raise DownloadError(f"ANTEX file {name} not found")
        return hit

    def _archived_antex(self, frame: str, week: int) -> Optional[Path]:
        """Newest archived version of an ANTEX frame released up to ``week``."""
        rx = re.compile(rf"{frame}_(\d{{4}})\.atx(\.gz)?", re.IGNORECASE)

        def pick(names):
            best = None
            for n in names:
                m = rx.fullmatch(n)
                if m and int(m.group(1)) <= week and (best is None or int(m.group(1)) > best[0]):
                    best = (int(m.group(1)), n)
            return best

        url = f"{IGS_FILES}/station/general/pcv_archive/"
        best, silent = None, None
        try:
            best = None if self.offline else pick(self.http.list_dir(url))
        except ServerUnavailable as exc:
            silent = exc
        if best is None:
            # no listing (offline): the newest suitable version in the cache
            d = self.cache_dir / "antex"
            best = pick([p.name for p in d.iterdir()]) if d.is_dir() else None
            if best is None and silent is not None:
                raise silent
            if best is None:
                return None
        return self._first_existing([url + best[1]], "antex")

    def zenodo(self, record: int, names: Optional[Sequence[str]] = None) -> Dict[str, Path]:
        """Files of a Zenodo record (e.g. published GNSS data sets).

        Parameters
        ----------
        record : record number, the digits of ``doi:10.5281/zenodo.<record>``
        names : file names to download; all files of the record by default

        Returns a mapping file name -> local path (``<cache>/zenodo/<record>/``).
        The record's file list is read from the Zenodo API; downloaded files
        are reused from the cache.
        """
        import json

        subdir = f"zenodo/{int(record)}"
        index = self.cache_dir / subdir / "record.json"
        if not (index.exists() and index.stat().st_size > 0):
            if self.offline:
                raise DownloadError(f"Zenodo record {record} is not in the cache (offline mode)")
            self.http.fetch(f"{ZENODO}/api/records/{int(record)}", index)
        meta = json.loads(index.read_text(encoding="utf-8"))
        files = {f["key"]: f["links"]["self"] for f in meta.get("files", [])}
        wanted = list(names) if names is not None else list(files)
        missing = [n for n in wanted if n not in files]
        if missing:
            raise DownloadError(f"Zenodo record {record} has no file(s) {missing}; it has {sorted(files)}")
        return {n: self.fetch(files[n], subdir, n) for n in wanted}

    def attitude(self, date, ac="COD", campaign="OPS", solution="FIN") -> Path:
        """Satellite attitude quaternions (ORBEX) of a product line."""
        return self.product("att", date, ac, campaign, solution)

    def reference_frame(self, name: str = "IGS20") -> Path:
        """Reference frame station coordinates and velocities (``.ssc`` SINEX)."""
        hit = self._first_existing([f"{IGS_FILES}/station/coord/{name}/{name}.ssc"], "frame")
        if hit is None:
            raise DownloadError(f"reference frame file {name}.ssc not found")
        return hit

    def iers_finals(self) -> Path:
        """IERS ``finals.all`` Earth orientation series (IAU 2000)."""
        return self.fetch(f"{IERS}/finals.all.iau2000.txt", "eop")

    def leap_seconds(self) -> Path:
        """IERS leap second list."""
        return self.fetch("https://hpiers.obspm.fr/iers/bul/bulc/Leap_Second.dat", "eop")

    def ocean_loading(self) -> Path:
        """BLQ file with the ocean tide loading coefficients (FES2014b, from the
        Onsala loading service) of the about 1300 stations that CODE processes."""
        return self.fetch(f"{AIUB}/BSWUSER54/REF/FES2014b.BLQ", "models", "FES2014b.BLQ")

    def geoid(self, model: str = "egm2008-5") -> Path:
        """Grid of a global geoid model (files of GeographicLib):
        ``egm2008-5``, ``egm2008-2_5``, ``egm2008-1``, ``egm96-5``, ``egm96-15``,
        ``egm84-15``, ``egm84-30``.  The number is the spacing in minutes; 5' of
        EGM2008 is a download of 10 MB, 1' one of 170 MB."""
        import tarfile

        name = str(model).strip().lower()
        name = {"egm2008": "egm2008-5", "egm96": "egm96-5", "egm84": "egm84-15"}.get(name, name)
        if name not in ("egm2008-5", "egm2008-2_5", "egm2008-1", "egm96-5", "egm96-15", "egm84-15", "egm84-30"):
            raise ValueError(f"unknown geoid model {model!r}: egm2008, egm2008-2_5, egm2008-1, egm96, egm84 or the name of a file")
        dest = self.cache_dir / "geoid" / f"{name}.pgm"
        if dest.exists() and dest.stat().st_size > 0:
            return dest
        archive = self.fetch(f"{GEOIDS}/{name}.tar.bz2", "geoid")
        part = dest.with_suffix(".part")
        with tarfile.open(archive, "r:bz2") as tar, tar.extractfile(f"geoids/{name}.pgm") as src, open(part, "wb") as out:
            while chunk := src.read(1 << 20):
                out.write(chunk)
        part.replace(dest)
        archive.unlink()
        return dest

    def gpt_grid(self, resolution: int = 5, model: str = "gpt2w") -> Path:
        """Grid file of the empirical troposphere model GPT2w (default) or
        GPT3 (TU Wien), with a resolution of 5 or 1 degrees.  The 1° GPT3
        grid is 29 MB, the 5° one 1 MB."""
        if resolution not in (1, 5):
            raise ValueError("resolution must be 1 or 5")
        model = model.lower()
        if model == "gpt2w":
            return self.fetch(f"{VMF}/codes/gpt2_{resolution}w.grd", "models")
        if model == "gpt3":
            return self.fetch(f"{VMF}/codes/gpt3_{resolution}.grd", "models")
        raise ValueError("model must be 'gpt2w' or 'gpt3'")

    # ------------------------------------------------------------------
    # VMF3 (TU Wien VMF Data Server)
    # ------------------------------------------------------------------
    @staticmethod
    def _vmf3_check(resolution: int, product: str, version: str) -> Tuple[str, str]:
        product, version = product.upper(), version.upper()
        if resolution not in (1, 5):
            raise ValueError("VMF3 grids have a resolution of 1 or 5 degrees")
        if product not in ("VMF3", "V3GR", "GRAD"):
            raise ValueError("product must be 'VMF3', 'V3GR' (VMF3 + gradients) or 'GRAD'")
        if version not in ("OP", "EI", "FC"):
            raise ValueError("version must be 'OP' (operational), 'EI' (ERA-Interim) or 'FC' (forecast)")
        return product, version

    def vmf3_grid(self, epoch, resolution: int = 1, product: str = "V3GR", version: str = "OP") -> Path:
        """One six-hourly VMF3 grid file (epoch 00, 06, 12 or 18 UT).

        ``product``: ``"V3GR"`` (VMF3 + GRAD gradients, default), ``"VMF3"``
        or ``"GRAD"``; ``version``: ``"OP"`` (operational ECMWF analysis,
        available about 18 UT of the following day), ``"EI"`` (ERA-Interim,
        delayed) or ``"FC"`` (forecast; recent files need a password from
        TU Wien and cannot be fetched here).
        """
        product, version = self._vmf3_check(resolution, product, version)
        t = gtime.to_datetime64(epoch)
        hour = int((t - t.astype("datetime64[D]")) / np.timedelta64(1, "h"))
        if hour % 6 or (t - t.astype("datetime64[h]")) != np.timedelta64(0, "ns"):
            raise ValueError("VMF3 grid epochs are 00, 06, 12 and 18 UT")
        day = str(t.astype("datetime64[D]")).replace("-", "")
        name = f"{product}_{day}.H{hour:02d}"
        url = f"{VMF}/trop_products/GRID/{resolution}x{resolution}/{product}/{product}_{version}/{day[:4]}/{name}"
        return self.fetch(url, f"vmf3/grid{resolution}x{resolution}_{product}_{version}")

    def vmf3_grids(self, start, end=None, resolution: int = 1, product: str = "V3GR", version: str = "OP") -> List[Path]:
        """All six-hourly grid files needed to interpolate between ``start``
        and ``end`` (default: the end of the day of ``start``), i.e. from the
        epoch at or before ``start`` to the epoch at or after ``end``."""
        t0 = gtime.to_datetime64(start)
        t1 = gtime.to_datetime64(end) if end is not None else t0.astype("datetime64[D]") + np.timedelta64(1, "D")
        six = np.timedelta64(6, "h")
        e = t0.astype("datetime64[h]")
        e = e - np.timedelta64(int(e.astype("int64") % 6), "h")
        out = []
        while True:
            out.append(self.vmf3_grid(e, resolution, product, version))
            if e >= t1:
                break
            e = e + six
        return out

    def vmf3_sites(self, date, product: str = "V3GR", version: str = "OP") -> Path:
        """Daily site-wise VMF3 file of the GNSS stations
        (``YYYYDDD.v3gr_g`` or ``YYYYDDD.vmf3_g``)."""
        product, version = self._vmf3_check(1, product, version)
        if product == "GRAD":
            raise ValueError("site-wise gradients come with product 'V3GR'")
        year, doy, _, _ = _date_parts(date)
        name = f"{year}{doy:03d}.{product.lower()}_g"
        url = f"{VMF}/trop_products/GNSS/{product}/{product}_{version}/daily/{year}/{name}"
        return self.fetch(url, f"vmf3/sites_{product}_{version}")

    def vmf3_orography(self, resolution: int = 1) -> Path:
        """Ellipsoidal heights of the VMF3 grid points (``orography_ell_1x1``
        or ``orography_ell_5x5``)."""
        if resolution not in (1, 5):
            raise ValueError("resolution must be 1 or 5")
        return self.fetch(f"{VMF}/station_coord_files/orography_ell_{resolution}x{resolution}", "vmf3")

    def vmf3_stations(self) -> Path:
        """Coordinates of the GNSS stations of the site-wise VMF3 files
        (``gnss.ell``)."""
        return self.fetch(f"{VMF}/station_coord_files/gnss.ell", "vmf3")

    def ppp_products(
        self, date, ac: str = "COD", campaign: str = "OPS", solution: str = "FIN",
        ambiguity_resolution: bool = False,
    ) -> Dict[str, object]:
        """Everything the PPP engine needs for one day.

        Returns a dictionary with the keys ``sp3`` (list of paths), ``clk``,
        ``erp``, ``bias`` and ``antex``; entries that are not available are
        ``None`` (only the orbit is mandatory).  A server that does not answer
        is an error, because the entry may be available.  For ambiguity resolution
        the satellite attitude (``attitude``) and the ANTEX version in use
        at the time (``satellite_antex``) are fetched as well.
        """
        out: Dict[str, object] = {"sp3": self.sp3(date, ac, campaign, solution, neighbours=True)}
        for key, fn in (("clk", self.clk), ("erp", self.erp), ("bias", self.bias)):
            try:
                out[key] = fn(date, ac, campaign, solution)
            except ServerUnavailable:
                raise
            except DownloadError:
                out[key] = None
        try:
            out["antex"] = self.antex(date)
        except ServerUnavailable:
            raise
        except DownloadError:
            out["antex"] = None
        if ambiguity_resolution:
            for key, fn in (
                ("attitude", lambda: self.attitude(date, ac, campaign, solution)),
                ("satellite_antex", lambda: self.antex(date, archived=True)),
            ):
                try:
                    out[key] = fn()
                except ServerUnavailable:
                    raise
                except DownloadError:
                    out[key] = None
            if out.get("satellite_antex") == out.get("antex"):
                out["satellite_antex"] = None
        return out
