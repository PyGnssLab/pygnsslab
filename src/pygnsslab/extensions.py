"""Extension points: connect own models, formats, data sources and methods.

Wherever pygnsslab accepts the *name* of a model or a method it also accepts an
own object or function with the same interface.  Registered under a name it
can be used like a built-in one, in settings, functions and on the command line::

    from pygnsslab import extensions

    @extensions.geoids.register("mygeoid", description="geoid of my country")
    def mygeoid(downloader):
        return read_geoid("/data/mygeoid.gtx")

    load_geoid("mygeoid")                       # pygnsslab ppp ... --geoid mygeoid

Every kind of extension has one :class:`Registry` in this module; its
``interface`` says what is expected.  ``docs/extending.md`` has an example for
each of them, and ``pygnsslab extensions`` lists what is available.

Plugins: a Python file, or an installed module, that registers its extensions
when it is imported.  They are loaded

* with :func:`load`, or ``--plugin FILE`` on the command line,
* from the environment variable ``PYGNSSLAB_PLUGINS`` (files or modules,
  separated like the entries of ``PATH``),
* from installed packages that declare an entry point in the group
  ``pygnsslab.plugins``.

A plugin is a program: load only those you trust.
"""

from __future__ import annotations

import importlib
import importlib.util
import os
import sys
from pathlib import Path
from typing import Callable, Dict, Iterator, List, Optional, Tuple

ENVIRONMENT = "PYGNSSLAB_PLUGINS"
ENTRY_POINTS = "pygnsslab.plugins"


class Registry:
    """Named implementations of one interface.

    Parameters
    ----------
    title : what the entries are, for messages
    interface : what an entry must be, for :func:`describe`
    methods : names an object needs if it is given instead of a name; empty:
        it must be callable
    builtin : name -> (``"module:attribute"`` below ``pygnsslab``, description);
        imported when used.  ``"module:function:argument"`` stands for
        ``function(argument)``
    """

    def __init__(self, title: str, interface: str, methods: Tuple[str, ...] = (), builtin: Optional[Dict[str, Tuple[str, str]]] = None):
        self.title, self.interface, self.methods = title, interface, tuple(methods)
        self._items: Dict[str, object] = {}
        self._text: Dict[str, str] = {}
        self._builtin = dict(builtin or {})

    # ---- registration -----------------------------------------------------
    def register(self, name: str, item=None, *, description: str = "", replace: bool = False):
        """Add an implementation; usable as a decorator.  ``replace=True``
        is needed to take the place of an existing one."""
        key = self._key(name)

        def add(value):
            if not replace and (key in self._items or key in self._builtin):
                raise ValueError(f"{self.title} {name!r} exists already (replace=True takes its place)")
            self._items[key] = value
            doc = (getattr(value, "__doc__", None) or "").strip().split("\n")[0]
            self._text[key] = description or doc
            return value

        return add if item is None else add(item)

    def unregister(self, name: str) -> None:
        """Remove an own implementation; a built-in one of this name is back."""
        self._items.pop(self._key(name), None)
        self._text.pop(self._key(name), None)

    # ---- use --------------------------------------------------------------
    @staticmethod
    def _key(name: str) -> str:
        return str(name).strip().lower()

    def __contains__(self, name) -> bool:
        return isinstance(name, str) and (self._key(name) in self._items or self._key(name) in self._builtin)

    def names(self) -> List[str]:
        """All names, built-in ones first."""
        return list(self._builtin) + [k for k in self._items if k not in self._builtin]

    def own(self) -> Iterator[Tuple[str, object]]:
        """The registered implementations that are not built in."""
        return iter(list(self._items.items()))

    def description(self, name: str) -> str:
        key = self._key(name)
        return self._text[key] if key in self._items else self._builtin[key][1]

    def get(self, name: str):
        """The implementation registered under ``name``."""
        key = self._key(name)
        if key not in self._items and key not in self._builtin:
            load_installed()                        # it may come from a plugin that is not loaded yet
        if key in self._items:
            return self._items[key]
        if key in self._builtin:
            module, attribute, *argument = self._builtin[key][0].split(":")
            value = getattr(importlib.import_module(f"pygnsslab.{module}"), attribute)
            return value(*argument) if argument else value
        raise ValueError(f"unknown {self.title} {name!r}; available: {', '.join(self.names())}")

    def resolve(self, value):
        """``value`` itself if it is an object or a function with the right
        interface, the registered implementation if it is a name."""
        if isinstance(value, str):
            return self.get(value)
        missing = [m for m in self.methods if not hasattr(value, m)]
        if missing or (not self.methods and not callable(value)):
            need = f"has no {', '.join(missing)}" if missing else "cannot be called"
            raise TypeError(f"{type(value).__name__} object is not a {self.title}: it {need} ({self.interface})")
        return value

    def __repr__(self) -> str:
        return f"<Registry of {self.title}s: {', '.join(self.names())}>"


# ---------------------------------------------------------------------------
# the extension points
# ---------------------------------------------------------------------------
geoids = Registry(
    "geoid model", "function (downloader) -> object with height(lat, lon) [deg] -> geoid height [m]", (),
    {n: (f"geoid:_global_model:{n}", t) for n, t in (
        ("egm2008", "EGM2008, 5' grid"), ("egm96", "EGM96, 5' grid"), ("egm84", "EGM84, 15' grid"))},
)
geoid_formats = Registry("geoid file format", "Format whose read(path) returns an object with height(lat, lon)", ("detect", "read"))
projections = Registry(
    "map projection", "function (lat, lon) of the position [deg] or None -> object with forward(lat, lon) and inverse(easting, northing), "
    "optionally factors(lat, lon) and name", (),
    {"utm": ("projection:_zone_utm", "UTM zone of the position"), "tm": ("projection:_zone_tm", "3-degree zone of the position")},
)
frames = Registry(
    "reference frame", "object with to_itrf2020(xyz, year, velocity) and from_itrf2020(xyz, year, velocity) -> (xyz, velocity) "
    "[m, m/yr], e.g. frames.Similarity", ("to_itrf2020", "from_itrf2020"),
)
velocity_fields = Registry("velocity field", "function (xyz in ITRF2020 [m]) -> velocity in ITRF2020 [m/yr]")
troposphere = Registry(
    "troposphere model", "function (date, downloader, start, end, **options) -> object with delay(t, lat, lon, height, elevation, azimuth) "
    "-> TroposphereDelay (angles in radians)", (),
    {n: (f"pipeline:_troposphere_factory:{n}", t) for n, t in (
        ("vmf3", "VMF3 grid and GRAD gradients of the day"), ("vmf3-site", "site-wise VMF3 of listed stations, grid for others"),
        ("gpt3", "empirical GPT3 with VMF3 mapping and gradients"), ("gpt2w", "empirical GPT2w with VMF1 mapping"),
        ("niell", "standard atmosphere with Niell mapping"))},
)
ionosphere = Registry(
    "ionosphere model", "object with delay(t, lat, lon, azimuth, elevation, frequency) -> slant delay of the code [m] (angles in radians)",
    ("delay",),
)
code_weights = Registry(
    "code weighting", "class (n_sats, n_bands) with set_signals, restart and scale, see positioning.weighting.CodeWeights", (),
    {n: (f"positioning.weighting:_builtin_weights:{n}", t) for n, t in (
        ("elevation", "elevation only"), ("signal", "also the usual quality of each signal"),
        ("snr", "signal strength instead of the elevation"), ("adaptive", "also the code errors seen so far"))},
)
elevation_weights = Registry(
    "elevation weighting", "function (elevation [rad]) -> factor of the standard deviation", (),
    {"sine": ("positioning.weighting:elevation_scale", "sqrt(1 + 1 / sin(el)^2)")},
)
slip_detectors = Registry(
    "cycle slip detector", "function (epochs, code, phase, lli, freq, config) -> (slip, usable), see preprocess.cycle_slip.detect_cycle_slips", (),
    {"geometry-free": ("preprocess.cycle_slip:geometry_free_detector", "geometry-free and Melbourne-Wuebbena combination"),
     "ionosphere-free": ("preprocess.phase_levels:ionosphere_free_detector",
                         "ionosphere-free phase with known orbits and clocks, PPP only; for a disturbed ionosphere")},
)
integer_search = Registry(
    "integer search", "function (float values, covariance, n_candidates) -> (integer vectors, squared norms), best first", (),
    {"lambda": ("positioning.lambda_ar:lambda_search", "integer least squares with decorrelation (LAMBDA)")},
)
ratio_thresholds = Registry(
    "ratio threshold", "function (number of ambiguities, success rate) -> smallest accepted ratio of the second best to the best norm", (),
    {"ffrt": ("positioning.lambda_ar:fixed_failure_ratio", "fixed failure rate of 0.001")},
)
network_methods = Registry(
    "network RTK method", "function (NetworkCorrections, rover position) -> phase corrections [m] (n_epochs, n_sats, 2), NaN where there is none", (),
    {"vrs": ("positioning.network:_method_vrs", "virtual reference station"), "fkp": ("positioning.network:_method_fkp", "area correction parameters"),
     "mac": ("positioning.network:_method_mac", "master-auxiliary concept")},
)
noise_models = Registry(
    "noise model of time series", "function (decimal years) -> covariance matrix with a mean variance of 1", (),
    {"flicker": ("timeseries:_flicker", "flicker noise that began long ago")},
)
displacements = Registry("station displacement", "function (t, xyz) -> displacement of the station, Earth-fixed [m]")
corrections = Registry(
    "correction of the observations", "function (t, satellites, azimuth, elevation, frequency, kind) -> metres to be added to the model; "
    "kind is 'code' or 'phase' (angles in radians)",
)
formats = Registry("file format", "Format with content, detect and read", ("detect", "read"))
writers = Registry(
    "output format", "function (solution, path, **options), registered under the extension of the file, e.g. '.kml'", (),
    {".kml": ("io.geo:write_kml", "Google Earth"), ".gpx": ("io.geo:write_gpx", "GPS programs"), ".geojson": ("io.geo:write_geojson", "QGIS, web maps"),
     ".snx": ("io.sinex:write_sinex", "coordinates of static solutions with covariances (SINEX)")},
)
archives = Registry(
    "data archive", "Archive with the directories of observations, navigation files and products", (),
    {"bkg": ("download.manager:_ARCHIVE_BKG", "BKG GNSS Data Center"), "cddis": ("download.manager:_ARCHIVE_CDDIS", "NASA CDDIS (Earthdata login)"),
     "code": ("download.manager:_ARCHIVE_CODE", "CODE, University of Bern (products)")},
)
engines = Registry(
    "positioning engine", "function (station, date, **options) -> PositionSolution", (),
    {"spp": ("pipeline:spp_auto", "single point positioning"), "ppp": ("pipeline:ppp_auto", "precise point positioning"),
     "ppp-uc": ("pipeline:ppp_uc_auto", "uncombined precise point positioning")},
)
commands = Registry("command", "object with add_arguments(parser) and run(args) -> exit code", ("add_arguments", "run"))

#: name -> registry
REGISTRIES: Dict[str, Registry] = {
    k: v for k, v in dict(globals()).items() if isinstance(v, Registry)
}


class Format:
    """A file format.

    Parameters
    ----------
    detect : function (first 4096 bytes, path) -> bool
    read : function (path, ...) -> object; gets all files if several are given
    content : what the file contains, one of :data:`CONTENTS`; decides where
        the format is accepted.  Not needed for geoid files
    """

    def __init__(self, detect: Callable, read: Callable, content: str = ""):
        if content and content not in CONTENTS:
            raise ValueError(f"unknown content {content!r}; one of {', '.join(CONTENTS)}")
        self.detect, self.read, self.content = detect, read, content


#: content of a file -> what its reader returns
CONTENTS: Dict[str, str] = {
    "observations": "ObsData",
    "navigation": "NavData",
    "orbits": "SP3, or an ephemeris: object with has(sat) and state(sats, t, offset)",
    "clocks": "ClockData",
    "antennas": "Antex, or object with receiver(type) and satellite(sat, epoch)",
    "biases": "BiasData",
    "earth rotation": "ERP",
    "attitude": "Orbex, or object with axes(sats, t)",
    "ionosphere maps": "Ionex, or object with vtec(t, lat, lon) and slant_delay(...)",
    "meteorology": "MetData",
    "ocean loading": "dictionary station -> amplitude and phase",
    "coordinates": "SinexSolution",
    "inertial": "ImuData",
}


# ---------------------------------------------------------------------------
# plugins
# ---------------------------------------------------------------------------
_loaded: Dict[str, object] = {}
_installed = False


def load(source) -> object:
    """Load a plugin: a Python file or the name of a module.  Returns the
    module; a plugin that is loaded already is not loaded again."""
    text = str(source)
    path = Path(text).expanduser()
    is_file = path.suffix == ".py" or path.is_file()
    key = str(path.resolve()) if is_file else text
    if key in _loaded:
        return _loaded[key]
    if is_file:
        if not path.is_file():
            raise FileNotFoundError(f"plugin {path} not found")
        name = f"pygnsslab_plugin_{path.stem}_{len(_loaded)}"
        spec = importlib.util.spec_from_file_location(name, path.resolve())
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        try:
            spec.loader.exec_module(module)
        except BaseException:
            sys.modules.pop(name, None)
            raise
    else:
        module = importlib.import_module(text)
    _loaded[key] = module
    # processes started by this one (jobs=...) load it as well
    known = [p for p in os.environ.get(ENVIRONMENT, "").split(os.pathsep) if p]
    if key not in known:
        os.environ[ENVIRONMENT] = os.pathsep.join(known + [key])
    return module


def load_installed() -> None:
    """Load the plugins named in ``PYGNSSLAB_PLUGINS`` and those of installed
    packages (once per process)."""
    global _installed
    if _installed:
        return
    _installed = True
    for source in [p for p in os.environ.get(ENVIRONMENT, "").split(os.pathsep) if p]:
        load(source)
    from importlib.metadata import entry_points

    for point in entry_points(group=ENTRY_POINTS):
        if point.value not in _loaded:
            _loaded[point.value] = point.load()


def apply_settings(config, settings):
    """Change fields of a configuration object by name and return it.

    ``settings`` is a dictionary, or a list of texts ``"name=value"`` as given
    with ``--set`` on the command line.  A dot leads to a configuration inside
    another one: ``{"slip.detector": "mine", "ar.min_fixed": 5}``.  In texts ``true``,
    ``false`` and ``none`` may be written with small or capital letters.
    """
    import ast

    words = {"true": True, "false": False, "none": None}

    if not isinstance(settings, dict):
        pairs = [str(s).partition("=") for s in settings or ()]
        bad = [name for name, sign, _ in pairs if not sign]
        if bad:
            raise ValueError(f"{bad[0]!r}: a setting is written NAME=VALUE")
        settings = {}
        for name, _, text in pairs:
            if text.strip().lower() in words:
                settings[name.strip()] = words[text.strip().lower()]
                continue
            try:
                settings[name.strip()] = ast.literal_eval(text.strip())
            except (ValueError, SyntaxError):
                settings[name.strip()] = text.strip()
    for name, value in settings.items():
        target = config
        *path, last = name.split(".")
        for part in path:
            target = getattr(target, part, None)
        if target is None or not hasattr(target, last):
            known = sorted(k for k in vars(target if target is not None else config) if not k.startswith("_"))
            raise ValueError(f"unknown setting {name!r}; available: {', '.join(known)}")
        setattr(target, last, value)
    return config


def describe(own_only: bool = False) -> str:
    """Text with all extension points and what is available there."""
    lines = []
    for name, registry in REGISTRIES.items():
        mine = {k for k, _ in registry.own()}
        entries = [n for n in registry.names() if n in mine or not own_only]
        if own_only and not entries:
            continue
        lines.append(f"{name}: {registry.interface}")
        for n in entries:
            lines.append(f"  {n:14s} {registry.description(n)}{'   (plugin)' if n in mine else ''}")
    return "\n".join(lines) if lines else "no extensions are registered"
