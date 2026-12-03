"""Port of ``+Inputs/Input.m``: input file parsing and typed properties.

MATLAB declares input properties with a class, size and default value, e.g.::

    NNODES  double {mustBeScalarOrEmpty,mustBeInteger,mustBePositive} = 100

Each Python subclass declares an ordered list of :class:`Prop` specs that
mirrors the MATLAB property block (same order, same defaults).  Values are
converted the way MATLAB property validation would convert them.

Array conventions: MATLAB row vectors ``(1,:)`` are stored as 1-D numpy
arrays, column vectors ``(:,1)`` as 1-D arrays too (they are only used as
coefficient lists), matrices ``(:,:)`` as 2-D arrays and scalars ``(1,1)`` as
Python floats/ints.
"""

from __future__ import annotations

import copy as _copy
import json
import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from ..mlab import MatlabFunction


@dataclass
class Prop:
    name: str
    kind: str                 # 'string' | 'double' | 'logical' | 'uint8' | 'func' | enum class
    default: Any = None       # None means "no default" (required)
    size: str = "(1,1)"      # '(1,1)', '(1,:)', '(:,1)', '(:,:)', '(1,2)', 'scalarOrEmpty', ...
    desc: str = ""
    enum: Any = None          # enum class when kind == 'enum'
    has_default: bool = True

    @property
    def required(self) -> bool:
        # MATLAB: propIsRequired = ~HasDefault || isempty(DefaultValue)
        if not self.has_default:
            return True
        d = self.default
        if d is None:
            return True
        if isinstance(d, str) and d == "":
            return True
        if isinstance(d, np.ndarray) and d.size == 0:
            return True
        if isinstance(d, (list, tuple)) and len(d) == 0:
            return True
        return False


def _textscan_floats(s: str):
    """Emulate MATLAB ``textscan(s,'%f')``: leading whitespace-separated floats."""
    vals = []
    tokens = s.split()
    num_re = re.compile(r"^[+-]?((\d+\.?\d*)|(\.\d+))([eEdD][+-]?\d+)?$")
    special = {"nan": np.nan, "+nan": np.nan, "-nan": np.nan, "inf": np.inf, "+inf": np.inf, "-inf": -np.inf}
    for tok in tokens:
        t = tok
        if num_re.match(t):
            vals.append(float(t.replace("d", "e").replace("D", "e")))
            continue
        if t.lower() in special:
            vals.append(special[t.lower()])
            continue
        # A token beginning with a number followed by junk: MATLAB reads the
        # numeric prefix and then stops.
        m = re.match(r"^[+-]?((\d+\.?\d*)|(\.\d+))([eE][+-]?\d+)?", t)
        if m and m.group(0) not in ("+", "-"):
            vals.append(float(m.group(0)))
        break
    return vals


_ENTRY_RE = re.compile(
    r"(?P<P1>(end|END))"
    r"|(?P<P2>(#|//|%)).*"
    r"|(?P<P3>[\w]+)?\s*!\s*(?P<DESC>.*?)>\s*\"*(?P<VALUE>[@><=&|()/*\[\],\w\s+\-.]*)?\"*",
    re.IGNORECASE | re.ASCII,
)


def read_input_file(filePath) -> list[dict]:
    """Port of ``Input.readInputFile``. Returns a list of entry dicts.

    For ``.inp`` files each entry contains only the parameters listed in that
    entry; missing parameters are represented by absence (MATLAB fills them
    with ``[]``; :func:`entry_get` reproduces that behaviour).
    """
    p = Path(filePath)
    if not p.is_file():
        raise FileNotFoundError(f"OpenSTREAM:INPUT:openFileError Reading file at {filePath} resulted in an error.")
    text = p.read_text(encoding="utf-8", errors="replace")
    ext = p.suffix.lower()
    if ext == ".json":
        data = json.loads(text)
        if isinstance(data, dict):
            data = [data]
        out = []
        for d in data:
            e = {}
            for k, v in d.items():
                if isinstance(v, list) and all(isinstance(x, (int, float)) for x in v):
                    e[k] = np.asarray(v, dtype=float)
                elif isinstance(v, (int, float)) and not isinstance(v, bool):
                    e[k] = np.asarray([float(v)])
                else:
                    e[k] = v
            out.append(e)
        return out
    if ext != ".inp":
        raise ValueError(f"OpenSTREAM:INPUT:fileTypeError Input file with extension {ext} is not supported.")

    lines = text.splitlines()
    entries: list[dict] = [{}]
    fields_in_entry: list[str] = []
    for lineIdx, line in enumerate(lines, start=1):
        m = _ENTRY_RE.search(line)
        if not m:
            continue
        if m.group("P1") is not None:
            param = m.group("P1")
            value = ""
        elif m.group("P2") is not None:
            param = m.group("P2")
            value = ""
        else:
            param = m.group("P3") or ""
            value = m.group("VALUE") or ""
        if param == "END":
            entries.append({})
            fields_in_entry = []
            continue
        if param in ("COMMENT", "#", "//", "%"):
            continue
        if param == "":
            # MATLAB would create an invalid field name and error; skip.
            continue
        if fields_in_entry and param in fields_in_entry:
            raise ValueError(
                f"OpenSTREAM:INPUT:duplicateEntryError A duplicate of parameter {param} was detected "
                f"on line {lineIdx} in file {p.name}")
        fields_in_entry.append(param)
        if len(value) == 0:
            save = ""
        else:
            nums = _textscan_floats(value)
            save = value if len(nums) == 0 else np.asarray(nums, dtype=float)
        entries[-1][param] = save
    # MATLAB struct array has length = number of entries that received fields
    # (index inputStructEntriesCount+1 is created only when a field is set)
    while entries and len(entries[-1]) == 0:
        entries.pop()
    return entries


def _is_empty_value(v) -> bool:
    if v is None:
        return True
    if isinstance(v, str):
        return len(v) == 0
    if isinstance(v, np.ndarray):
        return v.size == 0
    return False


def convert_value(prop: Prop, v):
    """Convert a raw input value to the type/size of ``prop`` (MATLAB validation)."""
    kind = prop.kind
    if kind == "string":
        if isinstance(v, np.ndarray):
            vv = v.ravel()
            if vv.size == 1:
                x = vv[0]
                return str(int(x)) if float(x).is_integer() else repr(float(x))
            return " ".join(str(x) for x in vv)
        return str(v)
    if kind == "func":
        if isinstance(v, MatlabFunction):
            return v
        return MatlabFunction(str(v))
    if kind == "enum":
        if isinstance(v, np.ndarray):
            raise ValueError(f"Invalid value for {prop.name}")
        return prop.enum.parse(v)
    if kind == "logical":
        if isinstance(v, (bool, np.bool_)):
            return bool(v)
        if isinstance(v, str):
            s = v.strip().lower()
            if s == "true":
                return True
            if s == "false":
                return False
            raise ValueError(f"String {v} given for logical property {prop.name}. Aborting.")
        a = np.asarray(v, dtype=float).ravel()
        return bool(a[0] != 0)
    # numeric kinds
    if isinstance(v, str):
        raise ValueError(f"Invalid numeric value {v!r} for {prop.name}")
    a = np.asarray(v, dtype=float)
    if kind == "uint8":
        x = float(a.ravel()[0])
        return int(min(255, max(0, np.round(x))))
    size = prop.size
    if size == "(1,1)":
        if a.size != 1:
            raise ValueError(f"Value must be scalar for {prop.name}")
        return float(a.ravel()[0])
    if size == "scalarOrEmpty":
        if a.size == 0:
            return np.zeros(0)
        if a.size != 1:
            raise ValueError(f"Value must be scalar or empty for {prop.name}")
        return float(a.ravel()[0])
    if size in ("(1,:)", "(:,1)"):
        return a.ravel().astype(float)
    m = re.match(r"\((\d+),(\d+)\)", size)
    if m:
        r, c = int(m.group(1)), int(m.group(2))
        flat = a.ravel()
        if flat.size != r * c:
            raise ValueError(f"Value for {prop.name} must have {r*c} elements")
        if r == 1 or c == 1:
            return flat.astype(float)
        return flat.reshape((r, c), order="F")
    if size == "(:,:)":
        if a.ndim < 2:
            return a.reshape(-1, 1)
        return a
    return a


def default_value(prop: Prop):
    d = prop.default
    if isinstance(d, np.ndarray):
        return d.copy()
    if isinstance(d, list):
        return np.asarray(d, dtype=float)
    return d


def default_string(v) -> str:
    """Formatting used by ``defaultValueUsedReport``."""
    if isinstance(v, str):
        return v
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, MatlabFunction):
        return v.text + " "
    if hasattr(v, "value") and isinstance(getattr(v, "value"), str):
        return v.value
    a = np.asarray(v, dtype=float).ravel(order="F")
    s = "".join(f"{x:f} " for x in a)
    if a.size != 1:
        s = f"[{s}]"
    return s


class Input:
    """Base class for input objects (port of ``Inputs.Input``)."""

    PROPS: list[Prop] = []
    SOLVERDEPENDENTPROPS: dict | None = None
    KEY = "ID"

    def __init__(self, inputFilePath="", key="", val=""):
        self.extra = None
        self.warnings: list[dict] = []
        # Initialise defaults
        for p in self.PROPS:
            object.__setattr__(self, p.name, default_value(p) if p.has_default else None)
        self._inputStruct = None
        if inputFilePath is None or len(str(inputFilePath)) == 0:
            return
        entries = read_input_file(inputFilePath)
        self._allFieldnames = []
        for e in entries:
            for k in e:
                if k not in self._allFieldnames:
                    self._allFieldnames.append(k)
        if len(str(key)) > 1:
            found = None
            for e in entries:
                v = e.get(key, None)
                if isinstance(val, (int, float)) and not isinstance(val, bool):
                    if isinstance(v, np.ndarray) and v.size and float(v.ravel()[0]) == val:
                        found = e
                        break
                else:
                    sv = v if isinstance(v, str) else (None if v is None else
                                                       (str(int(v.ravel()[0])) if isinstance(v, np.ndarray) and v.size == 1 and float(v.ravel()[0]).is_integer() else None))
                    if sv is not None and sv == str(val):
                        found = e
                        break
            if found is None:
                raise KeyError(f"OpenSTREAM:INPUT:entryNotFoundError Entry with key {key}={val} was not found")
            self._inputStruct = [found]
        else:
            self._inputStruct = entries

    # --- MATLAB-like helpers --------------------------------------------
    def _entry_fields(self):
        """Fieldnames of the (MATLAB) struct: union of all entries' fields."""
        return list(self._allFieldnames)

    def _entry_value(self, name, i=0):
        e = self._inputStruct[i] if self._inputStruct else {}
        return e.get(name, np.zeros(0))

    def listInputProperties(self, exclude=()):
        ex = {e.upper() for e in exclude}
        return [p for p in self.PROPS if p.name.upper() not in ex]

    def validateInputEntry(self, prop: Prop, id=""):
        objClassName = "INPUTS_" + type(self).__name__.upper()
        isSpecified = False
        defaultUsed = False
        defaultValue = None
        fields = self._entry_fields()
        if prop.name in fields:
            isSpecified = True
            v = self._entry_value(prop.name)
            empty = _is_empty_value(v)
            if prop.required and empty:
                raise ValueError(
                    f"OpenSTREAM:{objClassName}:missingRequiredValueError Required entry with key {prop.name} for {id} is empty")
            elif (not prop.required) and empty:
                defaultUsed = True
                defaultValue = default_value(prop)
            if prop.kind == "logical" and isinstance(v, str) and not empty:
                s = v.lower()
                if s not in ("true", "false"):
                    raise ValueError(
                        f"OpenSTREAM:{objClassName}:invalidLogicalValueUsedWarning String {v} given for logical property {prop.name}. Aborting.")
        else:
            if prop.required:
                raise ValueError(
                    f"OpenSTREAM:{objClassName}:missingRequiredValueError Required entry with key {prop.name} for {id} is missing")
            defaultUsed = True
            defaultValue = default_value(prop)
        return isSpecified, defaultUsed, defaultValue

    def _parse_entries(self, id="", exclude=(), warn_prefix="OpenSTREAM", warn_name=None):
        """Common body of the Model/Options/Geometry/Obstruction constructors."""
        defaultNames = []
        defaultVals = []
        remaining = list(self._entry_fields())
        for prop in self.listInputProperties(exclude=exclude):
            isSpecified, useDefault, defaultValue = self.validateInputEntry(prop, id=id)
            if not useDefault:
                raw = self._entry_value(prop.name)
                if prop.kind == "func":
                    if isinstance(raw, str):
                        validateFunctionHandleInput(raw)
                    val = convert_value(prop, raw)
                elif isinstance(raw, str) and prop.kind != "func":
                    val = convert_value(prop, raw.upper() if prop.kind != "logical" else raw)
                else:
                    val = convert_value(prop, raw)
                object.__setattr__(self, prop.name, val)
            else:
                defaultNames.append(prop.name)
                defaultVals.append(defaultValue)
            if isSpecified and prop.name in remaining:
                remaining.remove(prop.name)
        return defaultNames, defaultVals, remaining

    def _finish(self, defaultNames, defaultVals, remaining, warnID):
        if defaultNames:
            self.warnings.append({"warnID": warnID,
                                  "msg": self.defaultValueUsedReport(defaultNames, defaultVals)})
        if remaining:
            warnings.warn(f"{type(self).__name__.upper()}: These entries were not used: \n\t {' '.join(remaining)} ")
            self.extra = {k: self._entry_value(k) for k in remaining}
        self._inputStruct = None

    def setProperty(self, propName, value):
        object.__setattr__(self, propName, value)
        return self

    def defaultValueUsedReport(self, propNames, propValues):
        rep = [f"Default values were used for the following variables in INPUTS.{type(self).__name__.upper()}:"]
        width = max(len(n) for n in propNames) + 2
        for n, v in zip(propNames, propValues):
            rep.append(f"{n:<{width}}: {default_string(v)} ")
        return "\n".join(rep)

    def applySolverDependentProperties(self, solverName: str):
        out = self.copy()
        solverName = solverName.upper()
        deps = getattr(out, "SOLVERDEPENDENTPROPS", None)
        if not deps:
            return out
        # NOTE: MATLAB loops `for i = length(depPropNames)`, i.e. only the
        # last dependent property is processed.  Reproduced on purpose.
        names = list(deps.keys())
        depName = names[-1]
        dep = deps[depName]
        if getattr(out, depName) == dep["DEP_FLAG"]:
            if solverName in dep:
                object.__setattr__(out, depName, dep[solverName])
            elif "DEFAULT" in dep:
                object.__setattr__(out, depName, dep["DEFAULT"])
        return out

    def copy(self):
        return _copy.deepcopy(self)

    def __deepcopy__(self, memo):
        cls = type(self)
        new = cls.__new__(cls)
        memo[id(self)] = new
        for k, v in self.__dict__.items():
            if k == "geometryObj":
                object.__setattr__(new, k, v)  # shared handle in MATLAB copy()
            else:
                object.__setattr__(new, k, _copy.deepcopy(v, memo))
        return new

    def to_dict(self):
        return {p.name: getattr(self, p.name) for p in self.PROPS}

    def __repr__(self):
        items = ", ".join(f"{p.name}={getattr(self, p.name)!r}" for p in self.PROPS[:4])
        return f"{type(self).__name__}({items}, ...)"

    # --- writing ------------------------------------------------------------
    @classmethod
    def writeInputFile(cls, filePathName, fidMode, *args):
        if len(args) % 2 == 1:
            raise ValueError("An even number of inputs after filePath is required.")
        desc = {p.name: p.desc for p in cls.PROPS}
        mode = {"w+": "w", "a+": "a", "w": "w", "a": "a"}.get(fidMode, fidMode)
        with open(filePathName, mode, encoding="utf-8") as f:
            for i in range(0, len(args), 2):
                name = str(args[i]).upper()
                v = args[i + 1]
                if isinstance(v, (bool, np.bool_)):
                    sval = "true" if v else "false"
                elif isinstance(v, MatlabFunction):
                    sval = v.text
                elif isinstance(v, (int, float, np.ndarray, list, tuple)) and not isinstance(v, str):
                    a = np.asarray(v, dtype=float).ravel(order="F")
                    sval = "  ".join(f"{x:.11f}" for x in a)
                elif isinstance(v, str) and v.strip().startswith("@"):
                    sval = v
                else:
                    sval = str(v).upper()
                f.write(f"{name:<11s}! {desc.get(name, ''):<63s}> {sval}\n")
            f.write("END\n\n")


def validateFunctionHandleInput(handleString: str):
    restricted = ["eval", "feval", "system", "fopen", "delete", "!", "load", "save", "assignin", "clear",
                  "global", "import", "java", r"py\.", "web", "dir", "cd", "run", "builtin", "uigetfile",
                  "input", "persistent", "classdef", r"meta\."]
    for kw in restricted:
        if re.search(kw, handleString, re.IGNORECASE):
            raise ValueError(f"Unsafe content detected: '{kw}' in function handle: {handleString}")


def convert2JSON(inputFilePath) -> str:
    entries = read_input_file(inputFilePath)

    def enc(v):
        if isinstance(v, np.ndarray):
            return v.tolist() if v.size != 1 else float(v.ravel()[0])
        return v
    return json.dumps([{k: enc(v) for k, v in e.items()} for e in entries], indent=2)
