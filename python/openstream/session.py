"""Port of the ``+Session`` package (Session, Log, LogMode)."""

from __future__ import annotations

import enum
import os
import shutil
import sys
import warnings
from pathlib import Path


class LogMode(enum.IntEnum):
    NONE = 0
    LOGTOFILEONLY = 1
    LOGTOCONSOLEONLY = 2
    BOTH = 3

    @classmethod
    def parse(cls, v):
        if isinstance(v, cls):
            return v
        if isinstance(v, int):
            return cls(v)
        return cls[str(v).strip().upper()]


def _mprintf(fmt, *args):
    """MATLAB fprintf-style formatting (escape sequences + % formats)."""
    s = fmt.encode("utf-8").decode("unicode_escape") if "\\" in fmt else fmt
    if args:
        conv = []
        for a in args:
            try:
                import numpy as np
                if isinstance(a, np.ndarray):
                    a = a.item() if a.size == 1 else a.tolist()
            except Exception:  # pragma: no cover
                pass
            conv.append(a)
        try:
            s = s % tuple(conv)
        except TypeError:
            # %d with float values (MATLAB is permissive)
            s = s.replace("%d", "%g").replace("%3d", "%3g").replace("%u", "%g")
            s = s % tuple(conv)
    return s


class Log:
    def __init__(self, LOGMODE=LogMode.LOGTOCONSOLEONLY, session=None, LOGFID=None, showWarnings=True):
        self.LOGMODE = LogMode.parse(LOGMODE)
        self.diaryIsOn = False
        self.LOGFID = LOGFID
        self.logFileName = ""
        self.showWarnings = showWarnings
        self.session = session
        self.keepLogOpen = False
        if session is None:
            return
        if self.LOGMODE in (LogMode.LOGTOFILEONLY, LogMode.BOTH):
            self.session.makeSessionDirectory()
            self.openLog()
            self.closeLog()

    @property
    def logFilePath(self):
        return os.path.join(self.session.directory, f"{self.logFileName}.log")

    def log(self, fmt, *args):
        if self.LOGMODE == LogMode.NONE:
            return
        text = _mprintf(fmt, *args)
        if self.LOGMODE in (LogMode.BOTH, LogMode.LOGTOFILEONLY) and self.LOGFID is not None:
            self.openLog()
            self.LOGFID.write(text)
            if not self.keepLogOpen:
                self.closeLog()
        if self.LOGMODE in (LogMode.BOTH, LogMode.LOGTOCONSOLEONLY):
            sys.stdout.write(text)
            sys.stdout.flush()

    def warning(self, *args):
        msg = " ".join(str(a) for a in args)
        if self.showWarnings:
            warnings.warn(msg, stacklevel=3)
        elif self.LOGMODE in (LogMode.LOGTOFILEONLY, LogMode.BOTH):
            self.openLog()
            if self.LOGFID is not None:
                self.LOGFID.write("Warning:\n")
                for a in args:
                    self.LOGFID.write(f"{a}\n")
            if not self.keepLogOpen:
                self.closeLog()

    def diaryOn(self):
        self.diaryIsOn = self.LOGMODE in (LogMode.LOGTOFILEONLY, LogMode.BOTH)

    def diaryOff(self):
        self.diaryIsOn = False

    def openLog(self, keepLogOpen=False):
        if self.LOGMODE in (LogMode.LOGTOFILEONLY, LogMode.BOTH) and self.LOGFID is None:
            self.logFileName = self.session.name
            Path(self.session.directory).mkdir(parents=True, exist_ok=True)
            self.LOGFID = open(self.logFilePath, "a", encoding="utf-8")
            if keepLogOpen:
                self.keepLogOpen = True

    def closeLog(self):
        if self.LOGFID is not None:
            try:
                self.LOGFID.close()
            finally:
                self.LOGFID = None
                self.keepLogOpen = False

    def __getstate__(self):
        d = self.__dict__.copy()
        d["LOGFID"] = None
        return d

    def __deepcopy__(self, memo):
        return self  # handle semantics


class Session:
    def __init__(self, name="", dirName="", parentDir=None, overwriteFiles=False):
        self.name = str(name)
        self.dirName = str(dirName)
        self.parentDir = str(parentDir) if parentDir is not None else os.getcwd()
        self.overwriteFiles = bool(overwriteFiles)
        self.showWarnings = True
        self.log = Log(LogMode.NONE)

    @property
    def directory(self):
        return os.path.join(self.parentDir, self.dirName)

    def setupLog(self, LOGMODE=LogMode.LOGTOCONSOLEONLY):
        LOGMODE = LogMode.parse(LOGMODE)
        self.showWarnings = LOGMODE not in (LogMode.NONE, LogMode.LOGTOFILEONLY)
        self.log = Log(LOGMODE, session=self, showWarnings=self.showWarnings)

    def makeSessionDirectory(self):
        d = self.directory
        if os.path.isdir(d):
            if not self.overwriteFiles:
                raise FileExistsError(f"OpenSTREAM:Session:ExistingSessionDirectoryError Session directory {d} already exists.")
            shutil.rmtree(d, ignore_errors=True)
            warnings.warn(f"{d} was removed.")
        os.makedirs(d, exist_ok=True)

    def __deepcopy__(self, memo):
        return self  # sessions are handles shared between copies
