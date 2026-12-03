"""matplotlib port of ``+Solvers/SolverPlotter.m``.

One figure is created per wall.  Tiles (axes) are added by title; plotting
the same tile title again reuses the axes, mirroring ``addTile``.  When an
animation series is given (several time steps), each line stores one data
set per frame and a slider steps through the frames.
"""

from __future__ import annotations

import math

import numpy as np

COLORS = ["#0072BD", "#D95319", "#EDB120", "#7E2F8E", "#77AC30", "#4DBEEE", "#A2142F", "#808080"]

_STYLES = [
    (("Z",), (COLORS[1], "-", ".")),
    (("TIME", "T"), (COLORS[2], "-", "+")),
    (("SATURATION",), (COLORS[0], "--", "none")),
    (("SATLIQ",), (COLORS[1], "--", "none")),
    (("SATVAP",), (COLORS[0], "--", "none")),
    (("OBSTRUCTION",), (COLORS[7], "--", ".")),
    (("MIX", "MIXTURE"), (COLORS[6], "-", "s")),
    (("LIQUID+VAPOR", "VAPOR+LIQUID"), (COLORS[6], "--", "+")),
    (("MIXLIQ", "MIXTURELIQUID", "LIQUID"), (COLORS[1], "-", ".")),
    (("VAP", "VAPOR"), (COLORS[0], "-", ".")),
    (("RELAXVAPOR", "WALLVAPOR", "VAPORDRAG"), (COLORS[0], "--", "o")),
    (("EQ", "EQUILIBRIUM", "EQUIL"), (COLORS[4], "-", ".")),
    (("NEARWALL",), (COLORS[2], "--", "+")),
    (("BULK",), (COLORS[4], "--", "+")),
    (("NONEQ", "NONEQUILIBRIUM", "NON-EQ", "NON-EQUILIBRIUM"), (COLORS[5], "-", ".")),
    (("EQQUAL", "EQUILIBRIUMQUAL", "EQUILQ"), (COLORS[4], "-", "o")),
    (("VF", "VOIDFRACTION"), (COLORS[5], "-", ".")),
    (("EVAPORATION",), (COLORS[2], "--", ".")),
    (("EXCHANGE",), (COLORS[3], "-", ".")),
    (("TOTAL",), ("black", "-", "x")),
    (("WALL",), (COLORS[4], "-", ".")),
    (("BUOYANCY",), (COLORS[5], "-", ".")),
    (("GRAVITY", "GRAVITATIONAL", "GRAV"), (COLORS[6], "-", ".")),
    (("LOCAL",), ("black", "--", ".")),
    (("CHF", "CBT"), (COLORS[6], "--", "+")),
    (("INTERFACIAL",), (COLORS[0], "-", "o")),
    (("INTERFACIALEVAP",), (COLORS[0], "-", ".")),
    (("INTERFACIALCOND",), (COLORS[1], "-", ".")),
    (("OAF",), ("red", "--", ".")),
    (("FILM",), (COLORS[1], "--", "o")),
    (("DROP",), (COLORS[4], "--", "o")),
    (("DROP+FILM", "FILM+DROP"), (COLORS[1], "--", "+")),
    (("DEPOSITION",), (COLORS[4], "--", "o")),
    (("ENTRAINMENT",), (COLORS[1], "--", "o")),
    (("EQFILM",), (COLORS[1], "--", "^")),
    (("BASE",), (COLORS[2], "--", ".")),
    (("BASE MIN", "BASEMIN", "BASEMASS"), (COLORS[2], "--", "none")),
    (("EQBASE", "BASEEQ", "BASE EQ"), (COLORS[2], "--", "^")),
    (("WAVE",), (COLORS[3], "--", ".")),
    (("WAVEMASS",), (COLORS[3], "--", "none")),
    (("EQWAVE", "WAVEEQ", "WAVE EQ"), (COLORS[3], "--", "^")),
    (("WAVEAMP", "WAVE AMP"), (COLORS[3], "--", "x")),
    (("WAVEFREQ", "WAVE FREQ"), (COLORS[3], "--", "d")),
    (("WAVEEQFREQ", "WAVE EQ FREQ"), (COLORS[3], "--", "+")),
    (("WAVEWIDTH", "WAVE WIDTH", "WIDTH"), (COLORS[3], "--", ".")),
    (("WAVESPACING", "WAVE SPACING", "SPACING"), (COLORS[3], "--", "o")),
]


def fieldName2plotStyle(fieldName: str):
    key = str(fieldName).upper()
    for names, style in _STYLES:
        if key in names:
            c, ls, mk = style
            return {"Color": c, "LineStyle": ls, "Marker": None if mk == "none" else mk}
    return {"Color": "black", "LineStyle": "--", "Marker": "."}


def newfig(name, **kw):
    """MATLAB ``figure('Name', name)``: always a new figure (matplotlib reuses figures by label)."""
    import matplotlib.pyplot as plt
    fig = plt.figure(**kw)
    fig.set_label(name)
    try:
        fig.canvas.manager.set_window_title(name)
    except Exception:  # noqa: BLE001
        pass
    return fig


class SolverPlotter:
    """One plotter per wall (MATLAB returns an array of plotters)."""

    FontSize = 11

    def __init__(self, title="", wallIdx=1, arrangement="flow", animationSeries=None, show=True):
        import matplotlib.pyplot as plt

        self.plt = plt
        self.WallIdx = int(wallIdx)
        self.Zs = None
        self.arrangement = arrangement
        self.isAnimation = animationSeries is not None and np.size(animationSeries) > 1
        self.animationSeries = None if animationSeries is None else np.asarray(animationSeries, dtype=float).ravel()
        self.titleFormat = title
        if self.isAnimation and "%" in title:
            title = title % self.animationSeries[0]
        self.Title = f"{title} - Wall {self.WallIdx}"
        self.fig = newfig(self.Title, figsize=(12, 8))
        self.fig.suptitle(self.Title, fontsize=13)
        self.axes = []        # list of matplotlib axes
        self.titles = []      # tile titles
        self.current = None
        self.lines = []       # (line, frames list of (x, y))
        self.frame = 0
        self.slider = None

    # --- tiles ------------------------------------------------------------
    def _relayout(self):
        n = len(self.axes)
        if self.arrangement == "vertical":
            nr, nc = n, 1
        elif self.arrangement == "horizontal":
            nr, nc = 1, n
        else:
            nc = math.ceil(math.sqrt(n))
            nr = math.ceil(n / nc)
        for i, ax in enumerate(self.axes):
            ax.set_subplotspec(self.fig.add_gridspec(nr, nc)[i // nc, i % nc])
        bottom = 0.12 if self.isAnimation else 0.06
        self.fig.subplots_adjust(left=0.07, right=0.98, top=0.9, bottom=bottom, hspace=0.45, wspace=0.3)

    def addTile(self, tileTitle="", xlabel="", ylabel=""):
        if tileTitle in self.titles:
            self.current = self.axes[self.titles.index(tileTitle)]
            return self.current
        return self.newTile(tileTitle, xlabel, ylabel)

    def newTile(self, tileTitle="", xlabel="", ylabel=""):
        ax = self.fig.add_subplot(1, 1, 1, label=f"tile{len(self.axes)}")
        self.axes.append(ax)
        self.titles.append(tileTitle)
        self._relayout()
        ax.set_title(tileTitle, fontsize=self.FontSize)
        ax.set_xlabel(xlabel)
        if isinstance(ylabel, (list, tuple)):
            ax.set_ylabel(ylabel[0])
            ax._os_right = ax.twinx()
            ax._os_right.set_ylabel(ylabel[1])
        else:
            ax.set_ylabel(ylabel)
        ax.grid(True)
        ax._os_lines = {}
        self.current = ax
        return ax

    def gca(self):
        return self.current

    def setZs(self, Zs):
        self.Zs = np.asarray(Zs, dtype=float).ravel()

    # --- plotting ---------------------------------------------------------
    def _select(self, Y, subset):
        Y = np.asarray(Y, dtype=float)
        if Y.ndim == 0:
            Y = Y.reshape(1, 1)
        if Y.ndim == 1 or 1 in Y.shape:
            y = Y.ravel()
        else:
            y = Y[:, min(self.WallIdx, Y.shape[1]) - 1]
        if subset is not None and y.size > 1:
            sub = np.asarray(subset)
            if sub.max(initial=-1) < y.size:
                y = y[sub]
        return y

    def plotz(self, YData, fieldName="WAVE", DisplayName=None, subset=None, XData=None, yyaxis=None,
              handleVisibility=True):
        ax = self.current
        if yyaxis == "right" and hasattr(ax, "_os_right"):
            ax = ax._os_right
        name = DisplayName if DisplayName is not None else fieldName
        style = fieldName2plotStyle(fieldName)
        if isinstance(YData, str) and YData.lower() == "ylim":
            y = None
        else:
            y = self._select(YData, subset)
        if XData is None:
            x = self.Zs if subset is None else self.Zs[np.asarray(subset)]
        else:
            x = np.asarray(XData, dtype=float).ravel()
        if y is not None and y.size != x.size:
            n = min(y.size, x.size)
            x, y = x[-n:], y[-n:]
        key = (name, "vline" if y is None else "line")
        if self.isAnimation and key in ax._os_lines and name != "OBSTRUCTION":
            ln, frames = ax._os_lines[key]
            frames.append((x, y))
            return ln
        if y is None:
            ln = ax.axvline(x[0], color=style["Color"], linestyle=style["LineStyle"])
            ln.set_label("_nolegend_")
        else:
            ln, = ax.plot(x, y, color=style["Color"], linestyle=style["LineStyle"], marker=style["Marker"],
                          markersize=4, label=name if handleVisibility else "_nolegend_")
        ax._os_lines[key] = (ln, [(x, y)])
        self.lines.append((ln, ax._os_lines[key][1]))
        return ln

    def plotOAF(self, oafZ):
        oafZ = np.atleast_1d(oafZ)
        return self.plotz("ylim", "OAF", XData=oafZ[:1], handleVisibility=False)

    def plotK(self, klocZ):
        for k in np.atleast_1d(klocZ):
            self.plotz("ylim", "OBSTRUCTION", XData=[k], handleVisibility=False)

    def legend(self, *args, **kwargs):
        ax = self.current
        handles, labels = ax.get_legend_handles_labels()
        if hasattr(ax, "_os_right"):
            h2, l2 = ax._os_right.get_legend_handles_labels()
            handles, labels = handles + h2, labels + l2
        if handles:
            ax.legend(handles, labels, loc="best", fontsize=8)

    def xlim(self, lim=None):
        if lim is None:
            return self.current.get_xlim()
        lo, hi = float(lim[0]), float(lim[1])
        if lo != hi and np.isfinite(lo) and np.isfinite(hi):
            self.current.set_xlim(lo, hi)

    def ylim(self, lim=None):
        if lim is None:
            return self.current.get_ylim()
        lo, hi = float(lim[0]), float(lim[1])
        if lo != hi and np.isfinite(lo) and np.isfinite(hi):
            self.current.set_ylim(lo, hi)

    # --- animation --------------------------------------------------------
    def finalize(self):
        """Autoscale and attach a frame slider when animating."""
        for ax in self.axes:
            ax.relim()
            ax.autoscale_view()
        if not self.isAnimation:
            return
        from matplotlib.widgets import Slider

        nfr = self.animationSeries.size
        sax = self.fig.add_axes([0.15, 0.02, 0.7, 0.03])
        self.slider = Slider(sax, "Frame", 1, nfr, valinit=1, valstep=1)

        def update(val):
            i = int(val) - 1
            for ln, frames in self.lines:
                if i < len(frames):
                    x, y = frames[i]
                    if y is None:
                        ln.set_xdata([x[0], x[0]])
                    else:
                        ln.set_data(x, y)
            self.fig.suptitle(f"{self.titleFormat % self.animationSeries[i]} - Wall {self.WallIdx}"
                              if "%" in self.titleFormat else self.Title)
            self.fig.canvas.draw_idle()

        self.slider.on_changed(update)

    def resizeFigure(self, scaleFactor=1.0):
        n = len(self.axes)
        nc = math.ceil(math.sqrt(max(n, 1)))
        nr = math.ceil(max(n, 1) / nc)
        self.fig.set_size_inches(6 * scaleFactor * nc, 4.5 * scaleFactor * nr)

    def savefig(self, path, **kw):
        self.fig.savefig(path, **kw)
