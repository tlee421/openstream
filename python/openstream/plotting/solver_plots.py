"""plotz / plott / plotzt for all solvers (ports of the MATLAB plot methods).

Each solver has a table of tiles.  A tile is (keys, title, ylabel, curves)
and a curve is (function(ctx, z) -> array, fieldName, displayName, annular,
condition(ctx) -> bool).  The same table is used for axial plots (plotz),
time series at one node (plott) and space-time surfaces (plotzt).
"""

from __future__ import annotations

import numpy as np

from .. import input_enums as E
from .plotter import SolverPlotter, newfig


class Ctx:
    """Objects available to curve functions for one time step."""

    def __init__(self, solver, t, null=False):
        self.solver = solver
        self.null = null
        self.t = t
        s = solver
        name = type(s).__name__
        self.model = s.inputSet.model
        self.geom = s.inputSet.geometry
        if name == "MixtureSolver":
            self.mix = (s.mixtureInit if null else s.mixture)[t]
            self.fld = s.fluid[0] if null else s.fluid[t]
            self.TIME = self.mix.TIME
        elif name == "TwoFluidSolver":
            self.liq = (s.liquidInit if null else s.liquid)[t]
            self.vap = (s.vaporInit if null else s.vapor)[t]
            self.mix = self.liq.mix
            self.mixture = s.mixSolver.mixtureInit[-1] if null else s.mixSolver.mixture[t]
            self.fld = s.fluid[0] if null else s.fluid[t]
            self.TIME = self.liq.TIME
        else:
            self.flm = (s.filmInit if null else s.film)[t]
            self.drp = (s.dropInit if null else s.drop)[t]
            self.mix = s.mixSolver.mixtureInit[-1] if null else s.mixSolver.mixture[t]
            self.fld = s.fluid[0] if null else s.fluid[t]
            self.TIME = self.flm.TIME
        self.tidx_bc = 0 if null else t
        self.bcHFLUX = s.boundaryConditions["HFLUX"][:, :, self.tidx_bc]


def _isMRM(c):
    return c.model.THERMALNONEQ == "MRM"


def _multiwallMRM(c):
    return c.model.THERMALNONEQ == "MRM" and c.geom.NWALL > 1


def _cbt(c):
    return c.model.CBT != "NONE"


def _sat(c, val):
    return np.full((c.solver.NZ, 1), val)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

MIXTURE_TILES = [
    (("HFLUX",), "Wall heat flux", "Wall heat flux [W/m^2]", [
        (lambda c, z: c.bcHFLUX[z, :], "bc", "Boundary Condition", False, None),
        (lambda c, z: c.mix.HFLUX[z, :], "Mixture", None, False, None),
        (lambda c, z: c.mix.liquid.HFLUX(z), "Liquid", None, False, _isMRM),
        (lambda c, z: c.mix.vapor.HFLUX(z), "Vapor", None, False, _isMRM),
        (lambda c, z: c.mix.vapor.HFLUXWALEVAP(z), "Evaporation", "Wall evaporation", False, _isMRM),
        (lambda c, z: c.mix.NEARWALL["HFLUX"][z, :], "NearWall", "Near-wall heat flux to bulk", False, "nearWall"),
        (lambda c, z: c.mix.CHF(z), "CHF", None, False, _cbt),
    ]),
    (("W",), "Mass flow rates", "Mass flow rate [kg/s]", [
        (lambda c, z: c.mix.W[z], "Mixture", None, False, None),
        (lambda c, z: c.mix.liquid.W(z), "Liquid", None, False, None),
        (lambda c, z: c.mix.vapor.W(z), "Vapor", None, False, None),
        (lambda c, z: c.mix.MRM["WV"][z, :], "WallVapor", "Vapor (wall level)", False, _multiwallMRM),
    ]),
    (("DP",), "Pressure drops", "Pressure drop [Pa]", [
        (lambda c, z: c.mix.DPSUM["Grav"][z], "Gravitational", None, False, None),
        (lambda c, z: c.mix.DPSUM["Wall"][z], "Wall", None, False, None),
        (lambda c, z: c.mix.DPSUM["Acc_z"][z], "Z", "Acc Z", False, None),
        (lambda c, z: c.mix.DPSUM["Acc_t"][z] + c.mix.DPSUM["Acc_s"][z], "T", "Acc t", False, None),
        (lambda c, z: c.mix.DPSUM["K"][z], "Local", None, False, None),
        (lambda c, z: c.mix.DPSUM["Tot"][z], "Total", None, False, None),
    ]),
    (("U",), "Velocities", "Velocity [m/s]", [
        (lambda c, z: c.mix.U(z), "Mixture", None, False, None),
        (lambda c, z: c.mix.liquid.U(z), "Liquid", None, False, None),
        (lambda c, z: c.mix.vapor.U(z), "Vapor", None, False, None),
    ]),
    (("DUDT",), "Hydrodynamic accelerations", "Acceleration [m/s^2]", [
        (lambda c, z: c.mix.MDER["U_z"][z], "Z", "Convective", False, None),
        (lambda c, z: c.mix.MDER["U_t"][z], "T", "Local", False, None),
        (lambda c, z: c.mix.MDER["U"][z], "Mixture", None, False, None),
    ]),
    (("H",), "Enthalpies", "Enthalpy [J/kg]", [
        (lambda c, z: c.mix.H[z], "Mixture", None, False, None),
        (lambda c, z: c.mix.liquid.H(z), "Liquid", None, False, None),
        (lambda c, z: c.mix.vapor.H(z), "Vapor", None, False, None),
        (lambda c, z: c.mix.MRM["HV"][z, :], "WallVapor", "Vapor (wall level)", False, _multiwallMRM),
        (lambda c, z: c.mix.NEARWALL["H"][z, :], "NearWall", "Near-wall", False, "nearWall"),
        (lambda c, z: c.mix.NEARWALL["HBULK"][z, :], "Bulk", "Bulk", False, "nearWall"),
        (lambda c, z: _sat(c, c.fld.HF)[z], "SatLiq", "Sat liquid", False, None),
        (lambda c, z: _sat(c, c.fld.HG)[z], "SatVap", "Sat vapor", False, None),
    ]),
    (("DHDT",), "Rates of change of enthalpy", "Rate of change of enthalpy [J/kg/s]", [
        (lambda c, z: c.mix.MDER["H_z"][z], "Z", "Convective", False, None),
        (lambda c, z: c.mix.MDER["H_t"][z], "T", "Local", False, None),
        (lambda c, z: c.mix.MDER["H"][z], "Mixture", None, False, None),
    ]),
    (("VR",), "Void fraction and qualities", "Quality / Void fraction [-]", [
        (lambda c, z: c.mix.XEQ(z), "Equil", "Equilibrium quality", False, None),
        (lambda c, z: c.mix.X(z), "Vapor", "Vapor mass quality", False, None),
        (lambda c, z: c.mix.MRM["X"][z, :], "WallVapor", "Vapor mass quality (wall level)", False, _multiwallMRM),
        (lambda c, z: c.mix.VF(z), "VoidFraction", "Void fraction", False, None),
        (lambda c, z: c.mix.NEARWALL["XEQ"][z, :], "NearWall", "Near-wall equilibrium quality", False, "nearWall"),
        (lambda c, z: c.mix.NEARWALL["XBULK"][z, :], "Bulk", "Bulk equilibrium quality", False, "nearWall"),
    ]),
    (("T",), "Temperatures", "Temperature [{unitTemp}]", [
        (lambda c, z: c.mix.T(z) + c.dTemp, "Mixture", None, False, None),
        (lambda c, z: c.mix.liquid.T(z) + c.dTemp, "Liquid", None, False, None),
        (lambda c, z: c.mix.vapor.T(z) + c.dTemp, "Vapor", None, False, None),
        (lambda c, z: c.mix.TWALL(z) + c.dTemp, "Wall", None, False, None),
        (lambda c, z: _sat(c, c.fld.TSAT)[z] + c.dTemp, "Saturation", None, False, None),
    ]),
    (("PWE",), "Vapor mass exchanges", "Mass exchange [kg/s/m]", [
        (lambda c, z: c.mix.MWALEVAP(z), "Evaporation", "Wall evaporation", False, _isMRM),
        (lambda c, z: c.mix.MINTEVAP(z), "InterfacialEvap", "Interfacial evaporation", False, _isMRM),
        (lambda c, z: c.mix.MINTCOND(z), "InterfacialCond", "Interfacial condensation", False, _isMRM),
        (lambda c, z: c.mix.MTOT(z), "Total", None, False, _isMRM),
    ]),
    (("PEE",), "Vapor energy exchanges", "Energy exchange [W/m]", [
        (lambda c, z: c.mix.HWALHEAT(z), "Wall", "Wall heat rate", False, _isMRM),
        (lambda c, z: c.mix.HWALEVAP(z), "Evaporation", "Wall evaporation", False, _isMRM),
        (lambda c, z: c.mix.HINTEVAP(z), "InterfacialEvap", "Interfacial evaporation", False, _isMRM),
        (lambda c, z: c.mix.HINTCOND(z), "InterfacialCond", "Interfacial condensation", False, _isMRM),
        (lambda c, z: c.mix.HTOT(z), "Total", None, False, _isMRM),
    ]),
    (("TRELAX",), "Time relaxations", "Relaxation time [s]", [
        (lambda c, z: c.mix.MRM["TEVAP"][z, :], "InterfacialEvap", "Interfacial evaporation", False, _isMRM),
        (lambda c, z: c.mix.MRM["TCOND"][z, :], "InterfacialCond", "Interfacial condensation", False, _isMRM),
        (lambda c, z: c.mix.NEARWALL["TRELAX"][z, :], "NearWall", "Near-wall energy transfer", False, "nearWall"),
    ]),
]

TWOFLUID_TILES = [
    (("HFLUX",), "Wall heat flux", "Wall heat flux [W/m^2]", [
        (lambda c, z: c.bcHFLUX[z, :], "bc", "Boundary Condition", False, None),
        (lambda c, z: c.mix.HFLUX(z), "Mixture", None, False, None),
        (lambda c, z: c.liq.HFLUX(z), "Liquid", None, False, None),
        (lambda c, z: c.vap.HFLUX(z), "Vapor", None, False, None),
        (lambda c, z: c.vap.HFLUXWALEVAP(c.liq, z), "Evaporation", "Wall evaporation", False, None),
        (lambda c, z: c.mix.CHF(z), "CHF", None, False, _cbt),
    ]),
    (("W",), "Phase mass flow rates", "Mass flow rate [kg/s]", [
        (lambda c, z: c.mix.W(z), "Mixture", None, False, None),
        (lambda c, z: c.liq.W[z], "Liquid", None, False, None),
        (lambda c, z: c.vap.W[z], "Vapor", None, False, None),
    ]),
    (("U",), "Phase velocities", "Velocity [m/s]", [
        (lambda c, z: c.mix.U(z), "Mixture", None, False, None),
        (lambda c, z: c.liq.U[z], "Liquid", None, False, None),
        (lambda c, z: c.vap.U[z], "Vapor", None, False, None),
    ]),
    (("H",), "Phase enthalpies", "Enthalpy [J/kg]", [
        (lambda c, z: c.mix.H(z), "Mixture", None, False, None),
        (lambda c, z: c.liq.H[z], "Liquid", None, False, None),
        (lambda c, z: c.vap.H[z], "Vapor", None, False, None),
        (lambda c, z: _sat(c, c.fld.HF)[z], "SatLiq", "Sat liquid", False, None),
        (lambda c, z: _sat(c, c.fld.HG)[z], "SatVap", "Sat vapor", False, None),
    ]),
    (("VR",), "Void fractions and qualities", "Quality / Void fraction [-]", [
        (lambda c, z: c.mix.XEQ(z), "Equil", "Equilibrium quality", False, None),
        (lambda c, z: c.vap.X()[z], "Vapor", "Vapor mass quality", False, None),
        (lambda c, z: c.vap.VF(c.liq, z), "VoidFraction", "Void fraction", False, None),
    ]),
    (("T",), "Phase temperatures", "Temperature [{unitTemp}]", [
        (lambda c, z: c.liq.T(z) + c.dTemp, "Liquid", None, False, None),
        (lambda c, z: c.vap.T(z) + c.dTemp, "Vapor", None, False, None),
        (lambda c, z: _sat(c, c.fld.TSAT)[z] + c.dTemp, "Saturation", None, False, None),
    ]),
    (("PWE",), "Vapor mass exchanges", "Mass exchange [kg/s/m]", [
        (lambda c, z: c.vap.MWALEVAP(c.liq, z), "Evaporation", "Wall evaporation", False, None),
        (lambda c, z: c.vap.MINTEVAP(c.liq, z), "InterfacialEvap", "Interfacial evaporation", False, None),
        (lambda c, z: c.vap.MINTCOND(c.liq, z), "InterfacialCond", "Interfacial condensation", False, None),
        (lambda c, z: c.vap.MTOT(c.liq, z), "Total", None, False, None),
    ]),
    (("PWE",), "Liquid mass exchanges", "Mass exchange [kg/s/m]", [
        (lambda c, z: c.liq.MWALEVAP(c.vap, z), "Evaporation", "Wall evaporation", False, None),
        (lambda c, z: c.liq.MINTEVAP(c.vap, z), "InterfacialEvap", "Interfacial evaporation", False, None),
        (lambda c, z: c.liq.MINTCOND(c.vap, z), "InterfacialCond", "Interfacial condensation", False, None),
        (lambda c, z: c.liq.MTOT(c.vap, z), "Total", None, False, None),
    ]),
    (("PME",), "Vapor momentum exchanges", "Shear stress [N/m]", [
        (lambda c, z: c.vap.FWALL(c.liq, z), "Wall", "Wall shear", False, None),
        (lambda c, z: c.vap.FDRAG(c.liq, z), "Interfacial", "Interfacial shear", False, None),
        (lambda c, z: c.vap.FBUOY(c.liq, z), "Buoyancy", None, False, None),
        (lambda c, z: c.vap.FGRAV(c.liq, z), "Gravity", None, False, None),
        (lambda c, z: c.vap.FWALEVAP(c.liq, z), "Evaporation", "Wall evaporation", False, None),
        (lambda c, z: c.vap.FINTEVAP(c.liq, z), "InterfacialEvap", "Interfacial evaporation", False, None),
        (lambda c, z: c.vap.FTOT(c.liq, z), "Total", None, False, None),
    ]),
    (("PME",), "Liquid momentum exchanges", "Shear stress [N/m]", [
        (lambda c, z: c.liq.FWALL(c.vap, z), "Wall", "Wall shear", False, None),
        (lambda c, z: c.liq.FDRAG(c.vap, z), "Interfacial", "Interfacial shear", False, None),
        (lambda c, z: c.liq.FBUOY(c.vap, z), "Buoyancy", None, False, None),
        (lambda c, z: c.liq.FGRAV(c.vap, z), "Gravity", None, False, None),
        (lambda c, z: c.liq.FINTCOND(c.vap, z), "InterfacialCond", "Interfacial condensation", False, None),
        (lambda c, z: c.liq.FTOT(c.vap, z), "Total", None, False, None),
    ]),
    (("PEE",), "Vapor energy exchanges", "Energy transfer [W/m]", [
        (lambda c, z: c.vap.HWALHEAT(z), "Wall", None, False, None),
        (lambda c, z: c.vap.HWALEVAP(c.liq, z), "Evaporation", "Wall evaporation", False, None),
        (lambda c, z: c.vap.HINTEVAP(c.liq, z), "InterfacialCond", "Interfacial evaporation", False, None),
        (lambda c, z: c.vap.HINTCOND(c.liq, z), "InterfacialEvap", "Interfacial condensation", False, None),
        (lambda c, z: c.vap.HTOT(c.liq, z), "Total", None, False, None),
    ]),
    (("PEE",), "Liquid energy exchanges", "Energy transfer [W/m]", [
        (lambda c, z: c.liq.HWALHEAT(z), "Wall", None, False, None),
        (lambda c, z: c.liq.HWALEVAP(c.vap, z), "Evaporation", "Wall evaporation", False, None),
        (lambda c, z: c.liq.HINTEVAP(c.vap, z), "InterfacialCond", "Interfacial evaporation", False, None),
        (lambda c, z: c.liq.HINTCOND(c.vap, z), "InterfacialEvap", "Interfacial condensation", False, None),
        (lambda c, z: c.liq.HTOT(c.vap, z), "Total", None, False, None),
    ]),
    (("INTAREA",), "Volumetric interfacial area", "Interfacial area [m^-1]", [
        (lambda c, z: c.liq.INTAREA(c.vap, z), "Interfacial", None, False, None),
    ]),
]

THREEFIELD_TILES = [
    (("HFLUX",), "Wall heat flux", "Wall heat flux [W/m^2]", [
        (lambda c, z: c.bcHFLUX[z, :], "bc", "Boundary Condition", False, None),
        (lambda c, z: c.flm.HFLUX[z, :], "Film", None, True, None),
    ]),
    (("W",), "Field mass flow rates", "Field mass flow rate [kg/s]", [
        (lambda c, z: c.drp.W[z] + np.sum(c.flm.W[z, :], axis=1, keepdims=True), "Liquid", None, False, None),
        (lambda c, z: c.drp.W[z], "Drop", None, True, None),
        (lambda c, z: c.flm.W[z, :], "Film", None, True, None),
        (lambda c, z: c.mix.vapor.W(z), "Vapor", None, False, None),
    ]),
    (("WL",), "Film mass flow rate per unit perimeter", "Film mass flow rate [kg/s/m]", [
        (lambda c, z: c.flm.WL(z), "Film", None, True, None),
    ]),
    (("U",), "Field velocities", "Field velocity [m/s]", [
        (lambda c, z: c.drp.U[z], "Drop", None, True, None),
        (lambda c, z: c.flm.U[z, :], "Film", None, True, None),
        (lambda c, z: c.mix.vapor.U(z), "Vapor", None, False, None),
    ]),
    (("THICK",), "Film thickness", "Film thickness [m]", [
        (lambda c, z: c.flm.THICK(z), "Film", None, True, None),
    ]),
    (("FWE",), "Film mass exchanges", "Mass flux [kg/s/m^2]", [
        (lambda c, z: c.drp.MDEP(z), "Deposition", "Drop deposition", True, None),
        (lambda c, z: c.flm.MENT(z), "Entrainment", "Film entrainment", True, None),
        (lambda c, z: c.flm.MEVAP[z, :], "Evaporation", "Film evaporation", True, None),
        (lambda c, z: c.flm.MEXCH(z), "Crossflow", "Film crossflow", True, None),
        (lambda c, z: c.flm.MTOT(c.drp, z), "Total", None, False, None),
    ]),
    (("FME",), "Film momentum exchanges", "Shear stress [N/m^2]", [
        (lambda c, z: c.flm.FDEP(c.drp, z), "Deposition", "Drop deposition", True, None),
        (lambda c, z: c.flm.FWALL(z), "Wall", None, True, None),
        (lambda c, z: c.flm.FVAPOR(z), "Vapor", None, True, None),
        (lambda c, z: c.flm.FBUOY(z), "Buoyancy", None, True, None),
        (lambda c, z: c.flm.FGRAV(z), "Gravity", None, True, None),
        (lambda c, z: c.flm.FEXCH(z), "Crossflow", None, True, None),
        (lambda c, z: c.flm.FTOT(c.drp, z), "Total", None, True, None),
    ]),
    (("DME",), "Drop momentum exchanges", "Shear stress [N/m^3]", [
        (lambda c, z: c.drp.FENT(c.flm, z), "Entrainment", "Film entrainment", True, None),
        (lambda c, z: c.drp.FDRAG(z), "Vapor", None, True, None),
        (lambda c, z: c.drp.FBUOY(z), "Buoyancy", None, True, None),
        (lambda c, z: c.drp.FGRAV(z), "Gravity", None, True, None),
        (lambda c, z: c.drp.FTOT(c.flm, z), "Total", None, True, None),
    ]),
    (("VR",), "Void fraction and qualities", "Quality / Void fraction [-]", [
        (lambda c, z: c.flm.mix.XEQ(z), "Equil", "Equilibrium quality", False, None),
        (lambda c, z: c.flm.mix.X(z), "Vapor", "Vapor mass quality", False, None),
        (lambda c, z: c.flm.mix.VF(z), "VoidFraction", "Void fraction", False, None),
        (lambda c, z: c.flm.X(z), "NearWall", "Near-wall (film) mass quality", True, "nearWall"),
        (lambda c, z: c.drp.X(z), "Bulk", "Bulk (drop) mass quality", True, "nearWall"),
    ]),
]

FOURFIELD_TILES = [
    (("HFLUX",), "Wall heat flux", "Wall heat flux [W/m^2]", [
        (lambda c, z: c.bcHFLUX[z, :], "bc", "Boundary Condition", False, None),
        (lambda c, z: c.flm.HFLUX[z, :], "Film", None, True, None),
    ]),
    (("W",), "Field mass flow rates", "Mass flow rate [kg/s]", [
        (lambda c, z: c.drp.W[z] + np.sum(c.flm.W[z, :], axis=1, keepdims=True), "Liquid", None, False, None),
        (lambda c, z: c.drp.W[z], "Drop", None, True, None),
        (lambda c, z: c.flm.W[z, :], "Film", None, True, None),
        (lambda c, z: c.flm.wave.W[z, :], "Wave", None, True, None),
        (lambda c, z: c.flm.base.W[z, :], "Base", None, True, None),
        (lambda c, z: c.flm.base.WMIN(c.drp, z), "Base min", None, True, None),
        (lambda c, z: c.mix.vapor.W(z), "Vapor", None, False, None),
    ]),
    (("WL",), "Film mass flow rates per unit perimeter", "Film mass flow rate [kg/s/m]", [
        (lambda c, z: c.flm.WL(z), "Film", None, True, None),
        (lambda c, z: c.flm.wave.WL(z), "Wave", None, True, None),
        (lambda c, z: c.flm.base.WL(z), "Base", None, True, None),
        (lambda c, z: c.flm.base.WMINL(c.drp, z), "Base min", None, True, None),
    ]),
    (("RE",), "Reynolds numbers", "Reynolds number [-]", [
        (lambda c, z: c.mix.vapor.RE(z), "Vapor", None, False, None),
        (lambda c, z: c.flm.wave.RE(z), "Wave", None, True, None),
        (lambda c, z: c.flm.base.RE(z), "Base", None, True, None),
    ]),
    (("U",), "Field velocities", "Field velocity [m/s]", [
        (lambda c, z: c.drp.U[z], "Drop", None, True, None),
        (lambda c, z: c.flm.U[z, :], "Film", None, True, None),
        (lambda c, z: c.flm.wave.U[z, :], "Wave", None, True, None),
        (lambda c, z: c.flm.base.U[z, :], "Base", None, True, None),
        (lambda c, z: c.mix.vapor.U(z), "Vapor", None, False, None),
    ]),
    (("THICK",), "Film thicknesses", "Film thickness [m]", [
        (lambda c, z: c.flm.THICK(z), "Film", None, True, None),
        (lambda c, z: c.flm.wave.THICK(z), "Wave", None, True, None),
        (lambda c, z: c.flm.wave.AMPLITUDE(z), "Wave Amp", None, True, None),
        (lambda c, z: c.flm.base.THICK(z), "Base", None, True, None),
        (lambda c, z: c.flm.base.EQTHICK(z), "Base Eq", None, True, None),
        (lambda c, z: c.flm.base.THICKMIN(c.drp, z), "Base Min", None, True, None),
    ]),
    (("FREQUENCY",), "Wave frequencies", "Frequency [Hz]", [
        (lambda c, z: c.flm.wave.FREQUENCY[z, :], "Wave", "Non-equilibrium", True, None),
        (lambda c, z: c.flm.wave.EQFREQUENCY(z), "Wave Eq", "Equilibrium", True, None),
    ]),
    (("WAL",), "Wave axial lengths", "Axial length [m]", [
        (lambda c, z: c.flm.wave.SPACING(z), "Spacing", None, True, None),
        (lambda c, z: c.flm.wave.WIDTH(z), "Width", None, True, None),
    ]),
    (("BR",), "Base film/Film ratios", "Fraction [-]", [
        (lambda c, z: c.flm.base.EPSILON(z), "Vapor", "Mass", True, None),
        (lambda c, z: c.flm.base.BETA(z), "Interfacial", None, True, None),
        (lambda c, z: c.flm.base.BETAP(z), "Evaporation", None, True, None),
        (lambda c, z: c.flm.base.ETA(z), "Deposition", None, True, None),
        (lambda c, z: c.flm.base.FDRY(c.drp, z), "Base", "Base dry time", True, None),
    ]),
    (("WR",), "Wave/Film ratios", "Fraction [-]", [
        (lambda c, z: c.flm.wave.EPSILON(z), "Vapor", "Mass", True, None),
        (lambda c, z: c.flm.wave.BETA(z), "Interfacial", None, True, None),
        (lambda c, z: c.flm.wave.BETAP(z), "Evaporation", None, True, None),
        (lambda c, z: c.flm.wave.ETA(z), "Deposition", None, True, None),
        (lambda c, z: c.flm.wave.SHAPEFACTOR(z), "Wave", "Shape", True, None),
    ]),
    (("FWE",), "Base film mass exchanges", "Mass flux [kg/s/m^2]", [
        (lambda c, z: c.flm.base.MDEP(c.drp, z), "Deposition", "Drop deposition", True, None),
        (lambda c, z: c.flm.base.MENT(z), "Entrainment", "Base film entrainment", True, None),
        (lambda c, z: c.flm.base.MEVAP(z), "Evaporation", "Base film evaporation", True, None),
        (lambda c, z: c.flm.base.MWAVE(c.drp, z), "Wave", "Exchange from wave", True, None),
        (lambda c, z: c.flm.base.MTOT(c.drp, z), "Total", None, True, None),
    ]),
    (("FWE",), "Wave mass exchanges", "Mass flux [kg/s/m^2]", [
        (lambda c, z: c.flm.wave.MDEP(c.drp, z), "Deposition", "Drop deposition", True, None),
        (lambda c, z: c.flm.wave.MENT(z), "Entrainment", "Wave entrainment", True, None),
        (lambda c, z: c.flm.wave.MEVAP(z), "Evaporation", "Wave evaporation", True, None),
        (lambda c, z: c.flm.wave.MBASE(c.drp, z), "Wave", "Exchange from base", True, None),
        (lambda c, z: c.flm.wave.MTOT(c.drp, z), "Total", None, True, None),
    ]),
    (("FME",), "Base momentum exchanges", "Shear stress [N/m^2]", [
        (lambda c, z: c.flm.base.FDEP(c.drp, z), "Deposition", "Drop deposition", True, None),
        (lambda c, z: c.flm.base.FWALL(z), "Wall", None, True, None),
        (lambda c, z: c.flm.base.FBASEVAPOR(z), "Vapor", None, True, None),
        (lambda c, z: c.flm.base.FWAVE(c.drp, z), "Wave", None, True, None),
        (lambda c, z: c.flm.base.FWAVEMASS(c.drp, z), "WaveMass", "Wave mass", True, None),
        (lambda c, z: c.flm.base.FBUOY(z), "Buoyancy", None, True, None),
        (lambda c, z: c.flm.base.FGRAV(z), "Gravity", None, True, None),
        (lambda c, z: c.flm.base.FTOT(c.drp, z), "Total", None, True, None),
    ]),
    (("FME",), "Wave momentum exchanges", "Shear stress [N/m^2]", [
        (lambda c, z: c.flm.wave.FDEP(c.drp, z), "Deposition", "Drop deposition", True, None),
        (lambda c, z: c.flm.wave.FSHEAR(z), "Vapor", "Vapor shear", True, None),
        (lambda c, z: c.flm.wave.FDRAG(z), "VaporDrag", "Vapor drag", True, None),
        (lambda c, z: c.flm.wave.FBASE(c.drp, z), "Wave", "Base", True, None),
        (lambda c, z: c.flm.wave.FBASEMASS(c.drp, z), "WaveMass", "Base mass", True, None),
        (lambda c, z: c.flm.wave.FBUOY(z), "Buoyancy", None, True, None),
        (lambda c, z: c.flm.wave.FGRAV(z), "Gravity", None, True, None),
        (lambda c, z: c.flm.wave.FTOT(c.drp, z), "Total", None, True, None),
    ]),
    (("DME",), "Drop momentum exchanges", "Shear stress [N/m^3]", [
        (lambda c, z: c.drp.FENT(c.flm, z), "Entrainment", "Film entrainment", True, None),
        (lambda c, z: c.drp.FDRAG(z), "Vapor", None, True, None),
        (lambda c, z: c.drp.FBUOY(z), "Buoyancy", None, True, None),
        (lambda c, z: c.drp.FGRAV(z), "Gravity", None, True, None),
        (lambda c, z: c.drp.FTOT(c.flm, z), "Total", None, True, None),
    ]),
]

TABLES = {"MixtureSolver": (MIXTURE_TILES, "mixture", ["HFLUX", "W", "DP", "U", "H", "VR"]),
          "TwoFluidSolver": (TWOFLUID_TILES, "two-fluid", ["HFLUX", "W", "U", "H", "VR"]),
          "ThreeFieldSolver": (THREEFIELD_TILES, "three-field", ["HFLUX", "W", "U"]),
          "FourFieldSolver": (FOURFIELD_TILES, "four-field", ["HFLUX", "W", "U", "FREQUENCY"])}


def _table(solver):
    return TABLES[type(solver).__name__]


def _ntimes(solver, null):
    n = type(solver).__name__
    if n == "MixtureSolver":
        return len(solver.mixtureInit if null else solver.mixture)
    if n == "TwoFluidSolver":
        return len(solver.liquidInit if null else solver.liquid)
    return len(solver.filmInit if null else solver.film)


def _wanted(keys, display):
    disp = [d.upper() for d in display]
    return "ALL" in disp or any(k in disp for k in keys)


def _cond_ok(cond, ctx, opts):
    if cond is None:
        return True
    if cond == "nearWall":
        return bool(opts.get("nearWall", False))
    try:
        return bool(cond(ctx))
    except Exception:  # noqa: BLE001
        return False


def plotz(solver, tIdx=None, display=None, solveMode="REAL", wall=None, zIdx=None, obstructions=False,
          annular=True, unitTemp="K", arrangement="flow", resize=0, nearWall=False, oafLine=True, show=False):
    """Axial distributions (port of ``<Solver>.plotz``). Indices are 0-based."""
    tiles, label, default = _table(solver)
    display = default if display is None else ([display] if isinstance(display, str) else list(display))
    null = solveMode.upper() == "NULL"
    nt = _ntimes(solver, null)
    tIdx = list(range(nt)) if tIdx is None else list(np.atleast_1d(tIdx))
    NW = solver.inputSet.geometry.NWALL
    wall = list(range(1, NW + 1)) if wall is None else list(np.atleast_1d(wall))
    zIdx = np.arange(solver.NZ) if zIdx is None else np.asarray(zIdx)
    if zIdx.size < 2:
        solver.log("Error: At least 2 axial indexes required to plot axial distributions.\n")
        return None
    Z = np.asarray(solver.Z).ravel()
    z = Z[zIdx]
    ctxs = [Ctx(solver, t, null) for t in tIdx]
    sm = "- Null transient" if null else ""
    times = [c.TIME for c in ctxs]
    if len(tIdx) == 1:
        title = f"Axial distributions of {label} parameters at {times[0]:0.3f} [s] {sm}"
        series = None
    else:
        title = f"Axial distributions of {label} parameters at %0.3f [s] {sm}"
        series = times
    plotters = [SolverPlotter(title, w, arrangement, series) for w in wall]
    opts = {"nearWall": nearWall}
    for p in plotters:
        p.setZs(z)
    for c in ctxs:
        c.dTemp = -273.15 if unitTemp.upper() == "C" else 0.0
        hasoaf = hasattr(c, "flm")
        if hasoaf and annular:
            oafz = c.flm.mix.OAFZ()
            oafidx = c.flm.mix.OAFIDX()
            sel = zIdx >= oafidx
            zaf_idx = zIdx[sel]
            zaf = Z[zaf_idx]
        else:
            zaf_idx, zaf = zIdx, z
        for keys, ttl, ylabel, curves in tiles:
            if not _wanted(keys, display):
                continue
            ylabel = ylabel.replace("{unitTemp}", unitTemp)
            active = [cv for cv in curves if _cond_ok(cv[4], c, opts)]
            if not active:
                continue
            for p in plotters:
                p.addTile(ttl, "Axial position [m]", ylabel)
            for fn, field, dname, ann, _ in active:
                idxs = zaf_idx if (ann and hasoaf) else zIdx
                xs = zaf if (ann and hasoaf) else z
                try:
                    data = np.asarray(fn(c, idxs), dtype=float)
                except Exception as e:  # noqa: BLE001
                    solver.log("plotz: could not evaluate %s (%s)\n", dname or field, e)
                    continue
                for p in plotters:
                    p.plotz(data, field, DisplayName=dname, XData=xs)
            for p in plotters:
                p.legend()
                p.xlim([z.min(), z.max()])
                if hasoaf and oafLine:
                    p.plotOAF(c.mix.OAFZ())
                if obstructions:
                    p.plotK(c.mix.KLOCZ(zIdx))
    for p in plotters:
        p.finalize()
        if resize > 0:
            p.resizeFigure(resize)
    if show:
        import matplotlib.pyplot as plt
        plt.show()
    return plotters if len(plotters) > 1 else plotters[0]


def plott(solver, zIdx=None, display=None, solveMode="REAL", wall=None, tIdx=None, reverseTime=False,
          unitTemp="K", arrangement="flow", resize=0, nearWall=False, show=False):
    """Time series at axial node ``zIdx`` (0-based; default last node)."""
    tiles, label, default = _table(solver)
    display = default if display is None else ([display] if isinstance(display, str) else list(display))
    null = solveMode.upper() == "NULL"
    nt = _ntimes(solver, null)
    tIdx = list(range(nt)) if tIdx is None else list(np.atleast_1d(tIdx))
    if len(tIdx) < 2:
        solver.log("Error: At least 2 time indexes required to plot time series.\n")
        return None
    zIdx = solver.NZ - 1 if zIdx is None else int(zIdx)
    NW = solver.inputSet.geometry.NWALL
    wall = list(range(1, NW + 1)) if wall is None else list(np.atleast_1d(wall))
    ctxs = [Ctx(solver, t, null) for t in tIdx]
    time = np.array([c.TIME for c in ctxs])
    if reverseTime:
        time = time - time[-1]
    sm = "- Null transient" if null else ""
    Zv = float(np.asarray(solver.Z).ravel()[zIdx])
    plotters = [SolverPlotter(f"Time distributions of {label} parameters at {Zv:0.3f} [m] {sm}", w, arrangement)
                for w in wall]
    opts = {"nearWall": nearWall}
    for p in plotters:
        p.setZs(time)
    zi = np.array([zIdx])
    for keys, ttl, ylabel, curves in tiles:
        if not _wanted(keys, display):
            continue
        ylabel = ylabel.replace("{unitTemp}", unitTemp)
        active = [cv for cv in curves if _cond_ok(cv[4], ctxs[0], opts)]
        if not active:
            continue
        for p in plotters:
            p.newTile(ttl, "Time [s]", ylabel)
        for fn, field, dname, ann, _ in active:
            rows = []
            try:
                for c in ctxs:
                    c.dTemp = -273.15 if unitTemp.upper() == "C" else 0.0
                    rows.append(np.atleast_2d(np.asarray(fn(c, zi), dtype=float))[0])
            except Exception as e:  # noqa: BLE001
                solver.log("plott: could not evaluate %s (%s)\n", dname or field, e)
                continue
            data = np.vstack(rows)
            for p in plotters:
                p.plotz(data, field, DisplayName=dname)
        for p in plotters:
            p.legend()
    for p in plotters:
        p.finalize()
        if resize > 0:
            p.resizeFigure(resize)
    if show:
        import matplotlib.pyplot as plt
        plt.show()
    return plotters if len(plotters) > 1 else plotters[0]


def plotzt(solver, display=None, solveMode="REAL", wall=None, zIdx=None, tIdx=None, reverseTime=False,
           show=False, unitTemp="K"):
    """Space-time surfaces of the first curve of each selected tile."""
    import matplotlib.pyplot as plt

    tiles, label, default = _table(solver)
    display = default if display is None else ([display] if isinstance(display, str) else list(display))
    null = solveMode.upper() == "NULL"
    nt = _ntimes(solver, null)
    tIdx = list(range(nt)) if tIdx is None else list(np.atleast_1d(tIdx))
    zIdx = np.arange(solver.NZ) if zIdx is None else np.asarray(zIdx)
    if len(tIdx) < 2 or zIdx.size < 2:
        solver.log("Error: At least 2 axial and 2 time indexes required for plotzt.\n")
        return None
    NW = solver.inputSet.geometry.NWALL
    wall = list(range(1, NW + 1)) if wall is None else list(np.atleast_1d(wall))
    ctxs = [Ctx(solver, t, null) for t in tIdx]
    time = np.array([c.TIME for c in ctxs])
    if reverseTime:
        time = time - time[-1]
    z = np.asarray(solver.Z).ravel()[zIdx]
    figs = []
    for w in wall:
        sel = [(keys, ttl, yl, curves) for keys, ttl, yl, curves in tiles if _wanted(keys, display)]
        fig = newfig(f"Time/axial distributions of {label} parameters - Wall {w}", figsize=(12, 8))
        n = 0
        for keys, ttl, yl, curves in sel:
            for fn, field, dname, ann, cond in curves:
                if field in ("bc",) or (cond is not None and cond != "nearWall" and not _cond_ok(cond, ctxs[0], {})):
                    continue
                n += 1
        ncol = int(np.ceil(np.sqrt(max(n, 1))))
        nrow = int(np.ceil(max(n, 1) / ncol))
        k = 0
        for keys, ttl, yl, curves in sel:
            for fn, field, dname, ann, cond in curves:
                if field in ("bc",) or (cond is not None and cond != "nearWall" and not _cond_ok(cond, ctxs[0], {})):
                    continue
                cols = []
                try:
                    for c in ctxs:
                        c.dTemp = -273.15 if unitTemp.upper() == "C" else 0.0
                        a = np.atleast_2d(np.asarray(fn(c, zIdx), dtype=float))
                        if a.shape[0] == 1 and zIdx.size > 1:
                            a = a.T
                        cols.append(a[:, min(w, a.shape[1]) - 1])
                except Exception:  # noqa: BLE001
                    continue
                k += 1
                ax = fig.add_subplot(nrow, ncol, k)
                T, Zm = np.meshgrid(time, z)
                pc = ax.pcolormesh(Zm, T, np.column_stack(cols), shading="gouraud")
                fig.colorbar(pc, ax=ax, label=yl)
                ax.set_title(f"{ttl}: {dname or field}", fontsize=9)
                ax.set_xlabel("Axial position [m]")
                ax.set_ylabel("Time [s]")
        fig.tight_layout()
        figs.append(fig)
    if show:
        plt.show()
    return figs
