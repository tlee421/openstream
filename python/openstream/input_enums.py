"""Input enumerations (auto-generated from +InputEnums/*.m)."""

from enum import Enum


class MEnum(str, Enum):
    """String-valued enum: compares equal to its MATLAB member name."""

    def __str__(self):
        return self.value

    @classmethod
    def parse(cls, v):
        if isinstance(v, cls):
            return v
        s = str(v).strip().upper()
        try:
            return cls[s]
        except KeyError:
            raise ValueError(f"{v!r} is not a valid {cls.__name__} (valid: {[m.name for m in cls]})") from None


class BASEEQTHICK(MEnum):
    RISO = "RISO"  # RISO dataset-based model (Le Corre, 2022)
    COEFS = "COEFS"  # Generalized form of RISO model with specified coefficients
    YPLUS = "YPLUS"  # Model based on specified y+ value
    MFVAL = "MFVAL"  # MFVA model (under development)


class BTHTM(MEnum):
    VAPOR = "VAPOR"  # Wall heat transfer to the vapor phase only
    DOUGALL = "DOUGALL"  # Dougall-Rohsenow wall heat transfer model
    BISHOP = "BISHOP"  # Bishop-Sandberg-Tong wall heat transfer model
    MOECK = "MOECK"  # Groeneveld-Moeck wall heat transfer model
    DELORME = "DELORME"  # Groeneveld-Delorme wall heat transfer model
    CONDIEIV = "CONDIEIV"  # Condie-Bengston wall heat transfer model


class BTMTM(MEnum):
    TPFM = "TPFM"  # Wall momentum transfer based on two-phase friction multiplier
    VAPOR = "VAPOR"  # Wall momentum transfer based on vapor phase only


class BUBBLEDRAG(MEnum):
    CONSTANT = "CONSTANT"  # User-defined constant drag coefficient
    STOKES = "STOKES"  # Stokes regime drag model
    VISCOUS = "VISCOUS"  # Viscous regime drag model
    DISTORDED = "DISTORDED"  # Distorted bubble drag model


class CBT(MEnum):
    NONE = "NONE"  # No Critical Boiling Transition
    BIASI = "BIASI"  # Biasi model for CBT prediction
    BEZRUKOV = "BEZRUKOV"  # Bezrukov model for CBT prediction
    ELEVATION = "ELEVATION"  # CBT based on user-defined elevation using :attr:`Inputs.Model.CBTELEVATION`


class DEPENHANCEMENT(MEnum):
    NONE = "NONE"  # No deposition enhancement
    WINDECKER = "WINDECKER"  # Windecker-based enhancement model (Le Corre, 2024)


class DEPOSITION(MEnum):
    NONE = "NONE"  # No deposition
    GOVAN = "GOVAN"  # Hewitt and Govan (1990) deposition model
    OKAWA = "OKAWA"  # Okawa et al. (2003) deposition model


class DROPDRAG(MEnum):
    CONSTANT = "CONSTANT"  # User-defined constant drag coefficient
    STOKES = "STOKES"  # Stokes regime drag model
    VISCOUS = "VISCOUS"  # Viscous regime drag model
    DISTORDED = "DISTORDED"  # Distorted droplet drag model


class DRYWAKEWIDTH(MEnum):
    EMPIRICAL = "EMPIRICAL"  # Empirical wake width model
    TWOTRACK = "TWOTRACK"  # Two-track wake width model


class ENTRAINMENT(MEnum):
    NONE = "NONE"  # No entrainment
    GOVAN = "GOVAN"  # Hewitt and Govan (1990)
    OKAWA2003 = "OKAWA2003"  # Okawa et al. (2003)
    OKAWA2004 = "OKAWA2004"  # Okawa et al. (2004)
    OKAWA2004MOD = "OKAWA2004MOD"  # Modified Okawa et al. (2004) from Adamsson and Le Corre (2011)
    OKAWAMFVAL = "OKAWAMFVAL"  # Modified Okawa et al. (2004) with Rodarte (2015) data from MFVAL test facility
    OKAWACT = "OKAWACT"  # Modified Okawa et al. (2004) based on fit from Ciancolini and Thome Correlation (2012)
    OKAWARD = "OKAWARD"  # Modified Okawa et al. (2004) based on fit for refrigerants from Rodarte (2015)
    OKAWAGEN = "OKAWAGEN"  # Generic Okawa model


class EQSTROUHAL(MEnum):
    RISO = "RISO"  # RISO dataset model (Le Corre, 2022)
    SAWAI = "SAWAI"  # SAWAI dataset model (Le Corre, 2022)
    MFVAL = "MFVAL"  # MFVAL model (in development)
    CUSTOM = "CUSTOM"  # Custom model using EQSTROUHALCOEF
    CSTFREQ = "CSTFREQ"  # Custom constant frequency using CSTWAVEFREQ


class FILMCROSSFLOW(MEnum):
    NONE = "NONE"  # no film crossflow
    FTPOTENTIAL = "FTPOTENTIAL"  # Rate of film crossflow is based on differences in film thickness


class FLUIDPROPERTIES(MEnum):
    SATURATED = "SATURATED"  # Saturated fluid properties (at system pressure)
    PSYSTEM = "PSYSTEM"  # Properties from system pressure and local phase enthalpy


class INTAREA(MEnum):
    DISPGAS2DISPLIQ = "DISPGAS2DISPLIQ"  # Transition from spherical bubbles to spherical droplets


class INTLENGTH(MEnum):
    CONSTANT = "CONSTANT"  # Constant interfacial length scale


class INTNU(MEnum):
    CONSTANT = "CONSTANT"  # Constant Nusselt number
    RANZMARSHALL = "RANZMARSHALL"  # Ranz-Marshall correlation
    RELAXATION = "RELAXATION"  # Time relaxation model


class INTTRANSH(MEnum):
    BULK = "BULK"  # Bulk phase enthalpy
    SATURATED = "SATURATED"  # Saturated phase enthalpy


class LOCRELVEL(MEnum):
    AREAMEAN = "AREAMEAN"  # Area-averaged velocity difference
    SCALED = "SCALED"  # Scaled area-averaged velocity difference
    DRIFT = "DRIFT"  # Drift velocity model
    SIMPLE = "SIMPLE"  # Simplified model for bubbly and annular flow


class MFBT(MEnum):
    NONE = "NONE"  # No MFBT transition
    CONSTANT = "CONSTANT"  # Constant deviation from saturation


class MINSTABLETHICK(MEnum):
    CHUN = "CHUN"  # Chun et. al (2002)


class MOMENTBASE(MEnum):
    ALGEBRAIC = "ALGEBRAIC"  # Simple algebraic momentum model
    EQUILIBRIUM = "EQUILIBRIUM"  # Equilibrium momentum model
    EQUILIBRIUMS = "EQUILIBRIUMS"  # Simplified force balance model (Fwall + Fvapor = 0)
    FULL = "FULL"  # Full non-equilibrium momentum model
    FULLNOP = "FULLNOP"  # Full non-equilibrium momentum model without pressure terms


class MOMENTDROP(MEnum):
    ALGEBRAIC = "ALGEBRAIC"  # Algebraic model consistent with mixture solver
    SLIP = "SLIP"  # Slip ratio model (droplet/gas velocity)
    EQUILIBRIUM = "EQUILIBRIUM"  # Equilibrium momentum model
    EQUILIBRIUMS = "EQUILIBRIUMS"  # Simple force balance model
    FULL = "FULL"  # Full non-equilibrium momentum model


class MOMENTFILM(MEnum):
    ALGEBRAIC = "ALGEBRAIC"  # Algebraic momentum model
    EQUILIBRIUM = "EQUILIBRIUM"  # Equilibrium momentum model
    EQUILIBRIUMS = "EQUILIBRIUMS"  # Simplified force balance model (Fwall + Fvapor = 0)
    FULL = "FULL"  # Full non-equilibrium momentum model


class MOMENTGAS(MEnum):
    MIXTURE = "MIXTURE"  # Gas velocity equal the mixture velocity
    SLIP = "SLIP"  # Slip ratio model (gas/liquid velocity)
    FULL = "FULL"  # Full non-equilibrium momentum model


class MOMENTLIQUID(MEnum):
    MIXTURE = "MIXTURE"  # Liquid velocity equal to mixture velocity
    SLIP = "SLIP"  # Slip ratio model (gas/liquid velocity)
    FULL = "FULL"  # Full non-equilibrium momentum model


class MOMENTWAVE(MEnum):
    ALGEBRAIC = "ALGEBRAIC"  # Algebraic momentum model
    EQUILIBRIUM = "EQUILIBRIUM"  # Equilibrium momentum model
    FULL = "FULL"  # Full non-equilibrium momentum model


class MRMTIMEINT(MEnum):
    EULER = "EULER"  # Backward Euler
    EXPONENTIAL = "EXPONENTIAL"  # Exponential


class NEARWALLH(MEnum):
    RATIO = "RATIO"  # Constant ratio model
    FILM = "FILM"  # Mass flux-dependent input for annular two-phase flow


class NEARWALLRELAX(MEnum):
    QUALITY = "QUALITY"  # Relaxation time function of equilibrium quality
    VOID = "VOID"  # Relaxation time based on phase volumetric fraction
    FILM = "FILM"  # Relaxation time for annular two-phase flow simulations


class OAF(MEnum):
    WALLIS = "WALLIS"  # Full Wallis correlation (1969)
    WALLIS_SIMP = "WALLIS_SIMP"  # Simplified Wallis correlation
    LEVITAN = "LEVITAN"  # Levitan correlation


class OAFENTRAINED(MEnum):
    RATIO = "RATIO"  # Ratio model (drop/liquid mass flow rates)
    EQUILIBRIUM = "EQUILIBRIUM"  # Equilibrium model (Ment = Mdep)


class OAFFILMSPLIT(MEnum):
    RATIO = "RATIO"  # Ratio model (base/film mass flow rates)
    EQUILIBRIUM = "EQUILIBRIUM"  # Equilibrium model (Film thickness = Equilibrium film thickness)


class OBSSHAPE(MEnum):
    CIRCLE = "CIRCLE"
    TRIANGLE = "TRIANGLE"
    DIAMOND = "DIAMOND"
    SQUARE = "SQUARE"
    CUSTOM = "CUSTOM"


class OBSWSPLIT(MEnum):
    COEFFICIENT = "COEFFICIENT"  # Film mass division is a user defined coefficient
    BASEFILM = "BASEFILM"  # Basefilm travels into wake model


class SCBOIL(MEnum):
    NONE = "NONE"


class SOLVER(MEnum):
    MIXTURE = "MIXTURE"
    TWOFLUID = "TWOFLUID"
    THREEFIELD = "THREEFIELD"
    FOURFIELD = "FOURFIELD"
    OBSTRUCTION = "OBSTRUCTION"

    def solverPath(self):
        return {"MIXTURE": "Mixture.MixtureSolver", "TWOFLUID": "TwoFluid.TwoFluidSolver",
                "THREEFIELD": "ThreeField.ThreeFieldSolver", "FOURFIELD": "FourField.FourFieldSolver",
                "OBSTRUCTION": "Obstruction.ObstructionSolver"}[self.name]


class SPHTM(MEnum):
    DITTUSBOELTER = "DITTUSBOELTER"  # Dittus-Boelter model for heating
    DITTUSBOELTERGEN = "DITTUSBOELTERGEN"  # Generalized Dittus-Boelter model
    SIEDERTATE = "SIEDERTATE"  # Sieder-Tate model
    GNIELINSKI = "GNIELINSKI"  # Gnielinski model


class SPMTM(MEnum):
    BLASIUS = "BLASIUS"  # Blasius model


class THERMALNONEQ(MEnum):
    EQUILIBRIUM = "EQUILIBRIUM"  # Equilibrium model (X = max(0,XEQ))
    SAHAZUBER = "SAHAZUBER"  # Saha-Zuber subcooled boiling model
    EPRI = "EPRI"  # EPRI subcooled boiling model
    MRM = "MRM"  # Mixture Relaxation Model (subcooled boiling & post-CHF)


class THERMALRELAX(MEnum):
    FOURIERX = "FOURIERX"  # Fourier number function of equilibrium quality
    TIMEX = "TIMEX"  # Relaxation time function of equilibrium quality
    VOID = "VOID"  # Fourier number correlation function of phase volumetric fraction and dispersed phase length scale
    HOMOGENEOUS = "HOMOGENEOUS"  # Homogeneous model
    FOURIER = "FOURIER"  # Fourier number correlation


class THINFILMFRIC(MEnum):
    LAMINAR = "LAMINAR"  # Laminar thin film friction model
    TURBULENT = "TURBULENT"  # Turbulent thin film friction model
    TRANSITION = "TRANSITION"  # User defined transition from laminar to turbulent thin film friction models
    TRACE = "TRACE"  # Wall friction model for annular flows utilized in TRACE


class TPFM(MEnum):
    HOMOGENEOUS = "HOMOGENEOUS"  # Homogeneous flow model
    SLIP = "SLIP"  # Slip flow model
    EPRI = "EPRI"  # EPRI empirical model


class TPHTM(MEnum):
    THOM = "THOM"  # Thom model


class TPKM(MEnum):
    HOMOGENEOUS = "HOMOGENEOUS"  # Homogeneous model
    SLIP = "SLIP"  # Slip flow model
    ROMIE = "ROMIE"  # Romie model


class VAPORFRIC(MEnum):
    CONSTANT = "CONSTANT"  # Constant friction coefficient
    WALLIS = "WALLIS"  # Wallis model (based on void fraction)
    WALLISTHICK = "WALLISTHICK"  # Wallis model (based on film thickness)
    SMOOTH = "SMOOTH"  # Karman-Nikrudase model for smooth pipe friction factor
    SOLVER_DEPENDENT = "SOLVER_DEPENDENT"  # Solver-dependent model selection


class VELPROFILE(MEnum):
    NUSSELT = "NUSSELT"  # Nusselt velocity profile
    LINEAR = "LINEAR"  # Linear velocity profile
    UNIFORM = "UNIFORM"  # Uniform velocity profile


class VOID(MEnum):
    HOMOGENEOUS = "HOMOGENEOUS"  # Homogeneous flow model (vapor velocity = liquid velocity)
    SLIP = "SLIP"  # Slip flow model (gas/liquid velocity ratio)
    BESTION = "BESTION"  # Bestion drift-flux model
    EPRI = "EPRI"  # EPRI drift-flux model


class WAKEWIDTH(MEnum):
    OBSWIDTH = "OBSWIDTH"  # Wake width is equal to obs projected perimeter
    LARGEOBS = "LARGEOBS"  # MFVAL large obstruction wake width closure model


class WALLSHAPE(MEnum):
    PLANAR = "PLANAR"  # Wall has planar geometry


class WAVEBASEINT(MEnum):
    VAPORSHEAR = "VAPORSHEAR"  # Vapor shear across wave area (Le Corre 2022, eq 46)
    VAPORSHEARDROPMASS = "VAPORSHEARDROPMASS"  # Add drop deposition momentum transfer for thin film consistency


class WAVEFREQUENCY(MEnum):
    EQUILIBRIUM = "EQUILIBRIUM"  # Equilibrium model (instantaneous wave number density adjustment)
    RELAXATION = "RELAXATION"  # Time relaxation model
