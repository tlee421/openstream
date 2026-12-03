classdef VAPORFRIC
    %VAPORFRIC Enumeration of vapor to film interfacial friction models
    %
    % This class defines the available :attr:`Inputs.Model.VAPORFRIC` models
    % for calculating the vapor-to-film interfacial friction coefficient used
    % by the three-field and four-field solvers.
    %
    % Models:
    %
    % - CONSTANT          — Uses a fixed, friction coefficient using user-defined :attr:`Inputs.Model.VAPORFRICCST`
    % - WALLIS            — Wallis model based on void fraction (:cite:t:`wallis1969`), base factor :attr:`Inputs.Model.VAPORFRICCST` (default 0.005).
    % - WALLISTHICK       — Wallis model based on film thickness (:cite:t:`ADAMSSON20112843`, Equation 35), base factor :attr:`Inputs.Model.VAPORFRICCST`.
    % - SMOOTH            — Smooth-pipe vapor friction factor (Haaland approximation of the Colebrook equation, vapor Reynolds number).
    % - WALLISSMOOTH      — WALLIS with the SMOOTH friction factor as base factor instead of VAPORFRICCST.
    % - WALLISTHICKSMOOTH — WALLISTHICK with the SMOOTH friction factor as base factor instead of VAPORFRICCST.
    % - SOLVER_DEPENDENT  — Friction model determined by the solver configuration.

    enumeration
        CONSTANT             % Constant friction coefficient
        WALLIS               % Wallis model (based on void fraction)
        WALLISTHICK          % Wallis model (based on film thickness)
        SMOOTH               % Haaland smooth pipe friction factor
        WALLISSMOOTH         % Wallis model (void fraction) with the smooth pipe friction factor as base
        WALLISTHICKSMOOTH    % Wallis model (film thickness) with the smooth pipe friction factor as base
        SOLVER_DEPENDENT     % Solver-dependent model selection
    end
end
