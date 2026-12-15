classdef (Abstract) AbstractFilm < Solvers.AbstractField
    %ABSTRACTFILM Base class for liquid film models in three- and four-field solvers
    %
    % This abstract class defines shared methods and properties for liquid film modeling.
    % It includes calculations for film thickness, entrainment, shear forces, and velocity models.
    % Specific entrainment models (e.g., Okawa, Govan) and friction models are implemented.

    properties (SetAccess={?Solvers.AbstractField,?Solvers.AbstractSolver})

        DZ           (1,1) double  {mustBeNumeric}                         =0      % Axial step size [m]
        inputSet                   {isa(inputSet,'Inputs.InputSet')}               % :class:`Inputs.InputSet` object containing geometry, model, and boundary conditions
        fluid                      {isa(fluid,'Inputs.FluidProperties')}           % :class:`Inputs.FluidProperties` object containing fluid thermophysical properties
        mix          (1,1)         {isa(mix, 'Solvers.Mixture.Mixture')}   = NaN   % :class:`Solvers.Mixture.Mixture` object of the mixture solver
    end


    methods

        function absfilm = AbstractFilm(inputSet, fluid)
            %AbstractFilm Constructor for AbstractFilm class
            %
            % Initializes :class:`Inputs.InputSet` and :class:`Inputs.FluidProperties`

            if nargin > 0
                % Store inputSet as object property
                absfilm.inputSet = inputSet;
                absfilm.fluid  = fluid;
            end

            % Overload copyable properties
            %mix.flowProperties = {'W','U','H'};
        end

        function wl = WL(absfilm,zIdx)
            %WL Film mass flow rate per unit perimeter [kg/s/m]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            perim  = absfilm.inputSet.geometry.PERIM;                      % [m] Perimeter

            wl = absfilm.W(zIdx,:)./perim;
        end

        function thick = THICK(absfilm,zIdx)
            %THICK Film thickness [m]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            rhof  = absfilm.fluid.RHOF;                                    % [kg/m^3] Saturated liquid density

            thick = absfilm.WL(zIdx)./absfilm.U(zIdx,:)./rhof;
        end

        function thickHH = THICKHH(absfilm, zIdx)
            %THICKHH Film thickness according to Henstock and Hanratty 1976
            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end
            RE = max(absfilm.RE(zIdx), 1E-6);                              % Film Reynolds Number
            tau_w = abs(absfilm.FWALL(zIdx));                              % [Pa] Film wall shear stress
            tau_i = abs(absfilm.FVAPOR(zIdx));                             % [Pa] Film interfacial shear stress
            rhof  = absfilm.fluid.RHOF;                                    % [kg/m^3] Saturated liquid density
            mu_f = absfilm.fluid.MUF;                                      % [Pa*s] Saturated liquid viscosity
            nu_f = mu_f / rhof;                                            % [m^2/s] Saturated liquid kinematic viscosity

            tau_c = (1/3) * tau_w + (2/3) * tau_i;                         % Representative fluid shear stress
            u_l_star = sqrt(tau_c/rhof);                                   % Film friction velocity
            delta_plus =((0.707 * RE.^0.5).^2.5 + (0.0379*RE.^0.9).^2.5).^0.4;% Film thickness in inner coordinates according to H&H
            thickHH = delta_plus*nu_f./u_l_star;                            % Film thickness 
        end

        function re = RE(absfilm,zIdx)
            %RE Film Reynolds number [-]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            muf   = absfilm.fluid.MUF;                                     % [kg/m^3] Saturated liquid viscosity

            re = abs(4.*absfilm.WL(zIdx)./muf);
        end

        function ment = MENT(absfilm,zIdx)
            %MENT Film entrainment mass flux [kg/m^2/s]
            % 
            % Based on selected :attr:`Inputs.Model.ENTRAINMENT` model.

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            model = absfilm.inputSet.model;

            Wf = absfilm.W(zIdx,:);
            negfilm = find(Wf<0);
            Wf = abs(Wf);

            switch model.ENTRAINMENT
                case InputEnums.ENTRAINMENT.NONE
                    % Suppress film entrainment
                    ment = zeros(size(Wf));                                % [kg/m^2/s] (nz x nwall)

                case InputEnums.ENTRAINMENT.GOVAN
                    % Govan & Hewitt film entrainment model
                    vapor = absfilm.mix.vapor;
                    rhof  = absfilm.fluid.RHOF;                            % [kg/m^3] Saturated liquid density
                    rhog  = absfilm.fluid.RHOG;                            % [kg/m^3] Saturated vapor density
                    muf   = absfilm.fluid.MUF;                             % [kg/m^3] Saturated liquid viscosity
                    mug   = absfilm.fluid.MUG;                             % [kg/m^3] Saturated vapor viscosity
                    sig   = absfilm.fluid.SIGMA;                           % [N/m] Surface tension
                    hdiam = absfilm.inputSet.geometry.HDIAM;               % [m] Hydraulic diameter
                    area  = absfilm.inputSet.geometry.AREA;                % [m^2] Coolant area
                    perim = absfilm.inputSet.geometry.PERIM;               % [m^2] Coolant area

                    k = 5.75e-5; n1 = 0.316; n2 = 0.632;                   % Model constants
                    Wfc = muf.*exp(5.8504+0.4249*mug/muf*sqrt(rhof/rhog)).*perim./4; % [kg/s] Critical film flow rate
                    ment = k*((Wf./perim-Wfc./perim).^2*16/(rhof*sig*hdiam)).^n1.*(rhof/rhog)^n2.*vapor.W(zIdx)./area; % [kg/m^2/s] Entrainment mass flux
                    ment(Wf<=Wfc) = 0;                                     % Set to 0 below critical film flowrate

                case InputEnums.ENTRAINMENT.OKAWA2003
                    % Okawa et al. 2003 film entrainment model
                    coefs = [320 0.111 4.79E-4 1];
                    ment  = absfilm.OKAWAMENT(zIdx, coefs);

                case InputEnums.ENTRAINMENT.OKAWA2004
                    % Okawa et al. 2004 film entrainment model
                    coefs = [320 0 0.0310 2.3 0.0675 1.2 0.2950 0.5];
                    ment  = absfilm.OKAWAMENT(zIdx, coefs);

                case InputEnums.ENTRAINMENT.OKAWA2004MOD
                    % Modified Okawa et al. (2004) from Adamsson and Le Corre (2011)
                    coefs = [320 0 0.0310 2.3 0.0675 1.2];
                    ment  = absfilm.OKAWAMENT(zIdx, coefs);

                case InputEnums.ENTRAINMENT.OKAWAMFVAL
                    % Modified Okawa et al. (2004) with Rodarte (2015) data for MFVAL test facility
                    coefs = [320 0 0.0310 2.3 0.0387 0.39];
                    ment  = absfilm.OKAWAMENT(zIdx, coefs);
                
                case InputEnums.ENTRAINMENT.OKAWACT
                    % Modified Okawa et al. (2004) based on fit from Ciancolini and
                    % Thome Correlation (2012)
                    coefs = [320 0 0.0310 2.3 0.0386 0.908];
                    ment  = absfilm.OKAWAMENT(zIdx, coefs);

                case InputEnums.ENTRAINMENT.OKAWARD
                    % Modified Okawa et al. (2004) based on fit for
                    % refrigerants from Rodarte (2015)
                    coefs = [320 0 0.0310 2.3 0.0319 0.8496];
                    ment  = absfilm.OKAWAMENT(zIdx, coefs);
                    
                case InputEnums.ENTRAINMENT.OKAWAGEN
                    % Generic Okawa model
                    coefs = model.OKAWACOEFS;
                    ment  = absfilm.OKAWAMENT(zIdx, coefs);
            end

            ment(negfilm)=-ment(negfilm);
            ment = -absfilm.mix.AFDISTR(0,ment,zIdx);                      % [kg/m^2/s] Entrainment mass flux, in annular flow region only
        end

        function Mexch = MEXCH(absfilm, zIdx)
            %MEXCH  Net circumferential film-crossflow mass flux per wall [kg/(s*m^2)]
            %   Nets the raw per-partner rates from CROSSFLOWW (in minus out) and
            %   divides by wall n's own perimeter
        
            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end
            geom       = absfilm.inputSet.geometry;
            n_wall     = geom.NWALL;
            nz         = length(zIdx);
            exch_table = geom.FILMEXCHANGES();
            crosFlowData  = absfilm.CROSSFLOWW(zIdx);
        
            Mexch = zeros(nz, n_wall);
        
            for wallIdx = 1:n_wall
                partners = crosFlowData(wallIdx).partners;
                netFlow  = sum(crosFlowData(wallIdx).crossFlows_in, 2);   % total in, per-length
        
                for k = 1:numel(partners)
                    p = partners(k);
                    % this wall's outflow to p = the rate FROM this wall INTO p,
                    % which lives in partner p's own crossflows_in column for "wallIdx"
                    selfIdxInPartner = find(crosFlowData(p).partners == wallIdx, 1);
                    netFlow = netFlow - crosFlowData(p).crossFlows_in(:, selfIdxInPartner);
                end
        
                Mexch(:, wallIdx) = netFlow ./ exch_table.perimeter(wallIdx);
            end
        end

        function crossflowWs = CROSSFLOWW(absfilm, zIdx)
            %CROSSFLOWW  Pairwise film-crossflow rates, per-partner and un-netted.
            %   Returns a struct array indexed by wall, each with:
            %     .wallIdx   - this wall's index
            %     .partners  - neighbor wall indices (matches exch_table)
            %     .crossFlows_in  - [nz x numPartners], rate FROM each partner INTO this wall [kg/(s*m)]
        
            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end
            nz     = length(zIdx);
            model  = absfilm.inputSet.model;
            geom   = absfilm.inputSet.geometry;
            n_wall = geom.NWALL;
        
            exch_table = geom.FILMEXCHANGES();
            crossflowWs = struct('wallIdx', {}, 'partners', {}, 'crossFlows_in', {});
        
            switch model.FILMCROSSFLOW
                case InputEnums.FILMCROSSFLOW.NONE
                    for wallIdx = 1:n_wall
                        partners = exch_table.partners{wallIdx};
                        if isstring(partners) || ischar(partners)
                            partners = [];
                        end
                        crossflowWs(wallIdx).wallIdx  = wallIdx;
                        crossflowWs(wallIdx).partners = partners;
                        crossflowWs(wallIdx).crossFlows_in = zeros(nz, numel(partners));
                    end
        
                case InputEnums.FILMCROSSFLOW.FTPOTENTIAL
                    thick = abs(absfilm.THICK(zIdx));    % [m], nz x n_wall
                    C = 0.5;                             % [kg/(s*m^2)] rate coefficient
        
                    for wallIdx = 1:n_wall
                        partners = exch_table.partners{wallIdx};
                        if isstring(partners) || ischar(partners)
                            partners = [];
                        end
        
                        thick_wall = thick(:, wallIdx);
                        crossflow_in = zeros(nz, numel(partners));
        
                        for k = 1:numel(partners)
                            p = partners(k);
                            dthick = thick(:,p) - thick_wall;         % partner - wall
                            crossflow_in(:,k) = max(C*dthick, 0);     % rate FROM p INTO wall
                        end
        
                        crossflowWs(wallIdx).wallIdx  = wallIdx;
                        crossflowWs(wallIdx).partners = partners;
                        crossflowWs(wallIdx).crossFlows_in = crossflow_in;
                    end
            end
        end

        function Mtot = MTOT(absfilm,drop,zIdx)
            %MTOT Total film mass transfer [kg/m^2/s]

            if nargin < 3, zIdx = (1:absfilm(1).NZ).'; end

            Mtot  = absfilm.MEVAP(zIdx,:)+absfilm.MENT(zIdx)+drop.MDEP(zIdx)+absfilm.MEXCH(zIdx);
            
        end

        function Cw = CW(absfilm,zIdx)
            %CW Film wall friction factor [-]
            %
            % Based on selected :attr:`Inputs.Model.THINFILMFRIC` model.

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            model = absfilm.inputSet.model;
            C = 0.005;                                                     % [-]  Wall Friction constant
            Re_transition = model.RETRANSITION;                            % [-]  Reynolds number at which transition to turbulence is assumed
            f_w_lam = model.FWLAM;                                         % Factor in numerator in laminar wall friction calculation
            RE = max(absfilm.RE(zIdx), 1E-6);                              % [-] Film Reynolds number
            

            switch model.THINFILMFRIC
                case InputEnums.THINFILMFRIC.TURBULENT
                    %
                    Cw = absfilm.CW_TURB_CALC(zIdx, C);                    % Call private method

                case InputEnums.THINFILMFRIC.LAMINAR
                    %
                    Cw = absfilm.CW_LAM_CALC(zIdx, C);                     % Call private method

                case InputEnums.THINFILMFRIC.TRANSITION
                    % Per node and wall: laminar below Re_transition
                    Cw = (3.6 * log10(6.9./RE)).^(-2);                      % Colebrook equation for turbulent wall friction factor
                    laminar = RE < Re_transition;
                    Cw(laminar) = f_w_lam./RE(laminar);                    % Laminar wall friction factor
                case InputEnums.THINFILMFRIC.TRACE
                    f_lam = f_w_lam./RE;                                   %Laminar wall friction factor for pipe flow
                    f_turb = (3.6 * log10(6.9./RE)).^(-2);                 %Turbulent friction factor for a smooth pipe according to Haalands approximation of the Colebrook equation:
                                                                           %S.E. Haaland, "Simple and Explicit Formulas for the Friction Factor in Turbulent Pipe Flow," J. Fluids Eng., 105, 89-90, 1983.
                    
                    mask = RE > 100;                                       %For RE<100 the TRACE model diverges from CW=16/RE so use CW=16/RE directly for small RE
                    Cw = f_lam;
                    Cw(mask) = (f_lam(mask).^3 + f_turb(mask).^3).^(1/3); %TRACE model for annular flow friction factor. 
                   
            end

            Cw  = absfilm.mix.AFDISTR(C,Cw,zIdx);
        end

        function Fwall = FWALL(absfilm,zIdx)
            %FWALL Film wall shear stress [N/m^2]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            U = absfilm.U(zIdx,:);
            Fwall  = -0.5.*absfilm.CW(zIdx).*absfilm.fluid.RHOF.*U.*abs(U);  % opposes the film velocity
        end

        function Uwall = UWALL(absfilm,zIdx)
            %UWALL Film wall friction velocity [m/s]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            rho_ls = absfilm.fluid.RHOF;                                   % [kg/m^3] Saturated liquid density

            Uwall  = (abs(absfilm.FWALL(zIdx))./rho_ls).^0.5;
        end

        function thick = YPLUS2THICK(absfilm, yplus, zIdx)
            %YPLUS2THICK Thickness based on wall unit value [m]
            %Uses film velocity as friction velocity

            if nargin < 3, zIdx = (1:absfilm(1).NZ).'; end

            rho_ls = absfilm.fluid.RHOF;                                   % Saturated liquid mass density
            mu_ls = absfilm.fluid.MUF;                                     % Saturated liquid viscosity
            nu_ls = mu_ls./rho_ls;                                         % Saturated liquid kinematic viscosity

            thick = yplus./absfilm.UWALL(zIdx).*nu_ls;                     % Converted thickness [m]
        end

        function thick = YPLUSTHICKTAUW(absfilm, yplus, zIdx)
            %YPLUSTHICKTAUW Thickness based on wall unit value [m]
            % Uses the wall shear stress based friction velocity

            if nargin < 3, zIdx = (1:absfilm(1).NZ).'; end

            rho_ls = absfilm.fluid.RHOF;                                   % Saturated liquid mass density
            mu_ls = absfilm.fluid.MUF;                                     % Saturated liquid viscosity
            nu_ls = mu_ls./rho_ls;                                         % Saturated liquid kinematic viscosity
            tau_w = abs(absfilm.FWALL(zIdx));                              % Wall sheat stress
            u_star = (tau_w/rho_ls).^(0.5);                                % Friction velocity

            thick = yplus./u_star.*nu_ls;                                  % Converted thickness [m]
        end

        function Cv = CV(absfilm,zIdx)
            %CV Film/vapor interfacial friction factor [-]
            %
            % Based on selected :attr:`Inputs.Model.VAPORFRIC` model.

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            model = absfilm.inputSet.model;
            nwall = absfilm.inputSet.geometry.NWALL;                       % Number of walls
            nz = numel(zIdx);

            % Base friction factor of the Wallis models: the constant
            % VAPORFRICCST, or the smooth-pipe vapor friction factor for
            % the *SMOOTH variants
            switch model.VAPORFRIC
                case {InputEnums.VAPORFRIC.CONSTANT, InputEnums.VAPORFRIC.WALLIS, InputEnums.VAPORFRIC.WALLISTHICK}
                    C = model.VAPORFRICCST;                                % [-] Friction constant
                case {InputEnums.VAPORFRIC.SMOOTH, InputEnums.VAPORFRIC.WALLISSMOOTH, InputEnums.VAPORFRIC.WALLISTHICKSMOOTH}
                    Re_vap = absfilm.mix.vapor.RE(zIdx);                   %Vapor Reynolds Number
                    C = (3.6 * log10(6.9./Re_vap)).^(-2);                  %Turbulent friction factor for a smooth pipe according to Haalands approximation of the Colebrook equation:
                                                                           %S.E. Haaland, "Simple and Explicit Formulas for the Friction Factor in Turbulent Pipe Flow," J. Fluids Eng., 105, 89-90, 1983.
                otherwise
                    error('AbstractFilm:CV', 'VAPORFRIC %s is not resolved; use applySolverDependentProps.', string(model.VAPORFRIC));
            end

            switch model.VAPORFRIC
                case InputEnums.VAPORFRIC.CONSTANT
                    %
                    Cv = repmat(C,nz,nwall);                               % [-]

                case {InputEnums.VAPORFRIC.WALLIS, InputEnums.VAPORFRIC.WALLISSMOOTH}
                    %
                    vf = absfilm.mix.vapor.VF(zIdx);                       % [-]
                    Cv = C.*(1+75.*(1-vf));                                % [-]
                    Cv = repmat(Cv,1,nwall);                               % [-]

                case {InputEnums.VAPORFRIC.WALLISTHICK, InputEnums.VAPORFRIC.WALLISTHICKSMOOTH}
                    %
                    thick = abs(absfilm.THICK(zIdx));                      % [m] Film thickness
                    Cv = absfilm.CV_WALLISTHICK_CALC(thick,C);             % Call private method

                case InputEnums.VAPORFRIC.SMOOTH
                    Cv = repmat(C,1,nwall);                                % [-]
            end

            Cv  = absfilm.mix.AFDISTR(0,Cv,zIdx);                          % [-]
        end

        function Fvapor = FVAPOR(absfilm,zIdx)
            %FVAPOR Vapor shear stress on film [N/m^2]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            UVAP = absfilm.mix.vapor.U(zIdx);                              % [m/s] Vapor velocity

            dU = UVAP-absfilm.U(zIdx,:);                                   % [m/s] Vapor velocity relative to the film
            Fvapor = 0.5.*absfilm.CV(zIdx).*absfilm.fluid.RHOG.*dU.*abs(dU); % [N/m^2] in the direction of the relative vapor velocity
        end

        function Fbuoy = FBUOY(absfilm,zIdx)
            %FBUOY Film buoyancy force [N/m^2]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            thick = abs(absfilm.THICK(zIdx));                              % [m] Film thickness
            DPDZ = absfilm.mix.DP.Tot(zIdx)/absfilm.DZ;                    % [Pa/m] Pressure gradient

            Fbuoy = thick.*(DPDZ);                                         % [N/m^2]

            Fbuoy = absfilm.mix.AFDISTR(0,Fbuoy,zIdx);
        end

        function Fgrav = FGRAV(absfilm,zIdx)
            %FGRAV Gravitational force on film [N/m^2]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            geom = absfilm.inputSet.geometry;
            model = absfilm.inputSet.model;
            thick = abs(absfilm.THICK(zIdx));                              % [m] Film thickness

            Fgrav = -thick.*(model.G*cos(geom.ANGLE*pi/180)*absfilm.fluid.RHOF); % [N/m^2]

            Fgrav = absfilm.mix.AFDISTR(0,Fgrav,zIdx);
        end

        function Fdep = FDEP(absfilm,drop,zIdx)
            %FDEP Drop deposition shear force [N/m^2]

            if nargin < 3, zIdx = (1:absfilm(1).NZ).'; end

            dep  = drop.MDEP(zIdx);                                        % [kg/m^2/s] Drop deposition mass flux

            Fdep = (drop.U(zIdx)-absfilm.U(zIdx,:)).*dep;                  % [N/m^2]

            Fdep = absfilm.mix.AFDISTR(0,Fdep,zIdx);
        end

        function Fexch = FEXCH(absfilm, zIdx)
            %FEXCH  Net film crossflow momentum force per unit wall area [N/m^2]
            %   Implements the crossflow "thrust" terms: mass exchanged
            %   with a neighbor carries that neighbor's velocity, so the force on
            %   wall n's film scales with the relative velocity difference.
        
            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end
            geom       = absfilm.inputSet.geometry;
            n_wall     = geom.NWALL;
            nz         = length(zIdx);
            exch_table = geom.FILMEXCHANGES();
            crossFlowData  = absfilm.CROSSFLOWW(zIdx);
            uf         = absfilm.U(zIdx,:);   % [m/s], nz x n_wall, film velocity per wall
            
        
            Fexch = zeros(nz, n_wall);
        
            for wallIdx = 1:n_wall
                partners = crossFlowData(wallIdx).partners;
                crossFlows_in = crossFlowData(wallIdx).crossFlows_in;   % rate FROM each partner INTO this wall
                Pn = exch_table.perimeter(wallIdx);
        
                thrust = zeros(nz,1);
                for k = 1:numel(partners)
                    p = partners(k);
                    dU = uf(:,p) - uf(:,wallIdx);          % relative velocity: neighbor minus self
                    thrust = thrust + (crossFlows_in(:,k) ./ Pn) .* dU;
                end
        
                Fexch(:, wallIdx) = thrust;
            end
        end

        function Ftot = FTOT(absfilm,drop,zIdx)
            %FTOT Total film forces per unit wall area [N/m^2]

            if nargin < 3, zIdx = (1:absfilm(1).NZ).'; end

            Ftot  = absfilm.FWALL(zIdx)+absfilm.FVAPOR(zIdx)+absfilm.FBUOY(zIdx)+...
            absfilm.FGRAV(zIdx)+absfilm.FDEP(drop,zIdx) + absfilm.FEXCH(zIdx);  % [N/m^2]
        end

        function Fff = Fff(absfilm,zIdx)
            %FTOT Total forces per unit area for falling film situation [N/m^2]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            Fff  = absfilm.FWALL(zIdx) - absfilm.FGRAV(zIdx);  % [N/m^2]
        end

        function Ualgebr = UALGEBR(absfilm,zIdx)
            %UALGEBR Film velocity using simple algebraic model [m/s]
            %
            % From :cite:t:`ADAMSSON2014316` (eq. 21 or 23).

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            TAUW  = absfilm.mix.TAUW(zIdx);                                % [Pa] Wall shear stress
            Cw = absfilm.CW(zIdx);

            Ualgebr = sqrt((2*TAUW/absfilm.fluid.RHOF)./Cw);               % [m/s]

            Ualgebr  = absfilm.mix.AFDISTR(absfilm.mix.liquid.U(zIdx),Ualgebr,zIdx);
        end

        function Uequil = UEQUILS(absfilm,zIdx)
            %UEQUILS Film velocity assuming equilibrium between wall and vapor
            % shear  [m/s]

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            options = absfilm.inputSet.options;

            iter(1).U = absfilm.U(zIdx,:);
            iter(1).Ftot = absfilm.FVAPOR(zIdx)+absfilm.FWALL(zIdx);

            iter(2).U = iter(1).U+0.1;
            absfilm.U(zIdx,:)=iter(2).U;
            iter(2).Ftot = absfilm.FVAPOR(zIdx)+absfilm.FWALL(zIdx);

            eps = 1.0;
            for k = 3:options.UFEQUILMAXITER
                Uiter = iter(k-2).U-iter(k-2).Ftot.*(iter(k-1).U-iter(k-2).U)./(iter(k-1).Ftot-iter(k-2).Ftot);
                iter(k).U = (1-eps).*iter(k-1).U+eps.*Uiter;
                absfilm.U(zIdx,:)=iter(k).U;
                iter(k).Ftot = absfilm.FVAPOR(zIdx)+absfilm.FWALL(zIdx);
                err = max(abs(iter(k).Ftot),[],'all');
                if err < options.UFEQUILTOL, break; end
            end
            if err > options.UFEQUILTOL
                fprintf('%s UEQUILS model : not converged -> err=%0.4f\n',class(absfilm), err);
            end

            Uequil = absfilm.mix.AFDISTR(absfilm.mix.liquid.U(zIdx),absfilm.U(zIdx,:),zIdx);
        end

        function Uequil = UEQUIL(absfilm,drop,zIdx)
            %UEQUIL Film velocity using full force equilibrium model [m/s]

            if nargin < 3, zIdx = (1:absfilm(1).NZ).'; end

            options = absfilm.inputSet.options;

            iter(1).U = absfilm.U(zIdx,:);
            iter(1).Ftot = absfilm.FTOT(drop,zIdx);

            iter(2).U = iter(1).U+0.1;
            absfilm.U(zIdx,:)=iter(2).U;
            iter(2).Ftot = absfilm.FTOT(drop,zIdx);

            eps = 1.0;
            for k = 3:options.UFEQUILMAXITER
                Uiter = iter(k-2).U-iter(k-2).Ftot.*(iter(k-1).U-iter(k-2).U)./(iter(k-1).Ftot-iter(k-2).Ftot);
                iter(k).U = (1-eps).*iter(k-1).U+eps.*Uiter;
                absfilm.U(zIdx,:)=iter(k).U;
                iter(k).Ftot = absfilm.FTOT(drop,zIdx);
                err = max(abs(iter(k).Ftot),[],'all');
                if err < options.UFEQUILTOL, break; end
            end
            if err > options.UFEQUILTOL
                fprintf('%s UEQUIL model : not converged -> err=%0.4f\n',class(absfilm), err);
            end

            Uequil = absfilm.mix.AFDISTR(absfilm.mix.liquid.U(zIdx),absfilm.U(zIdx,:),zIdx);
        end

        function X = X(absfilm,zIdx)
            %X Vapor quality in the near-wall region [-]
            %
            % Vapor quality in the near-wall region, considering only the
            % film for the liquid phase. The near-wall region is defined in
            % the mixture solver.
            %
            % Inputs:
            %
            % - absfilm  — :class:`Solvers.AbstractFilm` object
            % - zIdx    — Axial indices to evaluate (optional)

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            X = 1-absfilm.W(zIdx,:)./absfilm.mix.NEARWALL.W(zIdx,:);
        end

        function stableThick = STABLETHICK(absfilm, zIdx)
            % Minimum stable base film thickness [m]
            %
            % Computes the minimum thickness a stable film will exist at 
            % before fracturing into rivulets

            model = absfilm.inputSet.model;

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            switch model.MINSTABLETHICK
                case InputEnums.MINSTABLETHICK.CHUN
                    hflux = absfilm.HFLUX(zIdx,:);      % [W/m^2] wall heat flux 
                    hfg = absfilm.fluid.HFG;                               % [J/kg] latent heat of vaporization
                    v_f = 1/ (absfilm.fluid.RHOF);                         % [m^3/kg] specific volume of liquid phase
                    v_g = 1/ (absfilm.fluid.RHOG);                         % [m^3 /kg] specific volume of vapor phase
                    v_fg = v_g - v_f ;                                     % [m^3 /kg] specific volume difference between vapor and liquid phases
                    mu_f = absfilm.fluid.MUF;                              % [Pa*s] viscosity of liquid phase
                    mu_g = absfilm.fluid.MUG;                              % [Pa*s] viscosity of vapor phase
                    sigma = absfilm.fluid.SIGMA;                           % [N/m] Surface tension 
                    G = absfilm.mix.liquid.MFLUX(zIdx);                    % [kg/m^2] film mass flux 

                    stableThick = (hflux./(hfg*G)).^0.35 * v_fg*mu_f^2/sigma * 10^(8.8*(mu_g/mu_f)^0.617); %minimum stable film thickness

            end  
        end

        function htc = HTC(absfilm, zIdx)
            %HTC Heat transfer coefficient (W/m^2-K) 
            %
            % Computes the heat transfer coefficient for wet and dry films

            if nargin < 2, zIdx = (1:absfilm(1).NZ).'; end

            model = absfilm.inputSet.model;
            nwall = absfilm.inputSet.geometry.NWALL;                       % Number of walls

            PR_film = absfilm.fluid.PRANDTLF;                              % [-] Prandtl number for liquid film
            k_film = absfilm.fluid.KF;                                     % [W/m-k] thermal conductivity of saturated liquid
            k_vapor = absfilm.fluid.KG;                                    % [W/m-k] thermal conductivity of saturated vapor
            nu_vap = absfilm.mix.vapor.NU([], zIdx);                       % [-] Nusselt number of the vapor phase at zIdx
            D_h = absfilm.inputSet.geometry.HDIAM;                         % [m] hydraulic diameter of flow channel

            yplus = model.BASEYPLUS;                                       % [-] y-plus value base film is assumed to end at
            baseThick = absfilm.YPLUSTHICKTAUW(yplus, zIdx);               % [m] thickness of the basefilm
            %thermThick = baseThick/(PR_film^(1/3));                       % [m] thermal boundary layer thickness
            thick = absfilm.THICK(zIdx);                                   % [m] film thickness
            minstableThick = absfilm.STABLETHICK(zIdx);                    % [m] minimum stable film thickness

            % One vapor Nusselt number column per film wall
            if size(nu_vap,2) ~= nwall, nu_vap = repmat(nu_vap(:,1), 1, nwall); end
            nu_vap_wall = nu_vap;                                          % [zIdx x nwall]
            
            % Pre-allocate htc
            htc = zeros(length(zIdx), nwall);                              % [zIdx x nwall]
            
            % Boolean masks for each regime (element-wise, covers every [z, wall] pair)
            mask_dry    = (thick < minstableThick) | (thick == 0);         % film too thin or absent
            mask_base   = ~mask_dry & (baseThick <= thick);              % base film thinner than film
            mask_thin   = ~mask_dry & (thick < baseThick);                 % film thinner than base film
            
            % Apply HTC formula for each regime
            htc(mask_dry)  = nu_vap_wall(mask_dry)  .* (k_vapor / D_h);    % [W/m^2-K] dry/unstable
            htc(mask_base) = k_film ./ baseThick(mask_base);               % [W/m^2-K] base film limits
            htc(mask_thin) = k_film ./ thick(mask_thin);                   % [W/m^2-K] film limits
        end

        function htc_wake = HTCWAKE(absfilm, dry, zIdx)
            %HTC Heat transfer coefficient (W/m^2-K) 
            %
            % Computes the heat transfer coefficient post obstruction
            % Differs from HTC(absfilm,zIdx) in that dryout is determined
            % via wake dryout model, not via film thickness. This allows for non-constant width dry wakes
            %
            %INPUTS:
            % dry [zIdx x nwall] boolean of whether this node is dry or not

            if nargin < 3, zIdx = (1:absfilm(1).NZ).'; end

            model = absfilm.inputSet.model;
            nwall = absfilm.inputSet.geometry.NWALL;                       % Number of walls

            k_film = absfilm.fluid.KF;                                     % [W/m-k] thermal conductivity of saturated liquid
            k_vapor = absfilm.fluid.KG;                                    % [W/m-k] thermal conductivity of saturated vapor
            nu_vap = absfilm.mix.vapor.NU([], zIdx);                       % [-] Nusselt number of the vapor phase at zIdx
            D_h = absfilm.inputSet.geometry.HDIAM;                         % [m] hydraulic diameter of flow channel

            yplus = model.BASEYPLUS;                                       % [-] y-plus value base film is assumed to end at
            baseThick = absfilm.YPLUSTHICKTAUW(yplus, zIdx);               % [m] thickness of the basefilm
            thick = absfilm.THICK(zIdx);                                   % [m] film thickness
            

            % One vapor Nusselt number column per film wall
            if size(nu_vap,2) ~= nwall, nu_vap = repmat(nu_vap(:,1), 1, nwall); end
            nu_vap_wall = nu_vap;                                          % [zIdx x nwall]
            
            % Pre-allocate htc
            htc_wake = zeros(length(zIdx), nwall);                         % [zIdx x nwall]
            
            % Boolean masks for each regime (element-wise, covers every [z, wall] pair)
            mask_dry    = dry | (thick == 0);                              % film is dry: wake dryout model, or no film at all (avoids k/0 = Inf)
            mask_base   = ~mask_dry & (baseThick <= thick);                % base film thinner than film
            mask_thin   = ~mask_dry & (thick < baseThick);                 % film thinner than base film
            
            % Apply HTC formula for each regime
            htc_wake(mask_dry)  = nu_vap_wall(mask_dry)  .* (k_vapor / D_h);    % [W/m^2-K] dry/unstable
            htc_wake(mask_base) = k_film ./ baseThick(mask_base);               % [W/m^2-K] base film limits
            htc_wake(mask_thin) = k_film ./ thick(mask_thin);                   % [W/m^2-K] film limits
        end
    end



    methods(Access = private)

        function Cw = CW_TURB_CALC(absfilm,zIdx,C)
            %CW_TURB_CALC Private method to calculate the turbulent wall
            % friction factor [-]

            nwall = absfilm.inputSet.geometry.NWALL;                       % Number of walls
            Cw = repmat(C,length(zIdx),nwall);                             % [-]
        end

        function Cw = CW_LAM_CALC(absfilm,zIdx,C)
            %CW_LAM_CALC Private method to calculate the laminar wall
            % friction factor [-]

            RE = max(absfilm.RE(zIdx),1E-6);
            Cw = max(16./RE,C);                                            % [-]
        end

        function Cv = CV_WALLISTHICK_CALC(absfilm, thick, C)
            %CV_WALLISTHICK_CALC Private method to calculate the interfacial
            % shear factor [-]
            % 
            % Based on the :attr:`Inputs.Model.VAPORFRIC` = `WALLISTHICK` model.

            area = absfilm.inputSet.geometry.AREA;                         % [m^2] Cross-section area
            perim = absfilm.inputSet.geometry.PERIM;                       % [m]   Perimeter(s)
            Cv = C.*(1+(75/area).*sum(perim.*thick,2));                    % [-]
        end

        function entnum = ENTNUM(absfilm, zIdx)
            %ENTNUM Private method to calculate the entrainment number [-]
            %
            % Based on Okawa model assumptions.

            options = absfilm.inputSet.options;

            vapor = absfilm.mix.vapor;
            rhof  = absfilm.fluid.RHOF;                                    % [kg/m^3] Saturated liquid density
            rhog  = absfilm.fluid.RHOG;                                    % [kg/m^3] Saturated vapor density
            sig   = absfilm.fluid.SIGMA;                                   % [N/m] Surface tension
            area  = absfilm.inputSet.geometry.AREA;                        % [m^2] Coolant area
            perim = absfilm.inputSet.geometry.PERIM;                       % [m^2] Coolant area

            Wf = abs(absfilm.W(zIdx,:));

            % Wall friction factor (model consistent with entrainment correlation derivation)
            Cw = absfilm.CW_LAM_CALC(zIdx, 0.005);                         % [-] Wall friction factor, C=0.005

            % Film thickness (model consistent with entrainment correlation derivation)
            %delta0 = Wf./film.UEQUILS(mix,zIdx)./perim./rhof;              % Could use this simpler option instead if VAPORFRIC=WALLISTHICK could be selected specifically for this calculation
            slip = ones(size(Wf)); err=1;                                  % [-, -] Set initial guess and error for delta search
            for it = 1:options.ENTNUMMAXITER
                delta = (rhog/rhof).*slip.*Wf./max(1e-10,vapor.W(zIdx)).*area./perim; % [m] Film thickness(es)
                Cv = absfilm.CV_WALLISTHICK_CALC(delta, 0.005);            % [-] Interfacial friction factor, thick=delta, C=0.005
                newslip = sqrt(Cw./Cv.*(rhof/rhog));                       % [-] Slip formulation
                err = max(abs((newslip)./(slip)-1));                       % [-] Error
                slip = newslip;                                            % [-] Update slip
                if err < options.ENTNUMTOL; break
                end
            end
            if err > options.ENTNUMTOL
                disp('Okawa correlation : not converged')
                absfilm.inputSet.session.log.log('\nEntrainment number not converged at node %d after %d iterations. \nSlip residual = %g.\n',zIdx,it,err);
            end

            entnum = Cv.*rhog.*absfilm.mix.JG(zIdx).^2.*delta./sig;        % [-] Entrainment number
        end

        function ment = OKAWAMENT(absfilm, zIdx, coefs)
            %OKAWAMENT Private method to calculate the entrainment mass flux [kg/m^2/s]
            %
            % Based on Okawa models.

            rhof   = absfilm.fluid.RHOF;                                   % [kg/m^3] Saturated liquid density
            rhog   = absfilm.fluid.RHOG;                                   % [kg/m^3] Saturated vapor density
            entnum = absfilm.ENTNUM(zIdx);                                 % [-] Entrainment number

            Refc = coefs(1); n = coefs(2);
            [ke, n2] = absfilm.OKAWACOEFS(entnum, coefs);

            ment = ke.*rhof.*entnum.^n2.*(rhof/rhog).^n;                   % [kg/m^2/s] Entrainment mass flux

            %ment(film.RE(zIdx)<=Refc) = 0;                                 % Set to 0 below critical film Reynolds
            deltaRe = 100;                                                 % [-] Set a Re window size across critical film Reynolds
            mult = min(1,max(0,(absfilm.RE(zIdx)-(Refc-deltaRe/2))./deltaRe)); % Set to 0 (linearly across Re window to avoid potential non-convergence)
            ment = mult.*ment;
        end

        function [ke, n2] = OKAWACOEFS(absfilm, entnum, coefs)
            %OKAWACOEFS Private method to determine the coefficients used in
            % :attr:`Inputs.Model.ENTRAINMENT` = `OKAWA` entrainment models
            % 
            % Based on the calculated entrainment number

            n2array = coefs(4:2:end);
            entbp = coefs(5:2:end);

            for k = 1:numel(entnum)
                kearray = coefs(3);
                for i = find(entbp-entnum(k)<=0)
                    kearray(i+1) = kearray(i)*entbp(i)^n2array(i)/entbp(i)^n2array(i+1);
                end
                ke(k) = kearray(end);
                n2(k) = n2array(length(kearray));
            end
            ke = reshape(ke,size(entnum)); n2 = reshape(n2,size(entnum));
        end

    end

    methods(Access = protected)

        function cpObj = copyElement(obj)
            %COPYELEMENT Override copyElement method to ensure correct references
            %with properties liquid and vapor during object copying

            % Make a shallow copy of all four properties
            cpObj = copyElement@matlab.mixin.Copyable(obj);
        end

    end

end