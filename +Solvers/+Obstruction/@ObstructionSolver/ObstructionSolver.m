classdef ObstructionSolver < Solvers.AbstractSolver
    %OBSTRUCTIONSOLVER Summary of this class goes here
    %
    %   Detailed explanation goes here
    
    properties (SetAccess=private)
        
        NZ           (1,1) double  {mustBeNumeric}                          = 0         % [-] Number of axial steps
        NTIME        (1,1) double  {mustBeNumeric}                          = 0         % [-] Number of time steps
        TIME         (:,1) double  {mustBeNumeric}                          = 0         % [s] Time series
        DT           (1,1) double  {mustBeNumeric}                          = 0         % [s] Time step size
        Z            (:,1) double  {mustBeNumeric}                          = 1.        % [m] Elevation
        DZ           (1,1) double  {mustBeNumeric}                          = 0         % [m] Axial step size

        fluid       {isa(fluid,'Inputs.FluidProperties')}
        boundaryConditions
        
        solutionSets (:,1) Solvers.Obstruction.SolutionSet
        axialBounds
        axialBoundIndices
        segmentNumNodes                                                                % [-] Number of axial nodes in each segment
        spanBounds

     end

     properties (SetAccess = protected)
        originalInputset
        inputSet
        STATE                                                               = Solvers.SolverState.UNSOLVED
        solverType
        SOLVERMODE                                                          = Solvers.SolverMode.NEW
        htSolution
     end

    methods
        function obsSolver = ObstructionSolver(inputSet, solverType)
            %OBSTRUCTIONSOLVER Creates a Obstruction solver 
            %  
            %  Detailed explanation goes here

            arguments
                inputSet            {isa(inputSet,'Inputs.InputSet')}
                solverType          InputEnums.SOLVER
            end

            import Solvers.Obstruction.*

            % Call abstract class constructor to initialize solver inputSet
            obsSolver = obsSolver@Solvers.AbstractSolver(inputSet);

            % Check if obstructions are nonempty in inputSet
            if isempty(inputSet.obs)
                error("MIXTURESOLVER:NoObstructionError", "No obstructions are in the inputSet");
            end

            % Save original inputSet
            obsSolver.originalInputset = inputSet;

            % For now, assume only one obstruction is given
            obs = inputSet.obs(1);

            % Wall perimeter
            wallPerim = obsSolver.inputSet.geometry.PERIM(obs.WALL);

            % Place the obstruction on the wall; determine bounds
            [axialBounds, spanBounds] = obs.placeObsOnWall( ...
                                                obsSolver.inputSet.geometry.LENGTH, ...
                                                wallPerim);
            
            obsSolver.axialBounds = [0 axialBounds obsSolver.inputSet.geometry.LENGTH];
            obsSolver.spanBounds = [0 spanBounds wallPerim];

            % Split inputSet into axial segments. The post-obstruction
            % (wake) segment can have its own number of axial nodes
            % (model.NNODESWAKE); 0 keeps the full-channel node spacing.
            segmentNumNodesOverride = [0 0 obsSolver.inputSet.model.NNODESWAKE];
            [obsSolver.inputSet, obsSolver.axialBoundIndices, obsSolver.segmentNumNodes] = ...
                obsSolver.inputSet.SplitByAxialPosition(obsSolver.axialBounds, segmentNumNodesOverride);

            % Store solver type
            obsSolver.solverType = solverType;
            
            
            
        end
        
        function initializeSolver(obsSolver)
        %INITIALIZESOLVER Initialize solver using the stored inputSet
        %
        % 
            
            import Solvers.Obstruction.SolutionSet
            import Solvers.SolverState            

            % set STATE to INITIALIZED
            obsSolver.STATE = SolverState.INITIALIZED;

            % Log 
            
        end

        function solve(obsSolver)
        %SOLVE
        %
        % Solve the problem

            import Solvers.Obstruction.SolutionSet
            import Solvers.SolverState

            % Solve un-obstructed mixture solver
            mixSolver_unObs = Solvers.Mixture.MixtureSolver(obsSolver.originalInputset);
            mixSolver_unObs.solve();
            
            % 1. Before the obstruction
            obsSolver.solutionSets(1) = SolutionSet( ...
                                            "NONOBS", ...
                                            obsSolver.inputSet(1), ...
                                            obsSolver.axialBounds(1:2));
            % Subset of mixSolver
            subset_StartIdx = obsSolver.axialBoundIndices(1,1);
            subset_length = diff(obsSolver.axialBoundIndices(:,1))+1;
            mixSolver(1) = mixSolver_unObs.subset(subset_StartIdx, subset_length, "inputSet", obsSolver.inputSet(1));

            % Solver for the current step (the mixture subset is already
            % solved when the mixture solver itself is used)
            if obsSolver.solverType ~= InputEnums.SOLVER.MIXTURE
                stepSolver = Solvers.(obsSolver.solverType.solverPath())(obsSolver.inputSet(1), mixSolver(1));
                stepSolver.solve();
            else
                stepSolver = mixSolver(1);
            end

            % Store stepSolver to solutionset
            obsSolver.solutionSets(1).setSolver(stepSolver);



            % 2. Along the obstruction

            % Segment inlet P and HIN: outlet of the previous segment
            obsSolver.setSegmentInlet(2, mixSolver(1));
            obsSolver.solutionSets(2) = SolutionSet( ...
                                            "OBS", ...
                                            obsSolver.inputSet(2), ...
                                          obsSolver.axialBounds(2:3));
            
            % Subset of mixSolver
            subset_StartIdx = obsSolver.axialBoundIndices(1,2);
            subset_length = diff(obsSolver.axialBoundIndices(:,2))+1;
            mixSolver(2) = mixSolver_unObs.subset(subset_StartIdx, subset_length, "inputSet", obsSolver.inputSet(2));

            % Field solver continuing from the previous segment
            prevSolver = stepSolver;
            if obsSolver.solverType ~= InputEnums.SOLVER.MIXTURE
                stepSolver = Solvers.(obsSolver.solverType.solverPath())(obsSolver.inputSet(2), mixSolver(2),  "solverMode","CONTINUE",  "prevSolution", prevSolver);
                stepSolver.solve();
            else
                stepSolver = mixSolver(2);
            end

            % Store stepSolver to solutionset
            obsSolver.solutionSets(2).setSolver(stepSolver);


            %   3. After the obstruction

            % Split post-obs segment into two tracks
            % For now, assume only one obstruction is given
            obs = obsSolver.originalInputset.obs(1);
            %Split into two tracks
            obsSolver.inputSet(end).SplitBySpanPosition(obs.WALL, obsSolver.spanBounds, obsSolver);

            % Segment inlet P and HIN: outlet of the previous segment
            obsSolver.setSegmentInlet(3, mixSolver(2));

            obsSolver.solutionSets(3) = SolutionSet( ...
                                            "NONOBS", ...
                                            obsSolver.inputSet(3), ...
                                            obsSolver.axialBounds(3:4));

            % Subset of mixSolver for post-obstruction segment (use un-obstructed solution grid)
            subset_StartIdx = obsSolver.axialBoundIndices(1,3);
            subset_length = diff(obsSolver.axialBoundIndices(:,3))+1;
            % If the segment has its own number of nodes (model.NNODESWAKE),
            % the un-obstructed solution is interpolated onto those nodes
            mixSolver(3) = mixSolver_unObs.subset(subset_StartIdx, subset_length, ...
                "inputSet", obsSolver.inputSet(3), "numNodes", obsSolver.segmentNumNodes(3));

            % Give the post-obstruction mixture the two-track wall layout
            % (per-wall heat flux, wall shear, near-wall data, ...)
            mixSolver(3).splitWall(obs.WALL, obsSolver.inputSet(3).geometry.PERIM);

            % Field solver continuing from the previous segment (the wall
            % split happens in the hand-off, see AbstractField.copyFlowProperties)
            prevSolver = stepSolver;
            if obsSolver.solverType ~= InputEnums.SOLVER.MIXTURE
                stepSolver = Solvers.(obsSolver.solverType.solverPath())(obsSolver.inputSet(3), mixSolver(3),  "solverMode","CONTINUE",  "prevSolution", prevSolver);
                stepSolver.solve();
            else
                stepSolver = mixSolver(3);
            end

            % Store stepSolver to solutionset
            obsSolver.solutionSets(3).setSolver(stepSolver);


            % 4. Convergence checks 
            %Check for convergence of all three segments
            obsSolver.STATE = SolverState.SOLVEDCONVERGED; %Assume solver converged initially 
            for i = 1: length(obsSolver.solutionSets)
                if obsSolver.solutionSets(i).solver.STATE == SolverState.SOLVEDCONVERGED %if segment converged then continue
                    continue
                elseif obsSolver.solutionSets(i).solver.STATE == SolverState.INITIALSTEPCONVERGED
                    continue
                else
                    obsSolver.STATE = SolverState.SOLVEDNOTCONVERGED; %if one segment isnt converged set obsSolver.STATE to not converged
                end
            end
            %Print message corresponding to convergence result
            if obsSolver.STATE == SolverState.SOLVEDCONVERGED
                disp('------------------------------------------- Obstruction Solver Converged -------------------------------------------')
            else
                disp('------------------------------------------- Obstruction Solver Failed to Converge -------------------------------------------')
            end
        end

        function solveWallHT(obsSolver)
            %Solves wall HT downstream of the obstruction
            import Solvers.SolverState
            import Solvers.Obstruction.WallHT.*

            % 1. Check for convergence of obsSolver object before trying to run wall HT solver
            if obsSolver.STATE ~= SolverState.SOLVEDCONVERGED
                error('OBSTRUCTIONSOLVER:solveWallHT:notConverged', ...
                    'Obstruction solver not converged, aborting wall heat transfer calculation')
            end
            obsSolver.requireFilm('solveWallHT');

            % 2. Create input arguments for HT functions
            obs = obsSolver.originalInputset.obs(1);                       % Initialize obstruction object, assume only one obs for now
            model = obsSolver.inputSet(3).model;                           % Initialize model file
            solver = obsSolver.solutionSets(3).solver;                     % Initialize solver file
            inputSet_wake = obsSolver.solutionSets(3).inputSet;            % Initialize input set file

            wallIdx = obs.WALL;                                            % Index of wall obs is on
            nwall = inputSet_wake.geometry.NWALL;                          % Number of walls
            numZ = solver.NZ;                                              % Number of axial nodes 
            dzCell = diff(solver.Z(:));
            nodeLength = ([dzCell; 0] + [0; dzCell])/2;                    % [m] axial length of the wall slice of each node
            W = model.WWALL/2;                                             % [m] half width of wall obs is on
            perim = obsSolver.originalInputset.geometry.PERIM(wallIdx);    % [m] perimeter of channel
            th = model.WALLTHICK;                                          % [m] thickness of wall 
            k_wall = model.KWALL;                                          % [W/m-k] thermal conductivity of wall
            T_amb = model.TAMB;                                            % [K] ambient temperature
            T_sat = solver.fluid.TSAT;                                     % [K] saturation temperature of fluid

            M = model.MNODEHT;                                             % [-] number of nodes in the x (lateral) direction
            N = model.NNODEHT;                                             % [-] number of nodes in the y (wall normal) direction

            % 3. Compute Wake and Free Stream HTC
            w_dryWake = obsSolver.DRYWAKEW;                                % [m] dry wake width
            dry = w_dryWake ~= 0 ;                                         % create boolean object of whether that node is dry to pass to HTCWAKE function
            dry = repmat(dry,1,nwall);

            htc_general_model = solver.film.HTC;                           % [W/m^2-K] compute HTC's everywhere using general model
            htc_freestream = htc_general_model(:,wallIdx);                 % [W/m^2-K] grab the freestream HTC values

            htc_wake_model = solver.film.HTCWAKE(dry);                     % [W/m^2-K] compute HTC's everywhere using wake model
            htc_wake = htc_wake_model(:, wallIdx+1);                       % [W/m^2-K] only use the wake HTC values 
            

            % 4. Compute ambient air HTC
            htc_amb = 4.53;                                                %[W/m^2-K] htc between outer surface of wall and ambient temp  

            % 5. Create array of free stream widths
            w_free_array = zeros(numZ,1);                                  %initialize free stream width array
            mask_dry = dry(:,2);                                           % boolean mask if wake is dry
            w_free_array(mask_dry) = -w_dryWake(mask_dry) + 2*W;           % [m] free stream width when the wake is dry
            w_free_array(~mask_dry) = 2*W - inputSet_wake.geometry.PERIM(wallIdx+1);  % [m] free stream width when the wake is wet
            w_free_array = min(max(w_free_array, 0), 2*W);                 % [m] the wake cannot be wider than the wall


            % 6. Iterate through axial steps and compute 2D temperature profile
            q_flux_array = solver.film.HFLUX(:,wallIdx);                   % [W/m^2] heat flux of the obstructed wall (same on both tracks)
            T_full = zeros(2*M,N,numZ);                                    % [K] Temperature distribution
            T_center = zeros(numZ,1);                                      % [K] Centerline temperature
            q_bot_total = zeros(numZ,1);                                   % [W] total heat flux out of surface exposed to ambient
            q_bot = zeros(2*M,numZ);                                       % [W] array of heat values out of surface exposed to ambiente
            q_top = zeros(2*M,numZ);                                       % [W] array of heat values out of surface exposed to flow
            q_top_total = zeros(numZ,1);                                   % [W] total heat out of surface exposed to flow

            for i = 1:numZ
                q_flux = q_flux_array(i);                                  % [W/m^2] wall heat flux
                htc_fs = htc_freestream(i);                                % free stream HTC
                htc_w = htc_wake(i);                                       % wake HTC
                w_free = w_free_array(i);                                  % grab single free stream width at each axial position
                [x_full,y,T_full(:,:,i),T_center(i),q_bot(:,i),q_bot_total(i),q_top(:,i),q_top_total(i)]=ftoglass_ann_optim(M,N,W,th,k_wall,nodeLength(i),q_flux,w_free,htc_w,htc_fs,htc_amb,T_sat,T_amb);
            end
            
            % 6. Assign computed values to obssolver.htSolution object
            obsSolver.htSolution.xfull=x_full;
            obsSolver.htSolution.y=y;
            obsSolver.htSolution.temperature = T_full;
            obsSolver.htSolution.centerTemp=T_center;
            obsSolver.htSolution.htAmbient=q_bot;
            obsSolver.htSolution.totalHtAmbient=q_bot_total;
            obsSolver.htSolution.htFlow=q_top;
            obsSolver.htSolution.totalHtFlow=q_top_total;
        end

        function dryWakeWidth = DRYWAKEW(obsSolver, zIdx)
            %Computes the dry wake width downstream of the obstruction at each axial location
            %
            model = obsSolver.inputSet(3).model;                           % Initialize model object downstream of obs
            solver = obsSolver.solutionSets(3).solver;                     % Initialize solver object downstream of obs
            inputSet_wake = obsSolver.solutionSets(3).inputSet;            % Initialize input set object downstream of obs
            obs = obsSolver.originalInputset.obs(1);                       % Initialize obstruction object, assume only one obs for now

            obsSolver.requireFilm('DRYWAKEW');
            if nargin < 2, zIdx = (1:solver.NZ).'; end
            zIdx = zIdx(:);
            wallIdx = obs.WALL;                                            % Index of wall obs is on
            wallWidth = obsSolver.originalInputset.geometry.PERIM(wallIdx); % [m] width of the obstructed wall

            switch model.DRYWAKEWIDTH
                case InputEnums.DRYWAKEWIDTH.EMPIRICAL
                    %Initialize parameters to compute obstruction boiling number Bo_obs
                    m_dot = solver.film.W;                                 % [kg/s] Array of mass flow rate behind obstruction
                    m_dot_wake_ini= m_dot(1,wallIdx+1);                    % [kg/s] Initial mass flow rate in wake
                    w_wake  = inputSet_wake.geometry.PERIM(wallIdx+1);     % [m] Width of the hydrodynamic wake
                    hfg = solver.fluid.HFG;                                % [J/kg] latent heat of evaporation
                    hflux = solver.film.HFLUX(zIdx,wallIdx+1);             % [W/m^2] wall heat flux within the wake
                    z_obs = mean(obsSolver.axialBounds(2:3));              % [m] axial position of the obstruction center
                    L_obs = max(solver.Z(zIdx) - z_obs, 0);                % [m] axial distance from obstruction center to node at zIdx
                    Bo_wake = hflux .* w_wake .* L_obs/ (m_dot_wake_ini * hfg); % [-] Wake boiling number
                    Bo_wake(isnan(Bo_wake)) = 0;                           % no heat flux and no wake film: no dry wake


                    wake_ratio_func = -5 + 0.0058*Bo_wake + (6.3325 * Bo_wake.^1.6617)./(0.1719^1.6617 + Bo_wake.^1.6617); %Empirical curve fit for wake ratio as a function of Bo_obs
                    wake_ratio_func(isinf(Bo_wake)) = Inf;                 % Bo = Inf (no film entering the wake): the fit gives Inf/Inf = NaN; use a wall-wide dry wake, capped below
                    wake_ratio = max(0, wake_ratio_func);                  %limit wake ratio to a minimum value of 0 (set Inf first: max(0,NaN) returns 0)

                    dryWakeWidth = w_wake * wake_ratio;                    %[m] dry wake width

                case InputEnums.DRYWAKEWIDTH.TWOTRACK
                    WL_max = model.WLDRY;                                  % [kg/s-m] Mass flow rate per unit perimieter that dryout is assumed to occur at
                    WL = solver.film.WL;                                   % [kg/s] Array of mass flow rate per unit perimeter behind obstruction
                    WL_wake = WL(zIdx,wallIdx+1);                          % [kg/s-m] Array of mass flow rate per unit perimeter within the wake
                    w_wake  = inputSet_wake.geometry.PERIM(wallIdx+1);     % [m] Width of the hydrodynamic wake

                    dryMask = WL_wake<WL_max;                              % Boolean mask of whether a node is dry or not

                    dryWakeWidth = w_wake*dryMask;                         % If WL<WDRY then dry wake will be equal to hydrodynamic wake, otherwise it will equal 0
            end

            % The dry wake cannot be wider than the obstructed wall
            dryWakeWidth = min(dryWakeWidth, wallWidth);

        end
       


        function plotWallTemperature(obsSolver)
            %Creates plot of wall temperature from the heat transfer solution
            
            % --- Check for existence of heat transfer solution object within obsSolver ---
            if isempty(obsSolver.htSolution) || ~isfield(obsSolver.htSolution, 'temperature')
                error('Wall heat transfer solution has not been computed yet, please run obsSolver.solveWallHT() first')
            end
            
            % --- Explicitly declare handles for nested function scoping ---
            h_pcolor  = [];
            h_line    = [];
            h_contour = [];
            
            % --- Pull data from htSolution ---
            T_full         = obsSolver.htSolution.temperature;         % [2M x N x numZ]
            x_full         = obsSolver.htSolution.xfull * 100;        % [cm] lateral positions
            y              = obsSolver.htSolution.y * 100;            % [cm] wall-normal positions
            numZ           = size(T_full, 3);
            channel_length = obsSolver.solutionSets(3).inputSet.geometry.LENGTH;
            z_nodes        = linspace(0, channel_length, numZ) * 100; % [cm] axial positions
        
            % --- Global color limits ---
            clim_min = min(T_full(:));
            clim_max = max(T_full(:));
            
            % --- Nth node temperature (outer wall surface) ---
            T_Nth = squeeze(T_full(:, end, :));                        % [2M x numZ]
        
            % --- Remove duplicate lateral positions ---
            [x_unique, unique_idx] = unique(x_full);                   % strictly increasing x values
        
            % --- Figure layout ---
            fig = figure('Name', 'Wall Temperature Distribution', 'NumberTitle', 'off');
        
            ax_top = subplot(2, 1, 1);
            ax_bot = subplot(2, 1, 2);
        
            % Adjust subplot positions to make room for slider
            set(ax_top, 'Position', [0.10, 0.58, 0.75, 0.36]);
            set(ax_bot, 'Position', [0.10, 0.22, 0.75, 0.28]);
        
            % --- Axial slice slider ---
            z_init = round(numZ / 2);
            uicontrol('Style', 'text', 'Units', 'normalized', ...
                'Position', [0.05, 0.09, 0.10, 0.03], 'String', 'Axial Node:');
            slider = uicontrol('Style', 'slider', ...
                'Min', 1, 'Max', numZ, 'Value', z_init, ...
                'SliderStep', [1/(numZ-1), 10/(numZ-1)], ...
                'Units', 'normalized', ...
                'Position', [0.15, 0.09, 0.70, 0.03]);
            val_label = uicontrol('Style', 'text', 'Units', 'normalized', ...
                'Position', [0.86, 0.09, 0.10, 0.03], ...
                'String', sprintf('z=%.2fcm', z_nodes(z_init)));
        
            % -------------------------------------------------------------------------
            % --- INITIAL PLOT SETUP ---
            % -------------------------------------------------------------------------
            % Top Plot Setup
            cmap = inferno;
            [~, h_pcolor] = contourf(ax_top, z_nodes, x_unique, T_Nth(unique_idx, :), 50, 'LineColor', 'none');
            axis(ax_top, 'xy');
            colormap(ax_top,cmap);
            set(ax_top, 'CLim', [clim_min, clim_max]);
            cb1 = colorbar(ax_top);
            ylabel(cb1, 'Temperature (C)');
            xlabel(ax_top, 'Axial Position z (cm)');
            ylabel(ax_top, 'Lateral Position x (cm)');
            title(ax_top, 'Temperature on Wetted Surface [C]');
        
            hold(ax_top, 'on');
            h_line = xline(ax_top, z_nodes(z_init), '--w', 'LineWidth', 1.5);
            hold(ax_top, 'off');
        
            % Bottom Plot Setup
            colormap(ax_bot, cmap);
            cb2 = colorbar(ax_bot);
            ylabel(cb2, 'Temperature (C)');
            xlabel(ax_bot, 'Lateral Position x (cm)');
            ylabel(ax_bot, 'Wall-Normal Position y (cm)');
            set(ax_bot, 'CLim', [clim_min, clim_max]);
        
            % --- Listener for real-time smooth slider tracking ---
            addlistener(slider, 'Value', 'PostSet', @(s,e) updatePlots());
        
            % --- Run the initial draw ---
            updatePlots();
        
            % -------------------------------------------------------------------------
            % --- NESTED UPDATE FUNCTION ---
            % -------------------------------------------------------------------------
            function updatePlots()
                zSel = round(slider.Value);
        
                % 1. Update text label
                val_label.String = sprintf('z=%.2fcm', z_nodes(zSel));
        
                % 2. Update Top Plot
                if ~isempty(h_pcolor) && isvalid(h_pcolor)
                    delete(h_pcolor);
                end
                hold(ax_top, 'on');
                [~, h_pcolor] = contourf(ax_top, z_nodes, x_unique, T_Nth(unique_idx, :), 50, 'LineColor', 'none');
                hold(ax_top, 'off');
                set(ax_top, 'CLim', [clim_min, clim_max]);
                h_line.Value = z_nodes(zSel);
        
                % 3. Update Bottom Plot
                T_slice   = squeeze(T_full(:, :, zSel));
                T_contour = T_slice(unique_idx, :);
        
                if ~isempty(h_contour) && isvalid(h_contour)
                    delete(h_contour);
                end
                hold(ax_bot, 'on');
                [~, h_contour] = contourf(ax_bot, x_unique, y, T_contour.', 20, 'LineColor', 'none');
                hold(ax_bot, 'off');
                set(ax_bot, 'CLim', [clim_min, clim_max]);
                title(ax_bot, sprintf('Cross-Section at z = %.2f cm (node %d)', z_nodes(zSel), zSel));
            end
        end


        function plotter = plott(obsSolver, zIdx,opts)
            warning('plott not yet available within obstruction branch')

        end

        function figs = plotz(obsSolver, tIdx, opts)
            %PLOTZ Axial distributions of three-field parameters along the full channel.
            %
            % Plots the three solution segments (pre-obstruction, along the
            % obstruction, post-obstruction) together, in the same style as
            % :meth:`Solvers.ThreeField.ThreeFieldSolver.plotz`. One figure
            % is made per wall, with one tile per display parameter.
            %
            % On the obstructed wall the post-obstruction segment has two
            % tracks: the free stream and the wake. Film lines are coloured
            % by track (pre-obstruction, along obstruction, free stream,
            % wake). Other quantities keep their usual style; per-wall
            % quantities of the wake track are drawn dashed with the
            % suffix " - Wake". Channel-wide quantities (drop, vapor, ...)
            % are drawn once per segment.
            %
            % Inputs:
            %
            % - obsSolver     — :class:`Solvers.Obstruction.ObstructionSolver` object
            % - tIdx          — Time index (scalar, default: last time step)
            % - opts.display  — Parameter(s) to display, as in ThreeFieldSolver.plotz
            % - opts.wall     — Wall index(es) of the original geometry (default: obstructed wall)
            % - opts.annular  — Plot pre-obstruction film parameters only from the onset of annular flow
            % - opts.obstructions — Mark the obstruction leading and trailing edges
            % - opts.solveMode, opts.unitTemp, opts.arrangement, opts.nearWall — passed to ThreeFieldSolver.plotz
            % - opts.resize   — Resize factor for plot scaling (0: none)
            %
            % Output:
            %
            % - figs — Figure handle(s), one per wall
            %
            % Notes:
            %
            % - Only the figures created by this call are used and deleted;
            %   other open figures are not affected.

            arguments
                obsSolver
                tIdx              double {mustBeScalarOrEmpty,mustBeInteger,mustBePositive}                  = []
                opts.display      {matlab.system.mustBeMember(opts.display,{'HFLUX','W','WL','U','THICK','FWE','FME','DME','ALL','VR'})} = {'HFLUX','W','U'}
                opts.solveMode    {mustBeMember(opts.solveMode,{'REAL','NULL'})}                                      = 'REAL'
                opts.wall         (1,:) double {mustBeInteger,mustBePositive}                                         = []
                opts.obstructions (1,1) logical                                                                       = false
                opts.annular      (1,1) logical                                                                       = true
                opts.unitTemp     {mustBeMember(opts.unitTemp,{'K','C'})}                                             = 'K'
                opts.arrangement  {mustBeMember(opts.arrangement,{'flow','vertical','horizontal'})}                   = 'flow'
                opts.resize       (1,1) double {mustBeNonnegative}                                                    = 0
                opts.nearWall     (1,1) logical                                                                       = false
            end

            obs = obsSolver.originalInputset.obs(1);
            obsWall = obs.WALL;
            segSolvers = arrayfun(@(s) s.solver, obsSolver.solutionSets, 'UniformOutput', false);
            if numel(segSolvers) < 3 || any(cellfun(@isempty, segSolvers))
                error('OBSTRUCTIONSOLVER:plotz:notSolved', 'Solve the obstruction solver before plotting.');
            end
            if isempty(opts.wall), opts.wall = obsWall; end
            if isempty(tIdx)
                if strcmp(opts.solveMode,'REAL'), tIdx = numel(segSolvers{1}.film); else, tIdx = 1; end
            end

            % Track names
            trackNames = ["Pre-obstruction", "Along obstruction", "Free stream", "Wake"];

            % Common options passed to the segment plots
            common = {'display', opts.display, 'solveMode', opts.solveMode, ...
                      'unitTemp', opts.unitTemp, 'arrangement', opts.arrangement, ...
                      'nearWall', opts.nearWall};

            % Segment figures are created invisibly; the default is
            % restored and temporary figures deleted even on error
            oldVisible = get(groot, 'DefaultFigureVisible');
            set(groot, 'DefaultFigureVisible', 'off');
            tempFigs = gobjects(0);
            try

            figs = gobjects(1, numel(opts.wall));
            for iw = 1:numel(opts.wall)
                w = opts.wall(iw);

                % Wall index of each track in each segment
                if w == obsWall
                    tracks = struct('seg', {1, 2, 3, 3}, 'wall', {w, w, w, w+1}, 'name', num2cell(trackNames));
                else
                    w3 = w + (w > obsWall);                                % walls after the split shift by one
                    tracks = struct('seg', {1, 2, 3}, 'wall', {w, w, w3}, ...
                                    'name', {"Pre-obstruction", "Along obstruction", "Post-obstruction"});
                end

                % One three-field figure per track
                trackFigs = gobjects(1, numel(tracks));
                for k = 1:numel(tracks)
                    isFirst = tracks(k).seg == 1;
                    p = segSolvers{tracks(k).seg}.plotz(tIdx, common{:}, 'wall', tracks(k).wall, ...
                        'annular', isFirst && opts.annular, 'oafLine', isFirst, 'resize', opts.resize*isFirst);
                    trackFigs(k) = p.gcf();
                    tempFigs(end+1) = trackFigs(k); %#ok<AGROW>
                end

                % Film colours by track, distinct from the colours of the
                % other quantities shown
                trackColors = pickTrackColors(trackFigs, numel(tracks));

                % The pre-obstruction figure becomes the combined figure
                master = trackFigs(1);
                masterAxes = tileAxes(master);
                for k = 2:numel(tracks)
                    srcAxes = tileAxes(trackFigs(k));
                    isWake = tracks(k).seg == 3 && w == obsWall && tracks(k).wall == obsWall + 1;
                    if isWake
                        freeAxes = tileAxes(trackFigs(k-1));               % free-stream track of the same segment
                    end
                    for a = 1:numel(masterAxes)
                        for ln = flipud(findobj(srcAxes(a), 'Type', 'line', 'HandleVisibility', 'on')).'
                            name = string(ln.DisplayName);
                            if name ~= "Film" && isWake
                                % Channel-wide quantities are identical on both tracks: skip
                                twin = findobj(freeAxes(a), 'Type', 'line', 'DisplayName', ln.DisplayName);
                                if ~isempty(twin) && isequaln(twin(1).YData, ln.YData)
                                    continue
                                end
                            end
                            newLine = copyobj(ln, masterAxes(a));
                            if name == "Film"
                                newLine.DisplayName = "Film - " + tracks(k).name;
                                newLine.Color = trackColors(k,:);
                            elseif isWake
                                newLine.DisplayName = name + " - Wake";
                                newLine.LineStyle = '--';
                            else
                                newLine.HandleVisibility = 'off';          % continuation of the pre-obstruction line
                            end
                        end
                    end
                end

                % Finish each tile: track legend, full-channel x range
                zRange = [segSolvers{1}.Z(1), segSolvers{3}.Z(end)];
                for a = 1:numel(masterAxes)
                    ax = masterAxes(a);
                    for ln = findobj(ax, 'Type', 'line', 'DisplayName', 'Film').'
                        ln.DisplayName = "Film - " + tracks(1).name;
                        ln.Color = trackColors(1,:);
                    end
                    xlim(ax, zRange);
                    ax.YLimMode = 'auto';
                    ylim(ax, ylim(ax));                                    % updates the onset-of-annular-flow line
                    if opts.obstructions
                        xline(ax, obsSolver.axialBounds(2:3), ':', 'Color', [0.5 0.5 0.5], ...
                            'LineWidth', 1.2, 'HandleVisibility', 'off');
                    end
                    delete(ax.Legend);                                     % rebuild: the native legend does not list the copied tracks
                    legend(ax, 'show', 'Location', 'best');
                end

                % Title
                layout = findobj(master, 'Type', 'tiledlayout');
                newTitle = sprintf('Two-track solver: axial distributions of three-field parameters at %0.3f [s] - Wall %u', ...
                    segSolvers{1}.film(min(tIdx, numel(segSolvers{1}.film))).TIME, w);
                layout.Title.String = newTitle;
                master.Name = newTitle;

                % Keep the combined figure, delete the other track figures
                tempFigs(tempFigs == master) = [];
                delete(trackFigs(2:end));
                figs(iw) = master;
            end

            catch err
                set(groot, 'DefaultFigureVisible', oldVisible);
                delete(tempFigs(isgraphics(tempFigs)));
                rethrow(err);
            end
            set(groot, 'DefaultFigureVisible', oldVisible);
            set(figs, 'Visible', 'on');

            % Nested helpers share the workspace of plotz: they use their
            % own variable names (t*) to avoid overwriting plotz variables
            function tAxes = tileAxes(tFig)
                % Axes of a figure in tile order
                tAxes = findobj(tFig, 'Type', 'axes');
                [~, tOrder] = sort(arrayfun(@(x) x.Layout.Tile, tAxes));
                tAxes = tAxes(tOrder);
            end

            function colors = pickTrackColors(tFigs, nTracks)
                % Film track colours from the SolverPlotter (three-field
                % plotz) colour scheme. The first track keeps the usual
                % film colour; the other tracks use the remaining scheme
                % colours that no other (non-film) line in the figures
                % uses. Yellow (#EDB120) is never used.
                filmColor = validatecolor(Solvers.SolverPlotter.fieldName2plotStyle('Film').Color);
                scheme = validatecolor(["#7E2F8E","#4DBEEE","#A2142F","#808080","#0072BD","#77AC30","#D95319"], 'multiple');
                taken = zeros(0,3);
                for tFig = tFigs
                    for tLine = findobj(tFig, 'Type', 'line').'
                        if ~strcmp(tLine.DisplayName, 'Film') && isnumeric(tLine.Color)
                            taken(end+1,:) = tLine.Color; %#ok<AGROW>
                        end
                    end
                end
                isFree = @(c) isempty(taken) || min(vecnorm(taken - c, 2, 2)) > 1e-3;
                scheme = scheme(vecnorm(scheme - filmColor, 2, 2) > 1e-3, :);
                free = scheme(arrayfun(@(i) isFree(scheme(i,:)), 1:size(scheme,1)), :);
                used = scheme(~ismember(scheme, free, 'rows'), :);
                colors = [filmColor; free; used];                          % scheme colours shared with other lines only if needed
                colors = colors(1:min(nTracks, size(colors,1)), :);
            end
        end

        function plotzt(obsSolver, opt)
            %PLOTZT Plots 2D time/elevation distributions for each obstruction solver region.
            %
            % Generates surface plots of obstruction-related parameters over time 
            % and axial (elevation) positions. The obstruction domain is divided 
            % into three regions: before, on, and after the obstruction. This method
            % delegates to each region's solver plotzt method.
            %
            % Inputs:
            %
            % - obsSolver     — :class:`Solvers.Obstruction.ObstructionSolver` object
            % - opt.display   — Parameter(s) to display (delegated to each solver)
            % - opt.label     — Corresponding labels for display parameters
            % - opt.unit      — Units for each parameter
            % - opt.field     — Field to plot (delegated to each solver)
            % - opt.wall      — Wall index(es) to plot
            % - opt.zIdx      — Axial indices (must include at least 2)
            % - opt.tIdx      — Time indices (must include at least 2)
            % - opt.reverseTime — Logical flag to reverse time axis
            % - opt.shading   — Surface shading style: 'faceted', 'flat', or 'interp'
            % - opt.view      — View angle for 3D plot [azimuth elevation]
            %
            % Notes:
            %
            % - Plotting is delegated to each region's solver (before, on, after obstruction)
            % - Each region's solver determines which parameters can be plotted
            % - Figure titles indicate the obstruction region being plotted

            arguments
                obsSolver
                opt.display      {mustBeA(opt.display,{'cell','char'})}                   = {'HFLUX','W','U','H','X','VF'}
                opt.label        {mustBeA(opt.label,{'cell','char'})}                     = {}
                opt.unit         {mustBeA(opt.unit,{'cell','char'})}                      = {}
                opt.field        {mustBeA(opt.field,{'cell','char'})}                     = 'mixture'
                opt.solveMode    {mustBeMember(opt.solveMode,{'REAL','NULL'})}            = 'REAL'
                opt.wall         (1,:) double {mustBeVector,mustBeInteger,mustBePositive} = 1
                opt.zIdx         (:,1) double {mustBeVector,mustBeInteger,mustBePositive} = []
                opt.tIdx         (:,1) double {mustBeVector,mustBeInteger,mustBePositive} = []
                opt.reverseTime  (1,1) logical                                            = false
                opt.shading      {mustBeMember(opt.shading,{'faceted','flat','interp'})}  = 'interp'
                opt.view         (1,2) double                                             = [0 90]
            end

            % Process options to match solver plotzt interface
            solverOpt = opt;
            if ~isempty(opt.display) && ~iscell(opt.display)
                solverOpt.display = {opt.display};
            end
            if ~isempty(opt.field) && ~iscell(opt.field)
                solverOpt.field = {opt.field};
            end

            % Region names for display
            regionNames = {'Before Obstruction', 'At Obstruction', 'After Obstruction'};

            % Plot each region's solver data
            for regionIdx = 1:length(obsSolver.solutionSets)
                if isempty(obsSolver.solutionSets(regionIdx).solver)
                    obsSolver.log(sprintf('Warning: No solver data available for region %d (%s)\n', ...
                        regionIdx, regionNames{regionIdx}));
                    continue
                end

                % Create a new figure for this region
                regionSolver = obsSolver.solutionSets(regionIdx).solver;
                
                % Call the stepSolver's plotzt method with the provided options
                try
                    regionSolver.plotzt(solverOpt);
                    
                    % Update figure titles to indicate region
                    currentFig = gcf;
                    if ~isempty(currentFig.Name)
                        currentFig.Name = sprintf('%s - %s', regionNames{regionIdx}, currentFig.Name);
                    end
                    
                catch ME
                    obsSolver.log(sprintf('Error plotting region %d (%s): %s\n', ...
                        regionIdx, regionNames{regionIdx}, ME.message));
                end
            end
        end

        function saveResults(obsSolver, opts)
            %SAVERESULTS Save the obstruction solution to <session.name>.mat
            %
            % The file holds the obstruction layout (axial and span
            % bounds, obstructed wall), the wall heat transfer solution
            % (if solved) and one entry per segment in ``segments``
            % (pre-obstruction, along obstruction, post-obstruction) with
            % its axial nodes, time steps, wall perimeters, state and the
            % field results of its solver (mixture, film, drop, liquid,
            % vapor, ... as present).

            arguments
                obsSolver
                opts.saveFormat {mustBeMember(opts.saveFormat,["MAT"])}   = "MAT"
            end

            session = obsSolver.inputSet(1).session;
            if ~isfolder(session.directory)
                error('OBSTRUCTIONSOLVER:saveResults:noDirectory', ...
                    '%s does not exist. Check Session.log.LOGMODE. Try session.makeSessionDirectory()', session.directory);
            end

            % struct() on solver field objects is intended here
            warnState = warning('off', 'MATLAB:structOnObject');
            restoreWarn = onCleanup(@() warning(warnState));

            obs = obsSolver.originalInputset.obs(1);
            results = struct( ...
                'sessionName',       session.name, ...
                'solverType',        string(obsSolver.solverType), ...
                'STATE',             string(obsSolver.STATE), ...
                'obstructedWall',    obs.WALL, ...
                'axialBounds',       obsSolver.axialBounds, ...
                'axialBoundIndices', obsSolver.axialBoundIndices, ...
                'segmentNumNodes',   obsSolver.segmentNumNodes, ...
                'spanBounds',        obsSolver.spanBounds, ...
                'htSolution',        obsSolver.htSolution);
            if ~isempty(obsSolver.htSolution)
                results.dryWakeWidth = obsSolver.DRYWAKEW();
            end

            segNames = ["preObstruction", "alongObstruction", "postObstruction"];
            fieldNames = ["mixture", "liquid", "vapor", "film", "drop", "base", "wave"];
            segments = struct('name', {}, 'Z', {}, 'TIME', {}, 'PERIM', {}, 'STATE', {}, 'fields', {});
            for k = 1:numel(obsSolver.solutionSets)
                s = obsSolver.solutionSets(k).solver;
                if isempty(s), continue; end
                fields = struct();
                if isprop(s, 'mixSolver') && ~isempty(s.mixSolver)
                    fields.mixture = struct(s.mixSolver.mixture);
                end
                for f = fieldNames
                    if isprop(s, f) && ~isempty(s.(f)) && ~isfield(fields, f)
                        fields.(f) = struct(s.(f));
                    end
                end
                segments(end+1) = struct( ...
                    'name',   segNames(min(k, numel(segNames))), ...
                    'Z',      s.Z, ...
                    'TIME',   s.TIME, ...
                    'PERIM',  obsSolver.solutionSets(k).inputSet.geometry.PERIM, ...
                    'STATE',  string(s.STATE), ...
                    'fields', fields); %#ok<AGROW>
            end
            results.segments = segments;

            switch opts.saveFormat
                case "MAT"
                    save(fullfile(session.directory, strcat(session.name,'.mat')), '-struct', "results", "-mat");
            end
        end

    end

    methods (Access = private)

        function requireFilm(obsSolver, caller)
            %REQUIREFILM Error unless the post-obstruction solver has a film field.
            s = obsSolver.solutionSets(end).solver;
            if isempty(s) || ~isprop(s, 'film') || isempty(s.film)
                error(sprintf('OBSTRUCTIONSOLVER:%s:noFilm', caller), ...
                    '%s needs a solved film field (THREEFIELD solver); solver type is %s.', ...
                    caller, string(obsSolver.solverType));
            end
        end

        function setSegmentInlet(obsSolver, segIdx, prevMixSolver)
            %SETSEGMENTINLET Inlet boundary conditions of segment segIdx.
            %
            % Sets PRESSURE and HIN of every boundary condition time step
            % of the segment to the outlet pressure and enthalpy of the
            % previous segment's mixture solution at that time
            % (interpolated in time, held constant outside the solved
            % time range).

            mixArr = prevMixSolver.mixture(:);
            Pout = arrayfun(@(m) m.P(end), mixArr);
            Hout = arrayfun(@(m) m.H(end), mixArr);
            tSol = prevMixSolver.TIME(:);
            n = min(numel(tSol), numel(mixArr));
            tSol = tSol(1:n); Pout = Pout(1:n); Hout = Hout(1:n);

            bcs = obsSolver.inputSet(segIdx).bc;
            for tIdx = 1:numel(bcs)
                if n == 1
                    P = Pout; H = Hout;
                else
                    t = min(max(bcs(tIdx).TIME, tSol(1)), tSol(end));
                    P = interp1(tSol, Pout, t);
                    H = interp1(tSol, Hout, t);
                end
                bcs(tIdx).setProperty("PRESSURE", P);
                bcs(tIdx).setProperty("HIN", H);
            end
        end

    end
end
