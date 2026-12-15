classdef InputSet
    %INPUTSET Class for managing a complete set of input objects
    %
    % This class initializes and stores all input components required for a simulation run.
    % It handles model, options, geometry, and boundary condition inputs, and sets up logging
    % via a Session object. It also supports applying solver-dependent property modifications.

    properties (SetAccess = private)

        model                                                              % Model input object
        options                                                            % Options input object
        geometry                                                           % Geometry input object
        bc                                                                 % BoundaryConditions input object
        obs                                                                % Obstruction input object (not initialized in this class, but can be added similarly to others if needed)
        
        session                   (1,1) Session.Session                    % Session object for logging and file management

    end

    methods

        function obj = InputSet(opts)
            %INPUTSET Constructor for InputSet class
            %
            % Initializes all input objects and sets up logging session.
            % Parses input files and handles warnings.
            %
            % Inputs:
            %
            % - opts — Struct with fields:
            %
            %          - modelFilePath, modelID
            %          - optionsFilePath, optionsID
            %          - geometryFilePath, geometryID
            %          - bcFilePath
            %          - obsFilePath, obsIDs
            %          - LOGMODE, sessionName, sessionDirName
            %          - sessionParentDir, overwriteSessionFiles

            arguments
                opts.modelFilePath      {mustBeFileOrEmpty} = ''           % Model input file (inp/json)
                opts.modelID            {mustBeTextScalar}  = ''           % Model identifier

                opts.optionsFilePath    {mustBeFileOrEmpty} = ''           % Options input file (inp/json)
                opts.optionsID          {mustBeTextScalar}  = ''           % Options identifier

                opts.geometryFilePath   {mustBeFileOrEmpty} = ''           % Geometry input file (inp/json)
                opts.geometryID         {mustBeTextScalar}  = ''           % Geometry identifier

                opts.bcFilePath         {mustBeFileOrEmpty} = ''           % Boundary condition input file (inp/json)

                opts.obsFilePath        {mustBeFileOrEmpty} = ''           % Obstruction input file (inp/json)
                opts.obsIDs             {mustBeTextScalar}  = ''           % Obstruction ID

                opts.LOGMODE (1,1)      Session.LogMode     = Session.LogMode.LOGTOCONSOLEONLY
                opts.sessionName        {mustBeTextScalar}  = ""           % Session name
                opts.sessionDirName     {mustBeTextScalar}  = ""           % Session directory name
                opts.sessionParentDir   {mustBeFolder}      = userpath     % Session parent directory
                opts.overwriteSessionFiles (1,1) logical    = false        % Flag to overwrite existing session files
            end

            % Import packages
            import Inputs.*

            % Setup Log mechanism
            % Build sessionName as needed
            if opts.sessionName == ""
                [~,sessionName] = fileparts(opts.bcFilePath);
            else
                sessionName = opts.sessionName;
            end

            % Build sessionDirName as needed
            if opts.sessionDirName == ""
                sessionDirName = strcat( ...
                    opts.geometryID,'-', ...
                    opts.modelID,'-', ...
                    opts.optionsID);
            else
                sessionDirName = opts.sessionDirName;
            end

            % Create Log
            sessionParentDir = opts.sessionParentDir;
            obj.session = Session.Session( ...
                "name",sessionName, ...
                "dirName",sessionDirName, ...
                "parentDir",sessionParentDir, ...
                "overwriteFiles", opts.overwriteSessionFiles);
            obj.session.setupLog(opts.LOGMODE);

            % Create input objects
            obj.session.log.diaryOn();
            try
                obj.model = Model(opts.modelFilePath,opts.modelID);
                obj.options = Options(opts.optionsFilePath,opts.optionsID);
                obj.geometry = Geometry(opts.geometryFilePath, opts.geometryID);
                obj.bc = BoundaryConditions(opts.bcFilePath, obj.geometry);

                % If obstructions are specified, add them to obs property
                if ~isempty(opts.obsIDs) && ~isempty(opts.obsFilePath)
                    %for idx = 1:length(opts.obsIDs)
                    %    obsID = opts.obsIDs{idx};
                    %    obs(idx) = Obstruction(opts.obsFilePath, obsID);
                    %end
                    obj.obs = Obstruction(opts.obsFilePath, opts.obsIDs);
                end
            catch ME
                obj.session.log.diaryOff();
                rethrow(ME)
            end
            diaryCleanup = onCleanup(@() obj.session.log.diaryOff());

            % process warnings
            inputsWithWarnings = {obj.model, obj.options, obj.geometry, obj.bc, obj.obs};
            for inputTypeIdx=1:length(inputsWithWarnings)
                inputObjs = inputsWithWarnings{inputTypeIdx};

                % inputObjs is an array for obj.bc in transient situations.
                for inputObj = inputObjs
                    for warningIdx = 1:length(inputObj.warnings)
                        obj.session.log.warning(inputObj.warnings(warningIdx).warnID, sprintf("%s\n",inputObj.warnings(warningIdx).msg));
                    end
                end
            end

            obj.session.log.diaryOff();
        end

        function inputSet = applySolverDependentProps(inputSet, solverName)
            %APPLYSOLVERDEPENDENTPROPS Applies solver-dependent property modifications to all input objects
            %
            % Useful for customizing inputs based on selected solver
            %
            % Inputs:
            %
            % - inputSet   — InputSet object
            % - solverName — Name of the solver to apply dependencies for

            arguments
                inputSet        Inputs.InputSet
                solverName      {mustBeTextScalar}
            end

            inputSet.model = inputSet.model.applySolverDependentProperties(solverName);
            inputSet.options = inputSet.options.applySolverDependentProperties(solverName);
            inputSet.geometry = inputSet.geometry.applySolverDependentProperties(solverName);
            inputSet.bc = inputSet.bc.applySolverDependentProperties(solverName);
        end

        function [inputSets, segmentBoundIndicies, segmentNumNodes] = SplitByAxialPosition(obj, axialPositions, segmentNumNodesOverride)
            % SPLITBYAXIALPOSITION Splits an inputSet by axialPositions
            %
            %   This function allows a simulation to be split up into
            %   multiple segments. The motivation for this function is the
            %   development of the Obstruction Solver, where a flow
            %   obstruction divides a flow into three segments:
            %       1) Pre-obstruction,
            %       2) Along-obstruction, and
            %       3) Post-obstruction (wake)
            %
            %   By default every segment keeps the uniform node spacing of
            %   the full channel (model.NNODES), so each segment is a slice
            %   of the full-channel grid given by segmentBoundIndicies.
            %
            %   segmentNumNodesOverride (optional) sets the number of axial
            %   nodes of individual segments, one entry per segment. An
            %   entry of 0 or NaN keeps the default. An overridden segment
            %   keeps its start/end positions (still given by
            %   segmentBoundIndicies on the full-channel grid) but is
            %   discretized with the requested number of uniformly spaced
            %   nodes; its heat flux is interpolated from the full-channel
            %   grid.
            %
            %   segmentNumNodes returns the number of nodes of each segment.

            if nargin < 3
                segmentNumNodesOverride = [];
            end

            % (0) Checks
            % TODO: If first position ~= 1, error
            % TODO: If last position ~= totalLength, error


            % (1) Determine the split location node indicies
            
            % Total length of the geometry
            totalLength = obj.geometry.LENGTH;

            % Total number of walls;
            totalNumWalls = obj.geometry.NWALL;
            
            % Total number of nodes. NNODES is the number of axial
            % intervals: the MixtureSolver grid has NNODES+1 nodes, with
            % node k at z = (k-1)*LENGTH/NNODES.
            totalNumIntervals = obj.model.NNODES;
            totalNumNodes = totalNumIntervals + 1;

            % Total number of segments
            totalNumSegments = length(axialPositions)-1;

            % Determine node indicies that correspond to axialPositions
            % Remember, 1-based indexing
            axialNodeIndicies = round(totalNumIntervals/totalLength.*axialPositions)+1;
            axialNodeIndicies = min(max(axialNodeIndicies,1),totalNumNodes);

            % If two consecutive indicies are the same, increment the
            % latter one
            for i=1:totalNumSegments
                if( axialNodeIndicies(i) == axialNodeIndicies(i+1) )
                    % Increment latter if not last node
                    if axialNodeIndicies(i+1) < totalNumNodes
                        axialNodeIndicies(i+1) = axialNodeIndicies(i+1) + 1;
                    end
                end
            end


            % (2) Build pairs of start/end indicies for each segment
            segmentBoundIndicies = [axialNodeIndicies(1:end-1); axialNodeIndicies(2:end-1), axialNodeIndicies(end)];

            % number of nodes in eaech segment
            segmentNumNodes = diff(segmentBoundIndicies(:,:))+1;

            % (3) Determine interpolated boundary conditions using
            % MixtureSolver
            % NOTE: This might not be a great idea, but for now we assume
            % all solvers use the implementation of BC in the Mixture
            % solver.

            % Create and implicitly initialize Mixture solver instance
            mix = Solvers.Mixture.MixtureSolver(obj);

            % Determine segment lengths (from the full-channel grid)
            nodeLength = mix.DZ;
            segmentLengths = nodeLength .* (segmentNumNodes-1);

            % Node length of each segment (full-channel node length unless
            % the node count of the segment is overridden below)
            segmentNodeLengths = repmat(nodeLength, 1, totalNumSegments);

            % Apply node count overrides. The segment bounds and lengths
            % stay as they are; only the number of nodes (and so the node
            % length) of the overridden segments changes.
            if ~isempty(segmentNumNodesOverride)
                if numel(segmentNumNodesOverride) ~= totalNumSegments
                    error("INPUTSET:SegmentNumNodesError", ...
                        "segmentNumNodesOverride must have one entry per segment (%d).", totalNumSegments);
                end
                for i=1:totalNumSegments
                    n = segmentNumNodesOverride(i);
                    if isnan(n) || n == 0
                        continue
                    end
                    if n < 2 || n ~= round(n)
                        error("INPUTSET:SegmentNumNodesError", ...
                            "Segment %d: the number of nodes must be an integer of at least 2.", i);
                    end
                    segmentNumNodes(i) = n;
                    segmentNodeLengths(i) = segmentLengths(i) / (n-1);
                end
            end

            % mix BCs
            mixBC = mix.boundaryConditions;

            % Segment boundary conditions to segments
            mixBCFields = fieldnames(mixBC);
            
            % For each segment
            for i=1:totalNumSegments
                
                % Make direct copy
                segmentBC = mixBC;

                % Retrieve the HFLUX at each node
                %
                % HFLUX matrix form mixBC
                mixBC_HFLUX = mixBC.HFLUX;
                
                % store node HFLUX to segmentBC
                segmentFullIdx = segmentBoundIndicies(1,i):segmentBoundIndicies(2,i);
                if segmentNumNodes(i) == numel(segmentFullIdx)
                    % Segment nodes coincide with the full-channel nodes
                    segmentBC.HFLUX = mixBC_HFLUX(segmentFullIdx,:,:);
                else
                    % Node count override: interpolate HFLUX from the
                    % full-channel nodes onto the segment nodes
                    segmentBC.HFLUX = interp1(segmentFullIdx(:), mixBC_HFLUX(segmentFullIdx,:,:), ...
                        linspace(segmentFullIdx(1),segmentFullIdx(end),segmentNumNodes(i)).');
                end

                % Node length in this segment
                nodeLength = segmentNodeLengths(i);


                % Segment boundary conditions in the convention of the
                % MixtureSolver (see interpBoundaryConditions):
                %   - the segment is split into NNODES = n-1 power cells,
                %     cell k ends at segment node k+1 (WMESH: cell lengths)
                %   - WPOWER is the heat flux shape (NCELL x NWALL), here
                %     the heat flux at the cell end nodes
                %   - POWER is the total power: sum over cells and walls
                %     of heat flux x cell length x wall perimeter
                % so that a MixtureSolver built from the segment InputSet
                % gives back the segment heat flux at every node.
                perim = mix.inputSet.geometry.PERIM;
                cellHFLUX = segmentBC.HFLUX(2:end,:,:);                    % [W/m^2] NCELL x NWALL x NTIME
                segmentBC.POWER = reshape(sum(cellHFLUX.*nodeLength.*perim, [1,2]), size(segmentBC.POWER));
                segmentBC.WPOWER = cellHFLUX;

                % Convert boundary conditions to Inputs.BoundaryConditions
                % format
                bcStep = Inputs.BoundaryConditions.empty();
                for tIdx = 1:length(segmentBC.TIME)
                    bcStep(tIdx) = Inputs.BoundaryConditions();
                    bcStep(tIdx).setProperty("TIME", segmentBC.TIME(tIdx,1));
                    bcStep(tIdx).setProperty("PRESSURE", segmentBC.PRESSURE(tIdx,1));
                    bcStep(tIdx).setProperty("HIN", segmentBC.HIN(tIdx,1));
                    bcStep(tIdx).setProperty("MFLOW", segmentBC.MFLOW(tIdx,1));
                    bcStep(tIdx).setProperty("POWER", segmentBC.POWER(tIdx,1));
                    bcStep(tIdx).setProperty("WMESH",  nodeLength.*ones(1,segmentNumNodes(i)-1));

                    % if all elements of WPOWER is 0, set to 1.
                    if all(segmentBC.WPOWER(:,:,tIdx) == 0, 'all')
                        segmentBC.WPOWER(:,:,tIdx) = 1;
                    end
                    bcStep(tIdx).setProperty("WPOWER",  segmentBC.WPOWER(:,:,tIdx));
                end

                % Save bcSteps
                bcSteps{i} = bcStep;

                % Save segmentBC (Unneeded?)
                segmentBCs(i) = segmentBC;

            end
            

            % (4) Create copy of inputSet and modify contents for each
            % segment
            for i=1:totalNumSegments

                % Copy inputSet
                inputSet = obj.copy();

                % Modify number of axial intervals (NNODES is the number
                % of intervals, see above)
                inputSet.model.setProperty('NNODES', segmentNumNodes(i)-1);

                % Modify geometry length
                % NOTE: Geometry.LENGTH was set to be mustBeNonnegative to
                % accomodate the potential for 0-length nodes. This may
                % cause issues with secondary property calculations. An
                % alternative solution may be needed for segments with no
                % lengths
                inputSet.geometry.setProperty("LENGTH", segmentLengths(i));

                % Modify boundary conditions
                % TODO: Translate segmentBC back to inputset format
                inputSet.bc = bcSteps{i};

                % Save inputSet
                inputSets(i) = inputSet;

            end

        end

        function obj = SplitBySpanPosition(obj, wallIdx, spanPositions, obsSolver)
        % SPLITBYSPANPOSITION Splits an inputSet by axialPositions
        %
        %   This function allows a simulation to be split up into
        %   multiple tracks.
        % Assume one obstruction which simply splits single segment to two
        % solution tracks: 
        %
        %   1) Non-wake region
        %   2) Wake region

            % TODO: Check spanPosition vector size
    
            % (1) Determine split widths
            
            % Total perim of specified wall
            totalPerim = obj.geometry.PERIM(wallIdx);
    
            % Wake track perim
            switch obj.model.WAKEWIDTH
                case InputEnums.WAKEWIDTH.OBSWIDTH
                % Obstruction perimeter model
                    wakeTrackPerim = spanPositions(3)-spanPositions(2);    % [m] wake width

                case InputEnums.WAKEWIDTH.LARGEOBS
                % MFVAL large-obs closure model
                    preSolver = obsSolver.solutionSets(1).solver;
                    if ~isprop(preSolver, 'film')
                        error('INPUTSET:SplitBySpanPosition:noFilm', ...
                            'WAKEWIDTH = LARGEOBS needs the pre-obstruction film (THREEFIELD solver); use WAKEWIDTH = OBSWIDTH with the %s solver.', ...
                            class(preSolver));
                    end
                    film = preSolver.film;                                 % film object for pre obstruction track
                    Re_array = film.RE;                                    % [-] array of reynolds numbers
                    Re = Re_array(end,wallIdx);                            % [-] film reynolds number just pre obs

                    tau_i_array = abs(film.FVAPOR);                        % [Pa] array of interfacial shear stress on film
                    tau_i = tau_i_array(end,wallIdx);                      % [Pa] interfacial shear stress on film just pre obs

                    tau_grav_array = abs(film.FGRAV);                      % [Pa] array of gravitation force on film
                    tau_grav = tau_grav_array(end, wallIdx);               % [Pa] Area averaged gravitational force on film

                    if ~(Re > 0 && tau_grav > 0)
                        % Obstructed wall already dry upstream of the obstruction:
                        % no film reaches it, so no film wake forms (the correlation
                        % gives 0*Inf = NaN). Use the obstruction width so the
                        % two-track solve can continue; both tracks start dry and
                        % evolve per unit width, so the split does not change the
                        % wake solution. Note: with DRYWAKEWIDTH = TWOTRACK the dry
                        % wake width is then reported as the obstruction width,
                        % although the whole wall is dry.
                        wakeTrackPerim = spanPositions(3)-spanPositions(2); % [m] wake width
                        if ~isempty(obj.session)
                            obj.session.log.log(['WAKEWIDTH = LARGEOBS: wall %u is dry at the ' ...
                                'obstruction (film Re = %g); wake width set to the obstruction width.\n'], ...
                                wallIdx, Re);
                        end
                    else
                        SWR = tau_i/tau_grav;                              % Film shear to weight ratio just pre-obs
                        W_half = (1.475 * Re^0.085 * SWR^0.22)/1000;       % [m] Large Obs wake width closure relation. See NNL FY2025 Task 10 modeling report equation 11
                                                                           % NOTE: A different Re definition is used in the NNL report (1/4 the value used here), coefficient
                                                                           % was changed to 1.475 from 1.66 value in report to reflect this
                        wakeTrackPerim = W_half * 2;                       % [m] wake width
                    end
            end

            % Non-wake perim 
            nonWakeTrackPerim = totalPerim - wakeTrackPerim;
            if ~(wakeTrackPerim > 0 && nonWakeTrackPerim > 0)
                error('INPUTSET:SplitBySpanPosition:wakeWidth', ...
                    ['Wake track width (%g m) must be positive and smaller than the ' ...
                     'perimeter of wall %u (%g m).'], wakeTrackPerim, wallIdx, totalPerim);
            end

            % (2) Modify original inputset

            % Update geom perims: wall wallIdx becomes the non-wake track,
            % the wake track is inserted after it as wall wallIdx+1
            trackPerims = [nonWakeTrackPerim, wakeTrackPerim];
            originalPerims = obj.geometry.PERIM;
            obj.geometry.setProperty("PERIM", [originalPerims(1:wallIdx-1) trackPerims originalPerims(wallIdx+1:end)]);

            % Update boundary conditions (WPOWER)
            % WPOWER is a heat flux shape (NWMESH x NWALL). Both tracks
            % get the heat flux of the original wall, so its WPOWER
            % column is duplicated. The track perimeters sum to the
            % original perimeter, so POWER is unchanged.
            for tIdx = 1:length(obj.bc)
                currWPOWERs = reshape(obj.bc(tIdx).WPOWER, numel(obj.bc(tIdx).WMESH), []);
                newWPOWERs = [currWPOWERs(:,1:wallIdx), currWPOWERs(:,wallIdx), currWPOWERs(:,wallIdx+1:end)];
                obj.bc(tIdx).setProperty('WPOWER', newWPOWERs);
            end

        end

        function objCopy = copy(obj)
            
            objCopy = Inputs.InputSet();
            objCopy.model = copy(obj.model);
            objCopy.options = copy(obj.options);
            objCopy.geometry = copy(obj.geometry);
            objCopy.bc = copy(obj.bc);
            objCopy.obs = copy(obj.obs);

            % Use the same session handle
            objCopy.session = obj.session;

        end

    end

end

function mustBeFileOrEmpty(path)
%MUSTBEFILEOREMPTY Validate an optional input file path ('' = not given)
    if isempty(path) || (isStringScalar(path) && path == "")
        return
    end
    mustBeTextScalar(path);
    if ~isfile(path)
        error('INPUTSET:fileNotFound', 'Input file "%s" does not exist.', path);
    end
end
