function make_refs_core(caseNames)
%MAKE_REFS_CORE Generate MATLAB reference solutions for the Python port
%   make_refs_core() runs all core cases; make_refs_core({'tut1_mix'}) runs
%   a subset. Results are written to python/validation/refs/<case>.mat

here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..', '..');           % openstream repo root
addpath(root);
addpath(here);
inp = fullfile(root, 'inputs');
outDir = fullfile(here, '..', 'refs');
if ~isfolder(outDir), mkdir(outDir); end
tmpDir = fullfile(tempdir, 'osx_refs_sessions');
if ~isfolder(tmpDir), mkdir(tmpDir); end

if nargin < 1
    caseNames = {'tut1_mix','tut1_tf','obs_mfval'};
end

warning('off','all');

for c = 1:numel(caseNames)
    name = caseNames{c};
    fprintf('=== %s ===\n', name);
    t0 = tic;
    switch name
        case 'tut1_mix'
            is = mkInput(inp, tmpDir, 'TUTORIAL1','DEFAULT','TUTORIAL1','bc_tutorial1.inp');
            s = Solvers.Mixture.MixtureSolver(is); s.solve();
        case 'tut1_tf'
            is = mkInput(inp, tmpDir, 'TUTORIAL1','DEFAULT','TUTORIAL1','bc_tutorial1.inp');
            m = Solvers.Mixture.MixtureSolver(is); m.solve();
            s = Solvers.ThreeField.ThreeFieldSolver(is, m); s.solve();
        case 'tut1_twf'
            is = mkInput(inp, tmpDir, 'TUTORIAL1','DEFAULT','TUTORIAL1','bc_tutorial1.inp');
            m = Solvers.Mixture.MixtureSolver(is); m.solve();
            s = Solvers.TwoFluid.TwoFluidSolver(is, m); s.solve();
        case 'tut1_ff'
            is = mkInput(inp, tmpDir, 'TUTORIAL1','DEFAULT','TUTORIAL1','bc_tutorial1.inp');
            m = Solvers.Mixture.MixtureSolver(is); m.solve();
            s = Solvers.FourField.FourFieldSolver(is, m); s.solve();
        case 'obs_mfval'
            is = Inputs.InputSet( ...
                modelFilePath = fullfile(inp,'models.inp'), modelID = 'MFVALS', ...
                optionsFilePath = fullfile(inp,'options.inp'), optionsID = 'OBS', ...
                geometryFilePath = fullfile(inp,'geom.inp'), geometryID = 'MFVAL_obs', ...
                bcFilePath = fullfile(inp,'bc_mfval_obs.inp'), ...
                obsFilePath = fullfile(inp,'obstruction.inp'), obsIDs = 'LARGEOBS', ...
                sessionParentDir = tmpDir, overwriteSessionFiles = true, LOGMODE = 'NONE');
            s = Solvers.Obstruction.ObstructionSolver(is, 'THREEFIELD');
            s.solve();
            try
                s.solveWallHT();
            catch ME
                fprintf('solveWallHT failed: %s\n', ME.message);
            end
        otherwise
            error('Unknown case %s', name);
    end
    elapsed = toc(t0);
    ref = osx_export(s); %#ok<NASGU>
    save(fullfile(outDir, [name '.mat']), 'ref', 'elapsed', '-v7');
    fprintf('%s done in %.1f s\n', name, elapsed);
end
end

function is = mkInput(inp, tmpDir, modelID, optionsID, geomID, bcFile)
is = Inputs.InputSet( ...
    modelFilePath = fullfile(inp,'models.inp'), modelID = modelID, ...
    optionsFilePath = fullfile(inp,'options.inp'), optionsID = optionsID, ...
    geometryFilePath = fullfile(inp,'geom.inp'), geometryID = geomID, ...
    bcFilePath = fullfile(inp,bcFile), ...
    sessionParentDir = tmpDir, overwriteSessionFiles = true, LOGMODE = 'NONE');
end
