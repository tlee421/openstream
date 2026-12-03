function make_refs_matrix(onlyNames)
%MAKE_REFS_MATRIX Run every case of python/validation/cases.json in MATLAB
%   Results are written to python/validation/refs/matrix/<name>.mat. Cases
%   that error are recorded with their error message so that the Python
%   port can verify it fails in the same way.

here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..', '..');
addpath(root); addpath(here);
cases = jsondecode(fileread(fullfile(here, '..', 'cases.json')));
outDir = fullfile(here, '..', 'refs', 'matrix');
if ~isfolder(outDir), mkdir(outDir); end
tmpDir = fullfile(tempdir, 'osx_refs_sessions');
if ~isfolder(tmpDir), mkdir(tmpDir); end
warning('off','all');
for c = 1:numel(cases)
    cs = cases(c);
    if nargin > 0 && ~any(strcmp(onlyNames, cs.name)), continue; end
    fprintf('=== %s ===\n', cs.name);
    t0 = tic; err = ''; ref = struct();
    try
        args = {'modelFilePath', fullfile(root, cs.modelsFile), 'modelID', cs.modelID, ...
            'optionsFilePath', fullfile(root,'inputs','options.inp'), 'optionsID', cs.optionsID, ...
            'geometryFilePath', fullfile(root,'inputs','geom.inp'), 'geometryID', cs.geometryID, ...
            'bcFilePath', fullfile(root, cs.bcFile), 'sessionParentDir', tmpDir, ...
            'overwriteSessionFiles', true, 'LOGMODE', 'NONE'};
        if ~isempty(cs.obsID)
            args = [args, {'obsFilePath', fullfile(root,'inputs','obstruction.inp'), 'obsIDs', cs.obsID}]; %#ok<AGROW>
        end
        is = Inputs.InputSet(args{:});
        switch cs.solver
            case 'MIXTURE'
                s = Solvers.Mixture.MixtureSolver(is); s.solve();
            case 'TWOFLUID'
                m = Solvers.Mixture.MixtureSolver(is); m.solve();
                s = Solvers.TwoFluid.TwoFluidSolver(is, m); s.solve();
            case 'THREEFIELD'
                m = Solvers.Mixture.MixtureSolver(is); m.solve();
                s = Solvers.ThreeField.ThreeFieldSolver(is, m); s.solve();
            case 'FOURFIELD'
                m = Solvers.Mixture.MixtureSolver(is); m.solve();
                s = Solvers.FourField.FourFieldSolver(is, m); s.solve();
            case 'OBSTRUCTION'
                s = Solvers.Obstruction.ObstructionSolver(is, 'THREEFIELD'); s.solve();
                try, s.solveWallHT(); catch ME2, fprintf('wallHT: %s\n', ME2.message); end
        end
        ref = osx_export(s);
        if ~strcmp(cs.solver,'MIXTURE') && ~strcmp(cs.solver,'OBSTRUCTION')
            ref.mix = osx_export(m);
        end
    catch ME
        err = ME.message;
        fprintf('ERROR: %s\n', err);
    end
    elapsed = toc(t0); %#ok<NASGU>
    save(fullfile(outDir, [cs.name '.mat']), 'ref', 'err', 'elapsed', '-v7');
    fprintf('%s done in %.1f s\n', cs.name, elapsed);
end
end
