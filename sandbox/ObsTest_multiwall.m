%% ObsTest_multiwall: obstruction (two-track) solver with multi-wall boundary conditions
%
% MFVAL test section as a 36 mm x 12 mm rectangular channel with four walls
% (geometry MFVAL_obs4w, boundary conditions bc_mfval_obs_4wall.inp):
%
%   wall 1: 36 mm, heated     wall 2: 12 mm, unheated
%   wall 3: 36 mm, heated     wall 4: 12 mm, unheated
%
% The obstruction (2.5 mm cylinder at relative location [0.8 0.5]) is placed
% on heated wall 1 (LARGEOBS), then on heated wall 3 (LARGEOBS_W3). For each
% case the script checks that:
%
%   1. the obstruction solver converges
%   2. segments 1 and 2 have the boundary condition heat flux on every wall
%      (heated walls POWER/(heated area), unheated walls 0)
%   3. in segment 3 both tracks of the obstructed wall keep that wall's heat
%      flux and the other walls are unchanged
%   4. the film flow of the obstructed wall is conserved at the track split
%      and the film flow of the other walls passes through unchanged
%   5. solveWallHT runs and the dry wake is not wider than the wall
%
% Walls 1 and 3 are interchangeable (both border walls 2 and 4), so finally
%
%   6. the run with the obstruction on wall 3 equals the run with the
%      obstruction on wall 1 after swapping walls 1 and 3 (film flow rate and
%      velocity in every segment, dry wake width, wall temperature)
%
% With makePlots = true, plotz is shown for every wall and the wall
% temperature for each case. Run from the openstream folder. The script
% errors at the end if any check fails.

clear; close all;
makePlots = true;                                                          % plot each wall with plotz
tol = 1e-10;                                                               % relative tolerance of the conservation checks
tolSym = 1e-6;                                                             % relative tolerance of the symmetry check

cases = struct('obsID', {"LARGEOBS", "LARGEOBS_W3"}, 'obsWall', {1, 3});
nFail = 0;
res = struct([]);

for c = 1:numel(cases)
    obsWall = cases(c).obsWall;
    fprintf('\n===== Obstruction %s on wall %d =====\n', cases(c).obsID, obsWall);
    inputSet = Inputs.InputSet( ...
        modelFilePath='./inputs/models.inp', modelID='MFVALS', ...
        optionsFilePath='./inputs/options.inp', optionsID='OBS', ...
        geometryFilePath='./inputs/geom.inp', geometryID='MFVAL_obs4w', ...
        bcFilePath='./inputs/bc_mfval_obs_4wall.inp', obsFilePath='./inputs/obstruction.inp', ...
        obsIDs=cases(c).obsID, LOGMODE='NONE', sessionParentDir=tempdir, overwriteSessionFiles=true);

    % Expected heat flux per wall from the boundary conditions
    perim = inputSet.geometry.PERIM;
    bc = inputSet.bc(1);
    wpower = reshape(bc.WPOWER, numel(bc.WMESH), []);
    qWall = bc.POWER*wpower(1,:)/sum(perim.*sum(wpower.*bc.WMESH(:),1));  % [W/m^2] (uniform axial shape)
    fprintf('  walls [%s] mm, heat flux [%s] W/m^2\n', num2str(1e3*perim), num2str(qWall));

    s = Solvers.Obstruction.ObstructionSolver(inputSet, 'THREEFIELD');
    s.solve();

    % 1. Convergence
    nFail = nFail + check(s.STATE == Solvers.SolverState.SOLVEDCONVERGED, ...
        sprintf('solver converged (STATE %s)', string(s.STATE)));

    % 2.-3. Heat flux per wall / track in each segment
    for k = 1:3
        q = s.solutionSets(k).solver.mixSolver.mixture(end).HFLUX(2:end,:);
        if k < 3
            qExp = qWall;
        else
            qExp = [qWall(1:obsWall) qWall(obsWall) qWall(obsWall+1:end)];  % wall obsWall -> free stream + wake track
        end
        ok = size(q,2) == numel(qExp);
        if ok, err = max(abs(q - qExp), [], 'all')/max(qExp); else, err = NaN; end
        nFail = nFail + check(ok && err < tol, ...
            sprintf('segment %d heat flux per wall/track [%s] W/m^2 (max rel. error %.1e)', k, num2str(qExp), err));
    end

    % 4. Film flow at the track split
    W2 = s.solutionSets(2).solver.film(end).W(end,:);                     % segment 2 outlet
    W3 = s.solutionSets(3).solver.film(end).W(1,:);                       % segment 3 inlet
    errSplit = abs((W3(obsWall) + W3(obsWall+1))/W2(obsWall) - 1);
    nFail = nFail + check(errSplit < tol, sprintf( ...
        'film flow of wall %d conserved at the split: %.6g = %.6g (free stream) + %.6g (wake) kg/s', ...
        obsWall, W2(obsWall), W3(obsWall), W3(obsWall+1)));
    others = setdiff(1:numel(perim), obsWall);
    others3 = others + (others > obsWall);                                 % walls after the split shift by one
    errOther = max(abs(W3(others3)./W2(others) - 1));
    nFail = nFail + check(errOther < tol, sprintf( ...
        'film flow of walls [%s] unchanged at the split: [%s] kg/s', num2str(others), num2str(W2(others), '%.6g  ')));

    % 5. Wall heat transfer and dry wake width
    s.solveWallHT();
    dw = s.DRYWAKEW();
    nFail = nFail + check(all(dw >= 0 & dw <= perim(obsWall)) && all(isfinite(s.htSolution.centerTemp)), ...
        sprintf('solveWallHT: wake track %.2f mm, max dry wake %.2f mm (wall %.0f mm), max centreline T %.2f C', ...
        1e3*s.inputSet(3).geometry.PERIM(obsWall+1), 1e3*max(dw), 1e3*perim(obsWall), max(s.htSolution.centerTemp)));

    % Results for the symmetry check
    for k = 1:3
        res(c).W{k} = s.solutionSets(k).solver.film(end).W;
        res(c).U{k} = s.solutionSets(k).solver.film(end).U;
    end
    res(c).dryWake = dw;
    res(c).centerTemp = s.htSolution.centerTemp;

    % Plots, one figure per wall
    if makePlots
        for w = 1:numel(perim)
            s.plotz('display', {'HFLUX','W','U','THICK'}, 'wall', w, 'obstructions', true);
        end
        s.plotWallTemperature();
    end
end

% 6. Symmetry: obstruction on wall 3 = obstruction on wall 1 with walls 1 and 3 swapped
fprintf('\n===== Symmetry: obstruction on wall 3 vs wall 1 =====\n');
swap = {[3 2 1 4], [3 2 1 4], [3 4 2 1 5]};                                % columns of the wall-3 run in wall-1 order, per segment
relDiff = @(a, b) max(abs(a - b), [], 'all')/max(abs(b), [], 'all');
for k = 1:3
    dW = relDiff(res(2).W{k}(:,swap{k}), res(1).W{k});
    dU = relDiff(res(2).U{k}(:,swap{k}), res(1).U{k});
    nFail = nFail + check(dW < tolSym && dU < tolSym, ...
        sprintf('segment %d film W and U match (max rel. diff %.1e, %.1e)', k, dW, dU));
end
dD = relDiff(res(2).dryWake, res(1).dryWake);
dT = max(abs(res(2).centerTemp - res(1).centerTemp));
nFail = nFail + check(dD < tolSym && dT < 1e-6, ...
    sprintf('dry wake width and wall temperature match (rel. diff %.1e, max |dT| %.1e K)', dD, dT));

% Summary
if nFail == 0
    fprintf('\nAll multi-wall obstruction checks passed.\n');
else
    error('ObsTest_multiwall:failed', '%d multi-wall obstruction check(s) failed.', nFail);
end

function failed = check(ok, msg)
%CHECK Print a PASS/FAIL line; return 1 if the check failed
    if ok, fprintf('  PASS  %s\n', msg); else, fprintf(2, '  FAIL  %s\n', msg); end
    failed = double(~ok);
end
