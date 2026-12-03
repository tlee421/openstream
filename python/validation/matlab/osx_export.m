function s = osx_export(obj)
%OSX_EXPORT Convert an OpenSTREAM solver object to a plain struct of arrays
%   Used to generate MATLAB reference data for validating the Python port.
%   Works for MixtureSolver, TwoFluidSolver, ThreeFieldSolver,
%   FourFieldSolver and ObstructionSolver objects.

s = struct();
cls = class(obj);
s.class = cls;
s.STATE = char(obj.STATE);

switch cls
    case 'Solvers.Mixture.MixtureSolver'
        s.Z = obj.Z; s.TIME = obj.TIME; s.DZ = obj.DZ;
        s.mixture = exportMix(obj.mixture);
        s.mixtureInit = exportMix(obj.mixtureInit);
        s.bcHFLUX = obj.boundaryConditions.HFLUX;
    case 'Solvers.ThreeField.ThreeFieldSolver'
        s.Z = obj.Z; s.TIME = obj.TIME;
        s.film = exportFilm(obj.film);
        s.filmInit = exportFilm(obj.filmInit);
        s.drop = exportDrop(obj.drop);
        s.dropInit = exportDrop(obj.dropInit);
        s.mix = osx_export(obj.mixSolver);
    case 'Solvers.TwoFluid.TwoFluidSolver'
        s.Z = obj.Z; s.TIME = obj.TIME;
        s.liquid = exportDrop(obj.liquid); s.liquidInit = exportDrop(obj.liquidInit);
        s.vapor = exportDrop(obj.vapor); s.vaporInit = exportDrop(obj.vaporInit);
    case 'Solvers.FourField.FourFieldSolver'
        s.Z = obj.Z; s.TIME = obj.TIME;
        s.film = exportWave(obj.film); s.filmInit = exportWave(obj.filmInit);
        s.base = exportWave([obj.film.base]); s.baseInit = exportWave([obj.filmInit.base]);
        s.wave = exportWave([obj.film.wave]); s.waveInit = exportWave([obj.filmInit.wave]);
        s.drop = exportDrop(obj.drop); s.dropInit = exportDrop(obj.dropInit);
    case 'Solvers.Obstruction.ObstructionSolver'
        s.axialBounds = obj.axialBounds;
        s.axialBoundIndices = obj.axialBoundIndices;
        s.segmentNumNodes = obj.segmentNumNodes;
        s.spanBounds = obj.spanBounds;
        for i = 1:numel(obj.solutionSets)
            s.(sprintf('seg%d',i)) = osx_export(obj.solutionSets(i).solver);
            s.(sprintf('seg%d_PERIM',i)) = obj.solutionSets(i).inputSet.geometry.PERIM;
        end
        if ~isempty(obj.htSolution)
            s.ht = obj.htSolution;
        end
    otherwise
        % Generic fallback: export public numeric properties
        props = properties(obj);
        for k = 1:numel(props)
            v = obj.(props{k});
            if isnumeric(v), s.(props{k}) = v; end
        end
end
end

function out = exportMix(mixArr)
out = struct([]);
for t = 1:numel(mixArr)
    m = mixArr(t);
    e = struct();
    e.TIME = m.TIME;
    e.W = m.W; e.P = m.P; e.H = m.H;
    e.X = m.X; e.XEQ = m.XEQ; e.VF = m.VF; e.RHO = m.RHO;
    e.U = m.U; e.UP = m.UP;
    e.HFLUX = m.HFLUX;
    e.liqU = m.liquid.U; e.vapU = m.vapor.U;
    e.liqH = m.liquid.H; e.vapH = m.vapor.H;
    e.liqW = m.liquid.W; e.vapW = m.vapor.W;
    e.MRM = m.MRM; e.NEARWALL = m.NEARWALL;
    e.DP = m.DP; e.DPSUM = m.DPSUM; e.MDER = m.MDER; e.ITR = m.ITR;
    e.OAFIDX = m.OAFIDX;
    e.AFFNC = m.AFFNC;
    try
        e.TWALL = m.TWALL;
    catch
        e.TWALL = [];
    end
    if isempty(out), out = e; else, out(t) = e; end
end
end

function out = exportFilm(fArr)
out = struct([]);
for t = 1:numel(fArr)
    f = fArr(t);
    e = struct();
    e.TIME = f.TIME;
    e.W = f.W; e.U = f.U; e.H = f.H;
    e.WL = f.WL; e.THICK = f.THICK;
    e.HFLUX = f.HFLUX; e.MEVAP = f.MEVAP;
    e.ITR = f.ITR;
    if isempty(out), out = e; else, out(t) = e; end
end
end

function out = exportDrop(dArr)
out = struct([]);
for t = 1:numel(dArr)
    d = dArr(t);
    e = struct();
    e.TIME = d.TIME;
    e.W = d.W; e.U = d.U; e.H = d.H;
    e.ITR = d.ITR;
    if isempty(out), out = e; else, out(t) = e; end
end
end

function out = exportWave(wArr)
out = struct([]);
for t = 1:numel(wArr)
    w = wArr(t);
    e = struct();
    props = properties(w);
    for k = 1:numel(props)
        v = w.(props{k});
        if isnumeric(v) || isstruct(v), e.(props{k}) = v; end
    end
    if isempty(out), out = e; else, out(t) = e; end
end
end
