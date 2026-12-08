%REPRODUCE_PAPER Reproduce the numbers and figures of the ICASSP 2027 paper with the fieldgsp library
%
%   S. Muramatsu et al., "Field Graph Signal Processing: Discretizing a Field into a Graph
%   with Data-Driven Mobility," submitted to ICASSP 2027.
%
%   Run from the root of the repository:
%       run examples/icassp2027/reproduce_paper
%   or from MATLAB started in batch mode:
%       matlab -batch "run('examples/icassp2027/reproduce_paper.m')"
%
%   What it does (about 4 minutes on a Linux workstation, R2026b):
%     1. builds the setup of Table 1 (field, regions, points, true mobility, observation sets),
%     2. estimates the mobility from each observation set and computes the sensitivities (Sec. 5.2),
%     3. predicts a new excitation and scores it against the oracle (Sec. 5.3),
%     4. writes Figs. 2-4 as PDF and PNG.
%   The procedure of the paper (Sec. 4) is steps (a)-(e), each a row of Table 1. Steps (a)-(d) use only
%   the field and are done in part 1; step (e) uses the data and is done in parts 2 and 3.
%   examples/icassp2027/README.md lists the classes behind each step.
%   Output: results/icassp2027/ (figures and reproduce_paper.mat). The folder is not tracked.
%
%   Requires Optimization Toolbox (lsqnonlin) and Statistics and Machine Learning Toolbox (pdist2).
%   The scripts that produced the figures of the submitted paper are in code_legacy/; the tests in
%   tests/ check that this library agrees with them.

thisDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(fileparts(thisDir));
addpath(fullfile(rootDir,'code'))
outDir = fullfile(rootDir,'results','icassp2027');
if ~isfolder(outDir), mkdir(outDir); end

% Weakly identified cases (the random set) stop at a bound or at the evaluation limit by design.
% These warnings are expected, so they are silenced here and restored at the end.
warnIds = ["fieldgsp:lsq:atBound","fieldgsp:lsq:notConverged","fieldgsp:lsq:extreme","MATLAB:print:ContentTypeImageSuggested"];
warnState = arrayfun(@(id) warning('off',id),warnIds);
restoreWarnings = onCleanup(@() arrayfun(@(s) warning(s),warnState));

%% 1. Setup (Table 1): steps (a)-(d) of the procedure, from the field alone
setup = fieldgsp.experiment.MobilitySetup();     % defaults = the setup of the paper
c = setup.build();                               % (a) field -> (b) regions -> (c) points, edges (and the true mobility, GFT) -> (d) observation sets

N = size(c.pts,1); B = c.numRegion(); P = c.numParam();
M = numel(c.sets(1).idx); J = setup.numTime; dt = 0.05;
paramName = ["bed","slp","w2","w3","w4","kappa_b"];
fprintf('\n== Table 1: simulation setup\n');
fprintf('(a) field     channel slope %g, T = %g, k = %d neighbors, kernel scale %g x median neighbor distance\n', ...
    setup.chanSlope,setup.temperature,setup.numNeighbors,setup.kernelScale);
fprintf('(b) regions   B = %d (%s), P = %d mobility parameters\n',B,strjoin(string(c.regions.name),', '),P);
fprintf('(c) points    N = %d uniform (seed %d); true mobility: river %g, banks %g, land %g\n', ...
    N,setup.seedPoints,setup.riverValue,setup.leveeMob,setup.outsideValue);
fprintf('(d) sensors   M = %d; J = %d samples at dt = %g; noise 0 and 1%%\n',M,J,dt);
fprintf('(e) estimator nonlinear least squares in log kappa (lsqnonlin), starts kappa = %g, 1, %g\n', ...
    setup.kappaInit,1/setup.kappaInit);
regionShort = paramName(1:B);
for is = 1:numel(c.sets)
    fprintf('    %-7s set: vertices %s in regions %s\n',c.sets(is).rule,mat2str(c.sets(is).idx(:).'), ...
        strjoin(regionShort(c.lab(c.sets(is).idx)),' '));
end

%% 2. Step (e), mobility: estimation without noise and sensitivity (Sec. 5.2, Fig. 4(a))
estOut = fieldgsp.experiment.EstimationExperiment().run(c);
fprintf('\n== Estimated mobility, noise-free, uniform excitation, dt = %g  (true: %s)\n',dt,mat2str(round(c.kappaRef.',3)));
for r = estOut.results
    if r.dt == dt && strcmp(r.f0,c.f0name{1})
        fprintf('    %-12s kappaHat = %-44s rel. err. %.2g, sigma_min %.2g\n',r.set,mat2str(round(r.kappaHat.',3)),r.relErr,r.sv(end));
    end
end

%% 3. Step (e), prediction: against the oracle (Sec. 5.3, Fig. 4(b))
%   E(set, method, 3) = eps_f and E(set, method, 5) = eps_p for the new excitation at all N points.
noiseList = [0 0.01];
predOut = cell(size(noiseList));
for in = 1:numel(noiseList)
    pe = fieldgsp.experiment.PredictionExperiment();
    pe.dt = dt; pe.noiseRel = noiseList(in);     % all predictors of the paper, all observation sets
    predOut{in} = pe.run(c);
    out = predOut{in};
    fprintf('\n== Prediction of the new excitation, noise %g%%\n',100*noiseList(in));
    fprintf('    %-8s %-18s %10s %10s\n','set','predictor','eps_f','eps_p');
    for is = 1:numel(out.useSets)
        for im = 1:numel(out.methods)
            fprintf('    %-8s %-18s %10.3g %10.3g\n',out.useSets(is),out.methods{im},out.E(is,im,3),out.E(is,im,5));
        end
        fprintf('    %-8s proposed kappaHat = %s\n',out.useSets(is),mat2str(round(out.kappaHat{is}(:).',3)));
    end
end

% The numbers quoted in Sec. 5.3 (proposed method "field+kappa_b", greedy set)
ig = find(predOut{1}.useSets == "greedy");
kh = predOut{2}.kappaHat{ig}(:).';
fprintf('\n== Sec. 5.3, greedy set, proposed method\n');
fprintf('    noise 0 : eps_f = %.2g, eps_p = %.2g\n',predOut{1}.E(ig,1,3),predOut{1}.E(ig,1,5));
fprintf('    noise 1%%: eps_f = %.2g%%, eps_p = %.2g%%, kappa_b = %.3f (true %.2g), regions within %.1f%%\n', ...
    100*predOut{2}.E(ig,1,3),100*predOut{2}.E(ig,1,5),kh(P),c.kappaRef(P),100*max(abs(kh(1:B)-c.kappaRef(1:B).')./c.kappaRef(1:B).'));

%% 4. Figures 2-4
fig2 = fieldgsp.figures.fieldGftFigure(c,outDir);
fig3 = fieldgsp.figures.mobilityFigure(c,estOut,predOut{2},outDir);        % Fig. 3(c) uses the 1% noise prediction
fig4 = fieldgsp.figures.errorsFigure(c,estOut,predOut{1},outDir);          % Fig. 4(b) of the submitted paper: noise-free
fig4r = fieldgsp.figures.errorsFigure(c,estOut,predOut{2},outDir,'sensDt',dt);   % Fig. 4 of the revised paper: 1% noise in (b), sensitivity of the dt = 0.05 record in (a)
fprintf('\n== Figures\n    Fig. 2  %s\n    Fig. 3  %s\n    Fig. 4 (submitted)  %s\n    Fig. 4 (revised)    %s\n',fig2,fig3,fig4,fig4r);

kappaRef = c.kappaRef; sets = c.sets;
save(fullfile(outDir,'reproduce_paper.mat'),'setup','kappaRef','sets','estOut','predOut','noiseList');
fprintf('    saved %s\n',fullfile(outDir,'reproduce_paper.mat'));
