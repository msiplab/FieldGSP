%RUN_ABLATION Ablation measuring the effect of each component (starting from the setup of the paper, change one setting at a time and compare the prediction error)
%
%   Run: from the repository root,  addpath('code'); run_ablation
%   Reference: the setup of the paper (N = 100, k = 10, T = 0.07, chanSlope = 0.3, Δt = 0.05, noise 1%, greedy observation set, proposed method).
%   eps_f / eps_p in each table are the errors relative to the oracle for a new excitation (Sec. 5.3 of the paper, all N points).
%   Results are saved to results/ablation_<date>.mat.
%
%   Reading the tables: regionsSeen is the regions contained in the observation set (1 = bed, 2 = slp, 3..5 = w2..w4), sigmaMin is the smallest singular value of the sensitivity matrix.
%   A row where κ hits the bound 2e-9 (lower bound) has no observation point that sees that region (Proposition 2). When a variant changes the nominal GFT, the greedy set changes too.
%
%     (1) observation set     greedy / field rule / random (Proposition 2: an unseen region produces error)
%     (2) mobility model      removing the bank κ_b (ifacePairs = []) puts the true value outside the model family
%     (3) graph kernel        number of neighbors k and multiplier of the scale ε (coarseness of the field discretization)
%     (4) temperature T       sharpness of the Gibbs measure (the partition into regions may also change)
%     (5) region split        depth of the channel bed, depthDelta
%     (6) record and noise    Δt and the noise level
%     (7) point realization   seed of the point process
%     (8) Chebyshev           nodes including / excluding the endpoints (the difference should be on the order of the truncation error)

clear
thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir)
resultDir = fullfile(thisDir,'..','results');
base = fieldgsp.experiment.MobilitySetup();
common = {'dt',0.05,'noiseRel',0.01,'predictors',"field+kappa_b"};
warning('off','fieldgsp:lsq:atBound'); warning('off','fieldgsp:lsq:notConverged'); warning('off','fieldgsp:lsq:extreme');
tables = struct();

fprintf('\n(1) Observation set (reference setup, proposed method)\n');
c = base.build(); pe = fieldgsp.experiment.PredictionExperiment(); pe.dt = 0.05; pe.noiseRel = 0.01; pe.predictors = "field+kappa_b";
out = pe.run(c);
seen = arrayfun(@(nm) strjoin(string(unique(c.lab(c.observationSet(nm))).'),","),out.useSets(:));
tables.observationSet = table(out.useSets(:),squeeze(out.E(:,1,3)),squeeze(out.E(:,1,5)),seen,cellfun(@(k) k(:).',out.kappaHat,'UniformOutput',false), ...
    'VariableNames',{'set','eps_f','eps_p','regionsSeen','kappaHat'});
disp(tables.observationSet)

sweeps = {
 'mobilityModel', {"no kappa_b (ifacePairs=[])",{'ifacePairs',zeros(0,2)}; "levee 0.5",{'leveeMob',0.5}; "levee 0.8 (no levee)",{'leveeMob',0.8}}
 'kernel',        {"k=6",{'numNeighbors',6}; "k=14",{'numNeighbors',14}; "eps x1.0",{'kernelScale',1.0}; "eps x2.0",{'kernelScale',2.0}}
 'temperature',   {"T=0.05",{'temperature',0.05}; "T=0.10",{'temperature',0.10}}
 'regions',       {"depthDelta=0.5",{'depthDelta',0.5}; "depthDelta=1.0",{'depthDelta',1.0}}
 'realization',   {"seed 1",{'seedPoints',1}; "seed 2",{'seedPoints',2}; "seed 3",{'seedPoints',3}}
 'chebyshev',     {"gauss nodes",{'chebNodes',"gauss"}; "degree 32",{'chebDegree',32}}
};
for q = 1:size(sweeps,1)
    fprintf('\n(%d) %s\n',q+1,sweeps{q,1});
    tbl = fieldgsp.experiment.Ablation.sweep(base,sweeps{q,2},common{:},'sets',"greedy");
    tables.(sweeps{q,1}) = tbl; disp(tbl)
end

fprintf('\n(3b) Kernel and temperature: observation set fixed to the greedy set of the reference (separates the change of the set from the effect of the component)\n');
idxFixed = c.observationSet("greedy");
tables.kernelFixedSet = fieldgsp.experiment.Ablation.sweep(base, ...
    {"k=6",{'numNeighbors',6}; "k=14",{'numNeighbors',14}; "eps x1.0",{'kernelScale',1.0}; "eps x2.0",{'kernelScale',2.0}; ...
     "T=0.05",{'temperature',0.05}; "T=0.10",{'temperature',0.10}; "degree 32",{'chebDegree',32}}, common{:},'fixedSet',idxFixed);
disp(tables.kernelFixedSet)

fprintf('\n(7) Record and noise (reference case, greedy)\n');
rows = {}; 
for dt = [0.05 0.5]
    for nz = [0 0.01 0.05]
        pe = fieldgsp.experiment.PredictionExperiment(); pe.dt = dt; pe.noiseRel = nz; pe.predictors = "field+kappa_b"; pe.sets = "greedy";
        out = pe.run(c); rows(end+1,:) = {dt,nz,out.E(1,1,3),out.E(1,1,5),out.kappaHat{1}(:).'}; %#ok<AGROW>
    end
end
tables.recordAndNoise = cell2table(rows,'VariableNames',{'dt','noiseRel','eps_f','eps_p','kappaHat'});
disp(tables.recordAndNoise)

save(fullfile(resultDir,sprintf('ablation_%s.mat',datestr(now,'yyyymmdd'))),'tables','base'); %#ok<TNOW1,DATST>
fprintf('Saved: %s\n',fullfile(resultDir,sprintf('ablation_%s.mat',datestr(now,'yyyymmdd')))); %#ok<TNOW1,DATST>
