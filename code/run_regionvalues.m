%RUN_REGIONVALUES Estimation and prediction when the true mobility differs by region (additional experiment for the supplement, 2026-12-01)
%
%   Run: from the repository root,  addpath('code'); run_regionvalues
%   The true mobility in the paper takes 3 values (river 4, levee 0.2, uniform 0.8 outside the channel); the estimation does not use this and finds 6 values independently.
%   Here the 0.8 outside the channel is changed per region (slp, w2, w3, w4 = regionValues), and the same estimation and prediction are run and listed alongside the setup of the paper.
%   The estimation model (constant per region + levee) is unchanged, so the true value remains in the model family.
%   Settings: Δt = 0.05, noise 0 and 1%, observation sets by field rule / greedy / random, proposed method (field+kappa_b).
%   Output: results/regionvalues_<date>.mat (the table tab and the true value kappaRef of each case).
%   Region indices: 1 = bed (channel bed), 2 = slp (slopes), 3..5 = w2..w4 (wells), 6 = levee κ_b.

clear
thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir)
resultDir = fullfile(thisDir,'..','results');
warning('off','fieldgsp:lsq:atBound'); warning('off','fieldgsp:lsq:notConverged'); warning('off','fieldgsp:lsq:extreme');

base = fieldgsp.experiment.MobilitySetup();
cases = {
    "manuscript (outside 0.8)", base
    "regional (slp 0.8, w2 0.5, w3 1.5, w4 0.3)", base.with('regionValues',[0.8 0.5 1.5 0.3])
    };
noiseList = [0 0.01];
paramName = ["bed","slp","w2","w3","w4","levee"];

rows = {};
kappaRefAll = struct();
for ic = 1:size(cases,1)
    c = cases{ic,2}.build();
    kappaRefAll.(sprintf('case%d',ic)) = c.kappaRef;
    fprintf('\n== %s\n   true value kappaRef = %s\n',cases{ic,1},mat2str(round(c.kappaRef.',3)));
    for nz = noiseList
        pe = fieldgsp.experiment.PredictionExperiment(); pe.dt = 0.05; pe.noiseRel = nz; pe.predictors = "field+kappa_b";
        out = pe.run(c);
        for is = 1:numel(out.useSets)
            kh = out.kappaHat{is}(:).';
            relB = abs(kh - c.kappaRef(:).')./c.kappaRef(:).';
            seen = strjoin(string(unique(c.lab(c.observationSet(out.useSets(is))))).',",");
            fprintf('   noise %-4g %-7s eps_f %9.3g  eps_p %9.3g  kappaHat %s  maxRelErr %.3g (%s)\n',nz,out.useSets(is), ...
                out.E(is,1,3),out.E(is,1,5),mat2str(round(kh,3)),max(relB),paramName(find(relB==max(relB),1)));
            rows(end+1,:) = {string(cases{ic,1}),nz,out.useSets(is),seen,out.E(is,1,3),out.E(is,1,5),c.kappaRef(:).',kh,relB}; %#ok<SAGROW>
        end
    end
end
tab = cell2table(rows,'VariableNames',{'truth','noise','set','regionsSeen','eps_f','eps_p','kappaTrue','kappaHat','relErr'});
disp(tab(:,1:6))
fn = fullfile(resultDir,sprintf('regionvalues_%s.mat',string(datetime('today','Format','yyyyMMdd'))));
save(fn,'tab','kappaRefAll','paramName','noiseList');
fprintf('Saved: %s\n',fn);
