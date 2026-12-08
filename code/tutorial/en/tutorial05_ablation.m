%[text] # Tutorial 5: Ablation and extension
%[text] The parts exist so that one part or setting can be changed and its effect measured (ablation). Here `Ablation.sweep` makes a table that changes one setting at a time. We also fix the observation set to separate the effects, try an observation rule of our own, and finally show how to add a part as a class.
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "Run this from the root of the FieldGSP repository or from code/tutorial/en")
addpath(cands(k))
warning("off", "fieldgsp:lsq:atBound"); warning("off", "fieldgsp:lsq:notConverged"); warning("off", "fieldgsp:lsq:extreme")
%%
%[text] ## Changing one setting at a time
%[text] A variant is given by a name and the name–value pairs passed to `MobilitySetup.with`. For each variant the stage is rebuilt, the proposed method `field+kappa_b` is trained on the `greedy` set, and $ \\varepsilon\_f $ and $ \\varepsilon\_p $ of the new excitation are measured ($ \\Delta t = 0.05 $ and 1% noise as in Tutorial 4).
base = fieldgsp.experiment.MobilitySetup();
variants = {"k=6", {'numNeighbors',6}; "T=0.1", {'temperature',0.1}; "no levee", {'leveeMob',0.8}};
tbl = fieldgsp.experiment.Ablation.sweep(base, variants, 'dt',0.05, 'noiseRel',0.01, ...
    'predictors',"field+kappa_b", 'sets',"greedy");
tbl(:, 1:5)
%[text] `regionsSeen` lists the regions contained in the observation set and `sigmaMin` is the smallest singular value of the sensitivity matrix; both columns are there to prevent misreading the table. For `k=6`, for example, the error grows to 28%, but $ \\sigma\_{\\min} $ also drops by two orders. Changing the number of neighbours changes the nominal GFT, and with it the points chosen by `greedy`, so this degradation mixes the effect of the kernel with that of the set.
%%
%[text] ## Fixing the observation set to separate the effects
%[text] For variants with the same point realization, passing the baseline observation points to `'fixedSet'` uses the same 5 points in every variant. This removes the change of the set and shows the effect of the kernel or the temperature itself.
idx0 = base.build().observationSet("greedy");
tblFixed = fieldgsp.experiment.Ablation.sweep(base, variants, 'dt',0.05, 'noiseRel',0.01, ...
    'predictors',"field+kappa_b", 'fixedSet', idx0);
tblFixed(:, 1:5)
%[text] With the set fixed, $ \\varepsilon\_f $ of `k=6` drops from 28% to 2.9%, and $ \\sigma\_{\\min} $ is larger than at the baseline. Most of the degradation in the previous table came not from the kernel itself but from the change of the points chosen by `greedy`.
%%
%[text] ## Trying an observation rule of your own
%[text] The easiest way to try a new rule is to write it as a function and pass its points through `fixedSet`. As an example we write a rule that picks, in each region, the point with the largest $ \\pi $ (Gibbs measure), that is, the lowest point. This is the same idea as the `field` rule of the manuscript and uses only the field and the regions (the function is at the end of this file).
c = base.build();
idxMine = lowestPointPerRegion(c.uval, c.lab)
tblMine = fieldgsp.experiment.Ablation.sweep(base, {}, 'dt',0.05, 'noiseRel',0.01, ...
    'predictors',"field+kappa_b", 'fixedSet', idxMine);
tblMine(:, 1:5)
%[text] Since every one of the 5 regions is seen once, $ \\sigma\_{\\min} $ is 0.012, 8 times that of `greedy` (0.0015), and $ \\varepsilon\_f $ drops from 1.1% to 0.23%. On the other hand $ \\varepsilon\_p $ rises from 0.08% to 0.15%. Which rule is better depends on which error matters more.
%%
%[text] ## Adding it to the parts as a class
%[text] To use a rule you have tried in other experiments, make it a class that inherits from the abstract class and add one line to the factory.
%[text] 1. Create a class inheriting from `SamplingRule` in `code/+fieldgsp/+sampling/` and implement `select(obj, pts, numSample, ctx)`. `ctx` carries `basinInfo` (the partition of the field), `basis` (the GFT basis) and `uval` (the field values)
%[text] 2. Add the name to `names` and `create` of `SamplingRuleFactory`, one line each
%[text] 3. Put it on the stage with `MobilitySetup().with('samplingRules', ["mine","greedy"])`; `PredictionExperiment` and `Ablation` use it unchanged
%[text] 4. Following `spreadRulePicksCenterThenCorner` in `tests/tBasicExamples.m`, write a test on a small point set whose answer you can work out by hand \
%[text] A prediction method is added in the same way through `Predictor` (`fit` → `predict`) and `PredictorFactory`, a mobility model through `MobilityModel` (`edgeMobility`), and a field through `Field` (`value`). The existing classes of each package serve as templates, and the list of parts is in `code/README.md`. When you change the numbers of an existing part, state the intent through the tolerance of the equivalence tests (`tests/t*Equivalence.m`).
%%
%[text] ## Summary
%[text] - `Ablation.sweep(base, variants, ...)` makes a table that changes one setting at a time; `regionsSeen` and `sigmaMin` prevent misreading
%[text] - Fixing the observation set with `'fixedSet'` separates the change of the set from the effect of a part
%[text] - Try a new rule as a function; once settled, inherit from the abstract class and add one line to the factory \
%[text] The full ablation tables at the manuscript settings are made by `code/run_ablation.m` (about 5 minutes).
warning("on", "fieldgsp:lsq:atBound"); warning("on", "fieldgsp:lsq:notConverged"); warning("on", "fieldgsp:lsq:extreme")
%%
function idx = lowestPointPerRegion(uval, lab)
%LOWESTPOINTPERREGION pick, in each region, the point with the smallest field value (vertex numbers in ascending order)
regionIds = unique(lab).';
idx = zeros(numel(regionIds), 1);
for r = regionIds
    cand = find(lab == r);
    [~, im] = min(uval(cand));
    idx(r) = cand(im);
end
idx = sort(idx);
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
