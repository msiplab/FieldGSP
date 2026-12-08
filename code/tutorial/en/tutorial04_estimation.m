%[text] # Tutorial 4: Estimation and prediction
%[text] On the stage assembled in Tutorial 3 we estimate the six mobility parameters from the time series at the 5 points of an observation set. Whether they can be estimated depends on where the points are, and this can be read from the singular values of the sensitivity matrix. Finally we predict the response to a different excitation with the estimated mobility and compare the errors with competing methods.
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "Run this from the root of the FieldGSP repository or from code/tutorial/en")
addpath(cands(k))
c = fieldgsp.experiment.MobilitySetup().build();
%%
%[text] ## Observation: a uniform random excitation at 5 points over 72 times
%[text] The training excitation $ \\mathbf{f}\_0 $ is uniform random numbers at all points (`c.f0{1}`). We evolve it with the true GFT and record only the 5 points of the observation set every $ \\Delta t = 0.05 $ for 72 times. First we use noise-free observations.
tList = 0.05*(1:72);
f0 = c.f0{1};
idxG = c.observationSet("greedy");
Y = c.gftTrue.trajectory(f0, tList, idxG);
size(Y)
%%
%[text] ## Estimation: nonlinear least squares in the log mobility
%[text] `MobilityEstimator` bundles the chain parameters $ \\theta $ → model mobility → GFT → trajectory at the observed points → residual. `fit` solves a nonlinear least-squares problem in $ \\log\\theta $ (`lsqnonlin`) from the three starts $ \\kappa \\equiv 2, 1, 1/2 $ and takes the solution with the smallest residual.
est = c.estimator();
thetaHat = est.fit(Y, f0, tList, idxG);
result = array2table([c.kappaRef.'; thetaHat.'], 'VariableNames', ...
    {'bed','slopes','well2','well3','well4','kappa_b'}, 'RowNames', {'true','greedy'})
%[text] Because the true mobility lies in the model class, all six parameters are recovered exactly without noise. The `greedy` set has no point on the slopes or on well 2, yet the estimate succeeds, because the mobility of those regions still affects the time series at the observed points.
%%
%[text] ## When the parameters are identifiable: singular values of the sensitivity matrix
%[text] The sensitivity matrix $ J $ is the derivative of every entry of the observations $ Y $ with respect to $ \\log\\theta\_i $; `est.sensitivity` computes it. The smaller its smallest singular value $ \\sigma\_{\\min} $, the less a combination of parameters is visible in the observations. We compare the three observation sets. Estimating with `random` can raise a warning that a parameter "reached the bound"; it tells us the parameter is not identified, so here we silence it and check the table instead.
warning("off", "fieldgsp:lsq:atBound"); warning("off", "fieldgsp:lsq:notConverged")
rules = ["field","greedy","random"];
sigmaMin = zeros(3,1); kappaHat = zeros(3,6);
for ir = 1:3
    idx = c.observationSet(rules(ir));
    Yr = c.gftTrue.trajectory(f0, tList, idx);
    kappaHat(ir,:) = est.fit(Yr, f0, tList, idx).';
    sv = svd(est.sensitivity(c.kappaRef, f0, tList, idx));
    sigmaMin(ir) = sv(end);
end
warning("on", "fieldgsp:lsq:atBound"); warning("on", "fieldgsp:lsq:notConverged")
table(rules.', sigmaMin, kappaHat, 'VariableNames', {'set','sigmaMin','kappaHat'})
%[text] `field` and `greedy` have $ \\sigma\_{\\min} $ of $ 10^{-3} $ or more and are estimated correctly. `random` has $ 3\\times10^{-5} $, two orders smaller, and $ \\kappa $ of well 3 sticks to the lower bound $ e^{-20} \\approx 2\\times10^{-9} $. The `random` set has no point that sees well 3, so the mobility of that region hardly appears in the observations (Proposition 2 of the manuscript). The `field` rule, one point per region, is determined by the field alone and does not use the graph.
%%
%[text] ## Prediction: a new excitation and the error definitions
%[text] The purpose of the estimate is prediction. We predict the response at all points to an excitation different from training (a Gaussian bump on the upstream channel, `c.f0{2}`) and compare it with the oracle (the true GFT). There are two errors:
%[text] - signal error $ \\varepsilon\_f = \\|\\hat F - F\\|\_F / \\|F - f\_{\\mathrm{eq}}\\|\_F $: relative to the variation about the equilibrium value
%[text] - water error $ \\varepsilon\_p = \\|\\Pi(\\hat F - F)\\|\_1 / \\|\\Pi(F - f\_{\\mathrm{eq}})\\|\_1 $: the total amount of misplaced water ($ \\Pi = \\mathrm{diag}(\\pi) $) \
%[text] `PredictionExperiment` adds relative noise to the training observations, runs `fit` and `predict` for each method, and tabulates the errors. The 11 methods of the manuscript take about 25 seconds, so here we use 4 methods and 2 sets with 1% noise:
%[text] - `field+kappa_b`: the proposed method (graph of the field + region constants and bank mobility)
%[text] - `field kappa=1`: graph of the field without estimating the mobility
%[text] - `dist.+kappa`: a distance graph that ignores the field + a uniform mobility
%[text] - `DMD on S`: a linear predictor built from the time series at the observed points only (it predicts only at those points) \
warning("off", "fieldgsp:lsq:atBound"); warning("off", "fieldgsp:lsq:notConverged"); warning("off", "fieldgsp:lsq:extreme")
pe = fieldgsp.experiment.PredictionExperiment();
pe.dt = 0.05; pe.noiseRel = 0.01;
pe.sets = ["greedy","random"];
pe.predictors = ["field+kappa_b","field kappa=1","dist.+kappa","DMD on S"];
pred = pe.run(c);
warning("on", "fieldgsp:lsq:atBound"); warning("on", "fieldgsp:lsq:notConverged"); warning("on", "fieldgsp:lsq:extreme")
epsF = array2table(pred.E(:,:,3), 'VariableNames', pred.methods, 'RowNames', cellstr(pred.useSets))
epsP = array2table(pred.E(:,:,5), 'VariableNames', pred.methods, 'RowNames', cellstr(pred.useSets))
%[text] The first table is $ \\varepsilon\_f $ and the second is $ \\varepsilon\_p $ (`DMD on S` cannot predict outside the observed points, so its $ \\varepsilon\_p $ is NaN). With the `greedy` set the proposed method gives $ \\varepsilon\_f \\approx 1\\% $ and $ \\varepsilon\_p \\approx 0.08\\% $, the values of Table 1 and Fig. 4(b) of the manuscript. `field kappa=1`, which does not estimate the mobility, is around 40%, and `dist.+kappa`, which ignores the field, has errors as large as the variation itself. With the `random` set the $ \\varepsilon\_f $ of the proposed method degrades to 38%, while $ \\varepsilon\_p $ stays at 0.02%: almost no water goes to the unidentified well 3 (its mass under $ \\pi $ is small), so it does not matter for predicting the water.
%%
%[text] ## Figure: prediction outside the observed points
%[text] We compare the response to the new excitation at a point not in the observation set. The proposed method (dashed) nearly coincides with the oracle (solid).
idxOut = setdiff(1:size(c.pts,1), idxG);
[~, iw] = max(abs(pred.Fnew(idxOut,end) - pred.Fnew(idxOut,1))); n = idxOut(iw);
Qg = pred.Qall{1};
plot(pred.tNew, pred.Fnew(n,:), "k-", "LineWidth", 1.5); hold on
plot(pred.tNew, Qg{1}(n,:), "--", "LineWidth", 1.5)
plot(pred.tNew, Qg{2}(n,:), ":", "LineWidth", 1.5)
plot(pred.tNew, Qg{3}(n,:), "-.", "LineWidth", 1.2); hold off
legend(["oracle", pred.methods(1:3)], "Location", "best", "Interpreter", "none")
xlabel("t"); ylabel("f(t) at x_{" + n + "}"); title("prediction at x_{" + n + "} outside the observation set (greedy, 1% noise)")
%%
%[text] ## Summary
%[text] - `MobilityEstimator.fit` is least squares in $ \\log\\kappa $ from three starts; without noise it recovers the truth exactly
%[text] - Identifiability is read from the smallest singular value of the sensitivity matrix; $ \\kappa $ of a region that is not seen sticks to a bound
%[text] - The errors are $ \\varepsilon\_f $ (signal) and $ \\varepsilon\_p $ (water): `E(set, method, 3)` and `E(set, method, 5)` of `PredictionExperiment` \
%[text] Tutorial 5 covers ablation, which measures the effect of changing one setting at a time, and how to try an observation rule of your own.

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
