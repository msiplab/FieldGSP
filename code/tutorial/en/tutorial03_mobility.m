%[text] # Tutorial 3: Mobility and observation sets
%[text] In Tutorial 2 the graph was built with mobility $ \\kappa \\equiv 1 $. On real terrain the ease of flow (the mobility) varies from place to place: water flows easily inside the river and hardly across the levee. Here we compare the true mobility with the model used to estimate it (one constant per region), and look at how the observed points (the observation set) are chosen.
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "Run this from the root of the FieldGSP repository or from code/tutorial/en")
addpath(cands(k))
%%
%[text] ## Settings and stage
%[text] `MobilitySetup` is a value class holding the manuscript settings (number of points $ N = 100 $, neighbours $ k = 10 $, temperature $ T = 0.07 $, channel slope 0.3, levee mobility 0.2, and so on). `build()` assembles the parts in the order field → basins → regions → points → true mobility → GFT → observation sets and returns the "stage" `MobilityCase`.
s = fieldgsp.experiment.MobilitySetup();
settings = table(s.numNodes, s.numNeighbors, s.temperature, s.chanSlope, s.riverValue, s.leveeMob, s.outsideValue, ...
    'VariableNames', {'N','k','T','chanSlope','river','levee','outside'})
c = s.build();
%[text] To change a setting, use `with`. For example, `s.with('numNeighbors',6)` returns new settings with only the number of neighbours changed; `s` itself is unchanged.
%%
%[text] ## The true mobility
%[text] The true mobility `LeveeTruth` is given by hand, independently of the field $ U $: 4 inside the river (the bed, region 1), 0.2 on edges that cross between the river and outside (the levee), and 0.8 outside the channel.
M = c.MedgeTrue;
[mi, mj, v] = find(triu(M));
inRiver = c.lab(mi)==1 & c.lab(mj)==1; crossing = xor(c.lab(mi)==1, c.lab(mj)==1);
edgeKinds = table([nnz(inRiver); nnz(crossing); nnz(~inRiver & ~crossing)], ...
    [mean(v(inRiver)); mean(v(crossing)); mean(v(~inRiver & ~crossing))], ...
    'VariableNames', {'numEdges','meanKappa'}, 'RowNames', {'river','levee','outside'})
%[text] The mobility multiplies the kernel ($ q\_{mn} = k\_{mn}\\kappa\_{mn}e^{-(U\_n-U\_m)/2T} $). The GFT built with the true mobility is `c.gftTrue`, and the nominal GFT with $ \\kappa \\equiv 1 $ is `c.gftNom`.
%%
%[text] ## The estimation model: region constants and a bank constant
%[text] For estimation we pretend not to know the form of the true mobility and use six parameters: a constant $ \\kappa\_{rr} $ for each of the 5 regions and one constant $ \\kappa\_b $ for the boundary between the bed and the other regions (the bank). This is `RegionConstantModel`. Edges inside a region get $ \\kappa\_{rr} $, edges on the bank get $ \\kappa\_b $, and edges on other boundaries get the harmonic mean of the two sides.
theta = c.kappaRef.'
%[text] `kappaRef` is the true mobility averaged over each region and boundary, the reference against which estimates are judged. It is 4 for the bed, 0.8 for the other four regions and 0.2 for the bank; the true mobility lies exactly in the model class. Turning it back into edge mobilities with `model.at(theta)` reproduces the true values.
Mmodel = c.model.at(c.kappaRef).edgeMobility(c.pts, c.mi, c.mj);
maxDiff = full(max(abs(Mmodel - c.MedgeTrue), [], "all"))
%%
%[text] ## Rules for observation sets
%[text] Only $ M = 5 $ points can be observed (as many as there are regions). `SamplingRuleFactory.names()` lists six rules, which use different information:
%[text] - `random`: nothing (random numbers)
%[text] - `spread`: the coordinates only (start at the centre and add the farthest point)
%[text] - `field`, `fieldcover`: the partition of the field only (no graph)
%[text] - `greedy`, `fieldgreedy`: the GFT basis (needs the graph) \
%[text] The stage holds the three sets of the manuscript: `field` is the lowest point of each region, `greedy` is the column-pivoted QR of the 5 lowest modes of the nominal GFT, and `random` is a uniform draw with `rng(3)`.
setNames = string({c.sets.name}).';
regionsSeen = strings(numel(c.sets),1);
for is = 1:numel(c.sets), regionsSeen(is) = strjoin(string(c.lab(c.sets(is).idx).'), ","); end
table(setNames, regionsSeen)
%[text] Each row lists the regions of the observed points. `field` sees each of the 5 regions once. `greedy` puts 3 points on the bed (1) and none on the slopes (2) or on well 2 (3). `random` puts 4 points on the slopes (2) and none on the bed (1) or on wells 2 and 3 (3, 4). In Tutorial 4 this difference decides whether the estimate succeeds.
%%
%[text] ## Figure: regions and observed points
markers = ["o","s","^"];
gscatter(c.pts(:,1), c.pts(:,2), c.lab, lines(5), ".", 14); hold on
for is = 1:numel(c.sets)
    idx = c.sets(is).idx;
    plot(c.pts(idx,1), c.pts(idx,2), markers(is), "MarkerSize", 9+3*is, "LineWidth", 1.2, "Color", "k", ...
        "DisplayName", c.sets(is).rule)
end
hold off; axis image; xlim([-1 1]); ylim([-1 1]); box on
legend(["bed","slopes","well 2","well 3","well 4", string({c.sets.rule})], "Location", "eastoutside")
title("regions (colour) and observation sets (black markers)")
%%
%[text] ## Summary
%[text] - The settings are `MobilitySetup`; the assembled stage is `MobilityCase` (`c.pts`, `c.lab`, `c.gftTrue`, `c.sets`, ...)
%[text] - The true mobility is river 4 / levee 0.2 / outside 0.8 and lies in the class of the estimation model (5 region constants + 1 bank constant)
%[text] - Different rules for the observation set see different regions \
%[text] Tutorial 4 estimates the mobility from the time series at the observation set and uses it for prediction.

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
