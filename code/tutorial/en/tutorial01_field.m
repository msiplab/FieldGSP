%[text] # Tutorial 1: From the field to regions (the part without a graph)
%[text] These tutorials run the parts of `code/+fieldgsp` one at a time and follow the numerical experiments of the idea "a graph is the result of sampling a field with a point process". There are five tutorials, each running in a few seconds to a few tens of seconds.
%[text] 1. From the field to regions (this one): the terrain $ U $, its Chebyshev representation, basins and regions. Neither points nor a graph are used
%[text] 2. Points, graph and GFT: the point process, the k-nearest-neighbour kernel, the detailed-balance generator, the GFT of the field
%[text] 3. Mobility and observation sets: the true mobility (river, levee, outside the channel), the estimation model, the rules for observation sets
%[text] 4. Estimation and prediction: estimating the mobility, when it is identifiable, prediction errors against competing methods
%[text] 5. Ablation and extension: the effect of changing one setting at a time, how to try a rule of your own \
%[text] The design of the parts is in `code/README.md`, and small examples that check the contract of each part by hand are in `tests/tBasicExamples.m`. The numbers and figures of the manuscripts are made with the frozen old code `code_legacy/`. The new code used here splits the same computation into parts and agrees with the old code bit for bit.
%%
%[text] ## Setup
%[text] Add the folder `code/`, which contains the package `+fieldgsp`, to the path. This works whether the script is opened from the repository root, from `code/`, or from `code/tutorial/en/`.
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "Run this from the root of the FieldGSP repository or from code/tutorial/en")
addpath(cands(k))
%%
%[text] ## The field: terrain $ U(x,y) $
%[text] The field is a terrain $ U(x,y) $ on the square $ [-1,1]^2 $: a uniform slope $ 0.8y $ minus a meandering channel and three wells.
%[text]{"align":"center"} $ U(x,y) = 0.8y - d\_{\\mathrm{ch}}(x,y) - \\sum\_{i=1}^{3} d\_i(x,y) $
%[text] The channel is a Gaussian groove of width 0.06 around the centre line $ y\_c(x) = -0.64 + 0.12\\sin 3x $. Its depth $ 1.1(1+0.3x) $ grows with $ x $, so the channel floor descends to the right (downstream). The coefficient 0.3 is the setting `chanSlope`. The class `TerrainPotential` has separate methods for the slope, the channel and the wells, so each contribution can be checked on its own.
f = fieldgsp.field.TerrainPotential(0.3);
x = -0.9; yc = f.channelCenter(x);
contrib = table(f.slope(x,yc), -f.channelDepth(x,yc), -f.pitDepth(x,yc,1), f.value(x,yc), ...
    'VariableNames', {'slope','channel','pit1','U'})
%[text] The point $ (-0.9, y\_c(-0.9)) $ lies on the centre line of the channel, so the channel contributes much and the wells almost nothing.
%%
%[text] ## Representing the field by finitely many coefficients: Chebyshev
%[text] The analytic field is replaced by a two-variable Chebyshev expansion of degree 64, $ U(x,y) \\approx \\sum\_{i,j} c\_{ij} T\_i(x) T\_j(y) $. All later parts (basins, values at points) are computed from these coefficients. Holding the field as finitely many numbers is a "representation of the field" that depends neither on points nor on a graph.
cheb = fieldgsp.field.ChebyshevField.fit(f, 64);
[X,Y] = meshgrid(linspace(-1,1,201));
maxErr = max(abs(f.value(X,Y) - cheb.value(X,Y)), [], "all")
%[text] The maximum error is about $ 3\\times10^{-5} $; even the thin channel of width 0.06 is represented. The nodes are Chebyshev–Gauss–Lobatto points (including the end points) by default; `fit(f,64,"gauss")` uses Gauss points (excluding the end points).
%%
%[text] ## Basins: a partition determined by the field alone
%[text] `BasinPartition` follows the steepest descent from each grid point and groups the grid by the well bottom it reaches (catchments). It then computes the barrier from the height of the saddle between neighbouring catchments, and merges catchments whose barrier is below a threshold. The threshold is set to the temperature $ T = 0.07 $: a shallow dip is crossed quickly by thermal fluctuation, so it is merged.
T = 0.07;
bp = fieldgsp.partition.BasinPartition(cheb, T, 240, T);
basins = table((1:bp.numBasin).', bp.minVal, bp.barrier, bp.gibbsMass, bp.areaFrac, ...
    'VariableNames', {'basin','minVal','barrier','gibbsMass','areaFrac'})
%[text] There are four basins: basin 1 is the deepest, the channel, and the other three are wells. `gibbsMass` is the mass of the Gibbs measure $ \\pi \\propto e^{-U/T} $; at this low temperature almost all of it is in the channel. The barrier `barrier` is the height from the bottom to the lowest saddle, and each is more than 6 times $ T $. The number of basins $ B = 4 $ will be the "number of slow modes" in Tutorial 2.
%%
%[text] ## Regions: the cells on which the parameters of the estimation model live
%[text] When estimating the mobility we put one constant on each region, built from the basins. `RegionLabels` splits the deepest basin (the channel) into the bed, within `depthDelta` = 0.75 of the channel floor, and the remaining slopes. The regions are numbered 1 = bed, 2 = slopes, 3–5 = wells.
regions = fieldgsp.partition.RegionLabels(bp, cheb, 0.75);
regionNames = string(regions.name)
%[text] The field is on the left and the partition into regions on the right. Both are determined by the field alone, without points or a graph.
tiledlayout(1,2)
nexttile
contourf(X, Y, f.value(X,Y), 30, "LineStyle","none"); axis image; colorbar
hold on; plot(bp.minPos(:,1), bp.minPos(:,2), "wo", "MarkerFaceColor","k"); hold off
title("terrain U and basin bottoms")
nexttile
imagesc([-1 1], [-1 1], regions.regionGrid); axis image xy; colorbar
title("regions 1..5")
%%
%[text] ## Summary
%[text] - The field is given by the analytic `TerrainPotential` and replaced by finitely many coefficients with `ChebyshevField.fit`
%[text] - Basins `BasinPartition` and regions `RegionLabels` are determined by the field alone, independent of the points and of any graph
%[text] - Number of basins $ B = 4 $, number of regions $ P = 5 $ \
%[text] Tutorial 2 places points on this field and builds the graph.

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
