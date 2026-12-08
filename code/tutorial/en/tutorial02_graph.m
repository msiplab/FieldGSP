%[text] # Tutorial 2: Points, graph and GFT
%[text] In Tutorial 1 the field $ U $, its basins and its regions were built without points or a graph. Here we place points on the field and build the generator (the graph) from a k-nearest-neighbour kernel and detailed balance. Its eigendecomposition is the GFT of the field. At the end we check that the number of slow modes equals the number of basins.
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "Run this from the root of the FieldGSP repository or from code/tutorial/en")
addpath(cands(k))
%%
%[text] ## Three points by hand
%[text] Take three points on a line with a field that is high only in the middle, $ U = (0, 1, 0) $. The transition rate is
%[text]{"align":"center"} $ q\_{mn} = k\_{mn}\\,\\kappa\_{mn}\\,e^{-(U\_n - U\_m)/2T} $
%[text] where $ k\_{mn} $ is a kernel determined by the positions of the points alone (independent of $ U $), $ \\kappa\_{mn} $ is the mobility (1 here), and the exponential factor is the effect of the field. Transitions downhill ($ U\_n < U\_m $) are fast and uphill ones are slow.
pts3 = [0 0; 1 0; 2 0]; u3 = [0; 1; 0]; T3 = 0.5;
gen3 = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(2));
[genL3, kernelW3, gibbsPi3] = gen3.build(pts3, u3, T3);
Q3 = full(genL3)
%[text] Every row sums to 0 (conservation of probability). The diagonal of `genL` is the negative row sum, so `genL` has the opposite sign of $ \\mathbf{L} $ in the manuscript. The stationary measure is $ \\pi \\propto e^{-U/T} $, and detailed balance $ \\pi\_m q\_{mn} = \\pi\_n q\_{nm} $ holds.
balance = [gibbsPi3(1)*Q3(1,2), gibbsPi3(2)*Q3(2,1)]
%%
%[text] ## The manuscript stage: a point process of 100 points
%[text] The manuscript settings are collected in `MobilitySetup`, and `build()` assembles everything from the field to the observation sets in one go (Tutorial 3 looks at it in detail). Here we use only the points and the field values. The points are uniform random numbers fixed by `rng(7)`.
c = fieldgsp.experiment.MobilitySetup().build();
pts = c.pts; uval = c.uval; T = c.setup.temperature;
size(pts)
%%
%[text] ## The k-nearest-neighbour kernel and the generator
%[text] The kernel is a Gaussian that joins each point to its $ k = 10 $ nearest neighbours; its width $ \\varepsilon $ is 1.4 times the median neighbour distance. The kernel is determined by the positions alone, and the field enters only through the exponential factor.
gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(10, 1.4));
[genL, kernelW, gibbsPi, epsScale] = gen.build(pts, uval, T);
numEdges = nnz(kernelW)/2
epsScale
%%
%[text] ## The GFT of the field: eigenvalues and slow modes
%[text] `FieldGFT` eigendecomposes $ \\mathbf{D}\_\\pi^{1/2}\\,\\mathbf{Q}\\,\\mathbf{D}\_\\pi^{-1/2} $, symmetrized by $ \\pi $, and returns a basis $ \\phi\_k $ orthonormal in $ L^2(\\pi) $ and eigenvalues $ 0 = \\lambda\_0 \\le \\lambda\_1 \\le \\cdots $. The eigenvalue index starts at 0: `eigVal(k+1)` is $ \\lambda\_k $.
g = fieldgsp.graph.FieldGFT.build(pts, uval, T, gen, []);
lambda = g.eigVal(1:10).'
%[text] The four eigenvalues $ \\lambda\_0,\\dots,\\lambda\_3 $ are small (at most 0.12), and $ \\lambda\_4 = 1.8 $ jumps by a factor of 15. The number of small eigenvalues, 4, equals the number of basins $ B = 4 $ found from the field alone in Tutorial 1. Water mixes quickly inside each basin, and only the exchange between basins stays slow. That this "bandwidth = number of basins" can be predicted from the field alone is the core of the idea.
semilogy(0:19, max(g.eigVal(1:20), 1e-4), "ko-", "MarkerFaceColor","k")
xline(3.5, "--", "B = 4")
xlabel("k"); ylabel("\lambda_k"); title("eigenvalues of the field GFT (0 shown as 10^{-4})")
%%
%[text] ## The shape of the slow modes
%[text] We draw the slow modes $ \\phi\_1, \\phi\_2, \\phi\_3 $ as the colour of the points. Each mode clearly separates a cluster of points with large values (a well or the upstream part of the channel) from the rest, and the values are nearly equal within a cluster. With only $ N = 100 $ points the clusters do not match the basins exactly; compare them with the regions in the figure of Tutorial 3.
tiledlayout(1,3)
for kk = 1:3
    nexttile
    scatter(pts(:,1), pts(:,2), 25, g.basis(:,kk+1), "filled"); axis image; box on
    xlim([-1 1]); ylim([-1 1]); title("\phi_" + kk)
end
%%
%[text] ## Time evolution
%[text] The time evolution $ \\mathbf{f}(t) = \\sum\_k e^{-\\lambda\_k t}\\langle \\mathbf{f}\_0, \\phi\_k\\rangle\_\\pi\\,\\phi\_k $ is computed by `trajectory(f0, tList)`. As $ t \\to \\infty $ all values approach the equilibrium value $ \\sum\_n \\pi\_n f\_0(n) $.
f0 = c.f0{2};
F = g.trajectory(f0, [0 1 10 1000]);
equilibrium = sum(gibbsPi.*f0);
spread = [max(F) - min(F); mean(F)]
equilibrium
%[text] The first row is the spread of the values over the points, which goes to 0 with time. The mean in the second row reaches the equilibrium value at $ t = 1000 $.
%%
%[text] ## Summary
%[text] - The graph is "kernel (positions only) × mobility × exponential factor of detailed balance (field)". `genL` is the manuscript's $ \\mathbf{L} $ with the sign reversed
%[text] - The GFT of the field is the eigendecomposition symmetrized by $ \\pi $; the basis is orthonormal in $ L^2(\\pi) $
%[text] - The number of slow modes (the bandwidth) equals the number of basins $ B $ and can be predicted from the field alone \
%[text] Tutorial 3 treats a mobility $ \\kappa $ that differs from place to place (river, levee) and the choice of the observed points.

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
