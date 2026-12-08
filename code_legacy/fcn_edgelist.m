function [mi,mj] = fcn_edgelist(pts,uval,temperature,numNeighbors)
%FCN_EDGELIST k 近傍グラフの辺（両向き）の端点番号を返す（fcn_langevingenerator の疎構造）
%
%   [mi,mj] = FCN_EDGELIST(pts,uval,temperature,numNeighbors)
%   辺ごとの移動度行列（fcn_mobilityedges_true, fcn_mobilityedges_model）はこの (mi,mj) 上に置く．
%
%   参考: fcn_langevingenerator, fcn_mobilityedges_true, fcn_mobilityedges_model
[~,kernelW] = fcn_langevingenerator(pts,uval,temperature,numNeighbors);
[mi,mj] = find(kernelW);
end
