function [lab,regionInfo] = fcn_regionlabels(basinInfo,chebCoef,pts,depthDelta)
%FCN_REGIONLABELS 推定モデルの領域分割（場だけから決める）：流域を基本とし，最深の流域（河道）を
%   河床と斜面に深さで分ける
%
%   [lab,regionInfo] = FCN_REGIONLABELS(basinInfo,chebCoef,pts,depthDelta)
%     河床 = 河道流域のうち U(x) < U_floor(x1) + depthDelta の部分（U_floor(x1) は列 x1 における
%     河道流域内の U の最小値，すなわち河道底の高さ）．斜面 = 河道流域の残り．
%     領域番号：1 = 河床（原稿の bed），2 = 斜面（slp），3.. = 他の流域（窪地 w2, w3, w4）．
%     原稿 4 章の R_r，5.1 節 表 1 (b)（B = 5）．
%
%   入力
%     basinInfo  : fcn_fieldbasins の出力（label, gridX, gridY, minVal）
%     chebCoef   : 場の Chebyshev 係数
%     pts        : N×2 の点座標
%     depthDelta : 河床とみなす深さ（河道底からの高さ）
%   出力
%     lab        : N×1 の領域番号
%     regionInfo : name（領域名），bedGrid（格子上の河床マスク），numRegion，depthDelta，
%                  chanBasin，basinOf（領域 → 流域番号），floorU（列ごとの河道底）
%
%   参考: fcn_fieldbasins, fcn_truemobility, main_mobility_estimation

arguments
    basinInfo struct
    chebCoef double
    pts (:,2) double
    depthDelta (1,1) double {mustBePositive} = 0.5
end
gridU = fcn_chebval2d(chebCoef,basinInfo.gridX,basinInfo.gridY);
[~,chanBasin] = min(basinInfo.minVal);
B = basinInfo.numBasin;
inChan = basinInfo.label == chanBasin;
uChan = gridU; uChan(~inChan) = inf;
floorU = min(uChan,[],1);                        % 1×numGrid：列 x1 ごとの河道底（meshgrid の列が x1）
bedGrid = inChan & (gridU < floorU + depthDelta);
axisVec = basinInfo.gridX(1,:); numGrid = numel(axisVec);
ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
linIdx = sub2ind([numGrid numGrid],iy,ix);
basinPts = basinInfo.label(linIdx); basinPts = basinPts(:);
uPts = fcn_chebval2d(chebCoef,pts(:,1),pts(:,2));
isBed = (basinPts == chanBasin) & (uPts < floorU(ix).' + depthDelta);
others = setdiff(1:B,chanBasin);
lab = zeros(size(pts,1),1);
lab(isBed) = 1; lab(basinPts == chanBasin & ~isBed) = 2;
for k = 1:numel(others), lab(basinPts == others(k)) = 2+k; end
regionInfo.name = [{'channel bed','channel slopes'}, arrayfun(@(b) sprintf('well %d',b),others,'UniformOutput',false)];
regionInfo.bedGrid = bedGrid; regionInfo.numRegion = 2+numel(others); regionInfo.depthDelta = depthDelta;
regionInfo.chanBasin = chanBasin; regionInfo.basinOf = [chanBasin chanBasin others]; regionInfo.floorU = floorU;
% 各領域の最深格子点（図のラベル位置と場の規則の参考）
regionInfo.minPos = zeros(regionInfo.numRegion,2);
labGrid = basinInfo.label; regGrid = zeros(size(labGrid));
regGrid(bedGrid) = 1; regGrid(inChan & ~bedGrid) = 2;
for k = 1:numel(others), regGrid(labGrid == others(k)) = 2+k; end
regionInfo.regionGrid = regGrid;
for r = 1:regionInfo.numRegion
    uR = gridU; uR(regGrid ~= r) = inf; [~,im] = min(uR(:));
    regionInfo.minPos(r,:) = [basinInfo.gridX(im) basinInfo.gridY(im)];
end
end
