function [fieldFun,par] = fcn_randomterrain(seed,family)
%FCN_RANDOMTERRAIN 乱数種から合成地形ポテンシャル U(x,y) を生成する（定義域 [-1,1]^2）
%
%   [fieldFun,par] = FCN_RANDOMTERRAIN(seed,family)
%
%   fcn_terrainpotential と同じ構成要素（斜面・蛇行河道・Gauss 型の窪地）のパラメータを
%   乱数で選ぶ．family で地形の族を選び，場の多様性に対する頑健性の検証
%   （main_terrain_ensemble）に用いる．
%     "random"     : 河道は確率 0.8，窪地 2〜5 個（既定）
%     "confluence" : 本流に支流が合流する（x <= x_j で支流，x_j で本流に接続），窪地 2〜4 個
%     "branch"     : 本流が分流する（x >= x_j で分流が離れる），窪地 2〜4 個
%     "few"        : 河道 1 本と窪地 1 個（流域数が少ない例）
%     "many"       : 窪地 7〜9 個（幅 0.06〜0.10），河道は確率 0.5（流域数が多い例）
%     "nochannel"  : 河道なし，窪地 3〜5 個
%
%   出力
%     fieldFun : @(x,y) -> U（配列入力可）
%     par      : 生成したパラメータ（struct）
%
%   参考: fcn_terrainpotential, main_terrain_ensemble

arguments
    seed (1,1) double {mustBeInteger}
    family (1,1) string {mustBeMember(family,["random","confluence","branch","few","many","nochannel"])} = "random"
end
rng(seed)
par.seed = seed; par.family = family;
par.slope = 0.4 + 0.6*rand;                        % 斜面（y の負側が低い）
par.chan = struct('c0',-0.75+0.3*rand,'amp',0.05+0.15*rand,'freq',2+2*rand, ...
    'phase',2*pi*rand,'depth',0.8+0.5*rand,'width',0.05+0.03*rand);
par.hasChannel = true; par.trib = [];
switch family
    case "random",     par.hasChannel = rand < 0.8; wellRange = [2 5]; wRange = [0.08 0.14]; sep = 0.3;
    case "confluence", wellRange = [2 4]; wRange = [0.08 0.14]; sep = 0.3;
        par.trib = struct('xj',-0.3+0.6*rand,'yStart',0.2+0.5*rand,'depth',0.6+0.4*rand,'width',0.04+0.03*rand,'dir',-1);
    case "branch",     wellRange = [2 4]; wRange = [0.08 0.14]; sep = 0.3;
        par.trib = struct('xj',-0.3+0.6*rand,'yStart',0.2+0.5*rand,'depth',0.6+0.4*rand,'width',0.04+0.03*rand,'dir',+1);
    case "few",        wellRange = [1 1]; wRange = [0.10 0.14]; sep = 0.3;
    case "many",       par.hasChannel = rand < 0.5; wellRange = [7 9]; wRange = [0.06 0.10]; sep = 0.22;
    case "nochannel",  par.hasChannel = false; wellRange = [3 5]; wRange = [0.08 0.14]; sep = 0.3;
end
numWell = randi(wellRange);
centers = zeros(0,2); widths = zeros(0,1); depths = zeros(0,1);
tries = 0;
while size(centers,1) < numWell && tries < 2000
    tries = tries + 1;
    c = -0.8 + 1.6*rand(1,2);
    if par.hasChannel && channelDist(c(1),c(2),par) < 0.25, continue, end
    if ~isempty(centers) && min(vecnorm(centers-c,2,2)) < sep, continue, end
    centers(end+1,:) = c; %#ok<AGROW>
    widths(end+1,1) = wRange(1) + diff(wRange)*rand; %#ok<AGROW>
    depths(end+1,1) = 0.5 + 0.5*rand; %#ok<AGROW>
end
par.wells = [centers widths depths];
fieldFun = @(x,y) evalTerrain(x,y,par);
end

function yc = mainChannel(x,par)
yc = par.chan.c0 + par.chan.amp*sin(par.chan.freq*x + par.chan.phase);
end

function [yt,active] = tribChannel(x,par)
% 支流／分流：x_j で本流に接し，反対側の端で yStart にある直線．dir=-1 は x<=x_j（合流），+1 は x>=x_j（分流）
tr = par.trib; yj = mainChannel(tr.xj,par);
if tr.dir < 0, xe = -1; active = x <= tr.xj; else, xe = 1; active = x >= tr.xj; end
yt = yj + (tr.yStart - yj).*(x - tr.xj)/(xe - tr.xj);
end

function d = channelDist(x,y,par)
d = abs(y - mainChannel(x,par));
if ~isempty(par.trib)
    [yt,active] = tribChannel(x,par);
    dt = abs(y - yt); dt(~active) = inf;
    d = min(d,dt);
end
end

function u = evalTerrain(x,y,par)
u = par.slope*y;
if par.hasChannel
    yc = mainChannel(x,par);
    g = exp(-((y-yc).^2)/(2*par.chan.width^2));
    if ~isempty(par.trib)
        [yt,active] = tribChannel(x,par);
        gt = exp(-((y-yt).^2)/(2*par.trib.width^2)).*active;
        u = u - max(par.chan.depth*g, par.trib.depth*gt);   % 交わる所で深さが二重にならないよう最大値で合成
    else
        u = u - par.chan.depth*g;
    end
end
for iw = 1:size(par.wells,1)
    cx = par.wells(iw,1); cy = par.wells(iw,2); sg = par.wells(iw,3); am = par.wells(iw,4);
    u = u - am*exp(-((x-cx).^2 + (y-cy).^2)/(2*sg^2));
end
end
