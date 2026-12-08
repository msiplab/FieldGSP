function u = fcn_terrainpotential(x,y,chanSlope)
%FCN_TERRAINPOTENTIAL 地形ポテンシャル U(x,y)（定義域 [-1,1]^2）
%
%   u = FCN_TERRAINPOTENTIAL(x,y,chanSlope) は，緩やかな斜面，蛇行する河道（深い溝），
%   および内陸の窪地3個からなる合成地形のポテンシャルを返す．
%   河道は外水（河道網＝所与のグラフ）に，窪地は内水（地形＝場）に対応する．
%   chanSlope（省略時 0）で河道底に流下方向の傾斜をつける（2026-09-19：κ 推定の設定で 0.3 を用いる）．
%
%   定義域は [-1,1]^2 とする．これはチェビシェフ展開の標準定義域であり，
%   場を有限個の係数で表現するための前提となる（fcn_chebcoef2d 参照）．
%
%   参考: fcn_chebcoef2d, fcn_chebval2d, fcn_langevingenerator

arguments
    x double
    y double
    chanSlope (1,1) double = 0     % 河道の傾斜：河道の深さを (1 + chanSlope*x) 倍（x が大きい側ほど低い）
end

% 緩やかな斜面（y の負側が低い）
u = 0.8*y;

% 蛇行する河道 yc = -0.64 + 0.12 sin(3x)（深い溝＝外水）
yc = -0.64 + 0.12*sin(3.0*x);
u = u - 1.1*(1 + chanSlope*x).*exp(-((y-yc).^2)/(2*0.060^2));   % chanSlope > 0 で河道底が右へ下る（流下方向）

% 内陸の窪地（内水）: 河道から離れた3個の窪地
% 各行 [cx, cy, sigma, amplitude]
pits = [-0.44  0.24  0.110  0.85
         0.24  0.50  0.100  0.75
         0.60 -0.10  0.090  0.65];
for ipit = 1:size(pits,1)
    cx = pits(ipit,1); cy = pits(ipit,2);
    sg = pits(ipit,3); am = pits(ipit,4);
    u = u - am*exp(-(((x-cx).^2 + (y-cy).^2)/(2*sg^2)));
end

end
