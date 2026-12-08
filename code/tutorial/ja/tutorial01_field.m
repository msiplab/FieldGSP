%[text] # チュートリアル 1：場から領域へ（グラフを使わない部分）
%[text] このチュートリアルは，`code/+fieldgsp` の部品を一つずつ動かしながら，「グラフは場を点過程で標本化した結果である」という構想の数値実験を順にたどるものです．全 5 回で，各回は数秒から数十秒で動きます．
%[text] 1. 場から領域へ（この回）：地形 $ U $，Chebyshev 表現，流域と領域．点もグラフも使いません
%[text] 2. 点とグラフと GFT：点過程，k 近傍の核，詳細釣り合いの生成作用素，場の GFT
%[text] 3. 移動度と観測集合：真の移動度（河川・堤防・河道外），推定モデル，観測集合の規則
%[text] 4. 推定と予測：移動度の推定，同定できる条件，比較手法との予測誤差
%[text] 5. アブレーションと拡張：設定を一つずつ変えた効果，自作の規則の試し方 \
%[text] 部品の設計は `code/README.md`，各部品の約束を手計算で確かめる小さな例は `tests/tBasicExamples.m` にあります．原稿の数値と図は凍結した旧コード `code_legacy/` で作っています．ここで使う新コードは同じ計算を部品に分けたもので，旧コードとビット単位で一致します．
%%
%[text] ## 準備
%[text] パッケージ `+fieldgsp` が入ったフォルダ `code/` をパスに足します．リポジトリ直下，`code/`，`code/tutorial/ja/` のどこで開いても動くようにしてあります．
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "FieldGSP のリポジトリ直下か code/tutorial/ja で実行してください")
addpath(cands(k))
%%
%[text] ## 場：地形 $ U(x,y) $
%[text] 場は正方形 $ [-1,1]^2 $ の上の地形 $ U(x,y) $ です．一様な斜面 $ 0.8y $ から，蛇行する河道の溝と 3 個の窪地を引いたものです．
%[text]{"align":"center"} $ U(x,y) = 0.8y - d\_{\\mathrm{ch}}(x,y) - \\sum\_{i=1}^{3} d\_i(x,y) $
%[text] 河道の溝は中心線 $ y\_c(x) = -0.64 + 0.12\\sin 3x $ のまわりの幅 0.06 の Gauss 型です．その深さ $ 1.1(1+0.3x) $ は $ x $ が大きいほど深く，河道底は右（下流）へ下ります．係数 0.3 は設定 `chanSlope` です．クラス `TerrainPotential` は，斜面・河道・窪地をそれぞれ別のメソッドに分けているので，寄与を一つずつ確かめられます．
f = fieldgsp.field.TerrainPotential(0.3);
x = -0.9; yc = f.channelCenter(x);
contrib = table(f.slope(x,yc), -f.channelDepth(x,yc), -f.pitDepth(x,yc,1), f.value(x,yc), ...
    'VariableNames', {'slope','channel','pit1','U'})
%[text] 点 $ (-0.9, y\_c(-0.9)) $ は河道の中心線上にあるので，河道の溝の寄与が大きく，窪地の寄与はほぼ 0 です．
%%
%[text] ## 場を有限個の係数で表す：Chebyshev 表現
%[text] 解析式の場を，次数 64 の 2 変数 Chebyshev 展開 $ U(x,y) \\approx \\sum\_{i,j} c\_{ij} T\_i(x) T\_j(y) $ で置き換えます．以後の部品（流域・点での値）はすべてこの係数から計算します．場を有限個の数で持つことが，点やグラフに依らない「場の表現」です．
cheb = fieldgsp.field.ChebyshevField.fit(f, 64);
[X,Y] = meshgrid(linspace(-1,1,201));
maxErr = max(abs(f.value(X,Y) - cheb.value(X,Y)), [], "all")
%[text] 最大誤差は $ 3\\times10^{-5} $ 程度で，幅 0.06 の細い河道まで表せています．節点は既定で Chebyshev–Gauss–Lobatto 点（端点を含む）で，`fit(f,64,"gauss")` とすると端点を含まない Gauss 点になります．
%%
%[text] ## 流域：場だけで決まる分割
%[text] `BasinPartition` は，格子の各点から最急降下をたどって行き着く窪地の底ごとに格子を分けます（集水域）．次に，隣り合う集水域の間の鞍点の高さから障壁を求め，障壁が閾値より低い集水域を併合します．閾値は温度 $ T = 0.07 $ と同じにします．浅い窪みは，熱揺らぎですぐに越えられるので一つにまとめるわけです．
T = 0.07;
bp = fieldgsp.partition.BasinPartition(cheb, T, 240, T);
basins = table((1:bp.numBasin).', bp.minVal, bp.barrier, bp.gibbsMass, bp.areaFrac, ...
    'VariableNames', {'basin','minVal','barrier','gibbsMass','areaFrac'})
%[text] 流域は 4 個です．1 番が最も深い河道で，残りの 3 個が窪地です．`gibbsMass` は Gibbs 測度 $ \\pi \\propto e^{-U/T} $ の質量で，温度が低いので，質量はほぼすべて河道に集まります．障壁 `barrier` は底から最も低い鞍点までの高さで，どれも $ T $ の 6 倍以上あります．流域の数 $ B = 4 $ が，チュートリアル 2 で見る「遅いモードの数」になります．
%%
%[text] ## 領域：推定モデルのパラメータが乗る区画
%[text] 移動度を推定するときは，流域をもとにした領域ごとに定数を置きます．`RegionLabels` は最深の流域（河道）を，河道底から `depthDelta` = 0.75 以内の河床（bed）と残りの斜面（slp）に分けます．領域の番号は 1 = 河床，2 = 斜面，3〜5 = 窪地です．
regions = fieldgsp.partition.RegionLabels(bp, cheb, 0.75);
regionNames = string(regions.name)
%[text] 左に場，右に領域の分割を描きます．どちらも点もグラフも使わずに場だけから決まっています．
tiledlayout(1,2)
nexttile
contourf(X, Y, f.value(X,Y), 30, "LineStyle","none"); axis image; colorbar
hold on; plot(bp.minPos(:,1), bp.minPos(:,2), "wo", "MarkerFaceColor","k"); hold off
title("地形 U と流域の底")
nexttile
imagesc([-1 1], [-1 1], regions.regionGrid); axis image xy; colorbar
title("領域 1..5")
%%
%[text] ## まとめ
%[text] - 場は解析式 `TerrainPotential` で与え，`ChebyshevField.fit` で有限個の係数に置き換えた
%[text] - 流域 `BasinPartition` と領域 `RegionLabels` は場だけで決まり，点の置き方にもグラフにも依らない
%[text] - 流域の数 $ B = 4 $，領域の数 $ P = 5 $ \
%[text] 次のチュートリアル 2 で，この場の上に点を置いてグラフを作ります．

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
