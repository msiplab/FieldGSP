%[text] # チュートリアル 2：点とグラフと GFT
%[text] チュートリアル 1 では，場 $ U $ と流域・領域を，点もグラフも使わずに作りました．この回では場の上に点を置き，k 近傍の核と詳細釣り合いから生成作用素（グラフ）を作ります．その固有分解が場の GFT です．最後に，遅いモードの数が流域の数と一致することを確かめます．
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "FieldGSP のリポジトリ直下か code/tutorial/ja で実行してください")
addpath(cands(k))
%%
%[text] ## 3 点で手計算する
%[text] 一直線に並ぶ 3 点で，真ん中だけが高い場 $ U = (0, 1, 0) $ を考えます．遷移率は
%[text]{"align":"center"} $ q\_{mn} = k\_{mn}\\,\\kappa\_{mn}\\,e^{-(U\_n - U\_m)/2T} $
%[text] です．$ k\_{mn} $ は点の位置だけで決まる核（$ U $ に依らない），$ \\kappa\_{mn} $ は移動度（ここでは 1），指数因子が場の効果です．下る向き（$ U\_n < U\_m $）の遷移は速く，上る向きは遅くなります．
pts3 = [0 0; 1 0; 2 0]; u3 = [0; 1; 0]; T3 = 0.5;
gen3 = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(2));
[genL3, kernelW3, gibbsPi3] = gen3.build(pts3, u3, T3);
Q3 = full(genL3)
%[text] 各行の和は 0 です（確率の保存）．`genL` の対角は行和を引いた負の値で，原稿の $ \\mathbf{L} $ とは符号が逆です．定常測度は $ \\pi \\propto e^{-U/T} $ で，詳細釣り合い $ \\pi\_m q\_{mn} = \\pi\_n q\_{nm} $ が成り立ちます．
balance = [gibbsPi3(1)*Q3(1,2), gibbsPi3(2)*Q3(2,1)]
%%
%[text] ## 原稿の舞台：100 点の点過程
%[text] 原稿の設定は `MobilitySetup` にまとまっていて，`build()` で場から観測集合までを一度に組み立てます（チュートリアル 3 で詳しく見ます）．ここでは点と場の値だけを使います．点は `rng(7)` で固定した一様乱数です．
c = fieldgsp.experiment.MobilitySetup().build();
pts = c.pts; uval = c.uval; T = c.setup.temperature;
size(pts)
%%
%[text] ## k 近傍の核と生成作用素
%[text] 核は各点の $ k = 10 $ 近傍を結ぶ Gauss 型で，幅 $ \\varepsilon $ は近傍距離の中央値の 1.4 倍です．核は点の位置だけで決まり，場は指数因子を通してだけ入ります．
gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(10, 1.4));
[genL, kernelW, gibbsPi, epsScale] = gen.build(pts, uval, T);
numEdges = nnz(kernelW)/2
epsScale
%%
%[text] ## 場の GFT：固有値と遅いモード
%[text] `FieldGFT` は $ \\pi $ で対称化した $ \\mathbf{D}\_\\pi^{1/2}\\,\\mathbf{Q}\\,\\mathbf{D}\_\\pi^{-1/2} $ を固有分解し，$ L^2(\\pi) $ で正規直交な基底 $ \\phi\_k $ と固有値 $ 0 = \\lambda\_0 \\le \\lambda\_1 \\le \\cdots $ を返します．固有値の添字は 0 始まりで，`eigVal(k+1)` が $ \\lambda\_k $ です．
g = fieldgsp.graph.FieldGFT.build(pts, uval, T, gen, []);
lambda = g.eigVal(1:10).'
%[text] $ \\lambda\_0,\\dots,\\lambda\_3 $ の 4 個が小さく（0.12 以下），$ \\lambda\_4 = 1.8 $ で 15 倍に跳びます．小さい固有値の数 4 は，チュートリアル 1 で場だけから求めた流域の数 $ B = 4 $ と一致します．各流域の中では水がすぐに混ざり，流域の間の移り変わりだけが遅く残るためです．この「帯域幅 = 流域の数」を場だけで予測できることが，構想の中心です．
semilogy(0:19, max(g.eigVal(1:20), 1e-4), "ko-", "MarkerFaceColor","k")
xline(3.5, "--", "B = 4")
xlabel("k"); ylabel("\lambda_k"); title("場の GFT の固有値（0 は 10^{-4} で表示）")
%%
%[text] ## 遅いモードの形
%[text] 遅いモード $ \\phi\_1, \\phi\_2, \\phi\_3 $ を，点の色で描きます．どのモードも，値の大きい点の塊（窪地や河道の上流部）とそれ以外にはっきり分かれ，塊の中では値がほぼ揃います．$ N = 100 $ と点が粗いので，塊の形は流域の形と完全には一致しません．チュートリアル 3 の図で領域と見比べてください．
tiledlayout(1,3)
for kk = 1:3
    nexttile
    scatter(pts(:,1), pts(:,2), 25, g.basis(:,kk+1), "filled"); axis image; box on
    xlim([-1 1]); ylim([-1 1]); title("\phi_" + kk)
end
%%
%[text] ## 時間発展
%[text] 時間発展は $ \\mathbf{f}(t) = \\sum\_k e^{-\\lambda\_k t}\\langle \\mathbf{f}\_0, \\phi\_k\\rangle\_\\pi\\,\\phi\_k $ で，`trajectory(f0, tList)` が計算します．$ t \\to \\infty $ で平衡値 $ \\sum\_n \\pi\_n f\_0(n) $ に揃います．
f0 = c.f0{2};
F = g.trajectory(f0, [0 1 10 1000]);
equilibrium = sum(gibbsPi.*f0);
spread = [max(F) - min(F); mean(F)]
equilibrium
%[text] 1 行目は点の間の値の幅で，時間とともに 0 に近づきます．2 行目の平均は，$ t = 1000 $ で平衡値に揃います．
%%
%[text] ## まとめ
%[text] - グラフは「核（点の位置だけ）× 移動度 × 詳細釣り合いの指数因子（場）」で作る．`genL` は原稿の $ \\mathbf{L} $ の符号を反転したもの
%[text] - 場の GFT は $ \\pi $ で対称化した固有分解で，基底は $ L^2(\\pi) $ で正規直交
%[text] - 遅いモードの数（帯域幅）は流域の数 $ B $ と一致し，場だけから予測できる \
%[text] 次のチュートリアル 3 では，移動度 $ \\kappa $ が場所ごとに違う場合（河川・堤防）と，観測する点の選び方を扱います．

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
