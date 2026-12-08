%[text] # チュートリアル 3：移動度と観測集合
%[text] チュートリアル 2 では，移動度を $ \\kappa \\equiv 1 $ としてグラフを作りました．実際の地形では，水の流れやすさ（移動度）が場所ごとに違います．河川の中は流れやすく，堤防は流れにくいといった具合です．この回では，真の移動度と，それを推定するためのモデル（領域ごとの定数）を比べます．あわせて，観測する点（観測集合）の選び方を見ます．
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "FieldGSP のリポジトリ直下か code/tutorial/ja で実行してください")
addpath(cands(k))
%%
%[text] ## 設定と舞台
%[text] `MobilitySetup` は原稿の設定（点の数 $ N = 100 $，近傍数 $ k = 10 $，温度 $ T = 0.07 $，河道の傾斜 0.3，堤防の移動度 0.2 など）をまとめた値のクラスです．`build()` は場 → 流域 → 領域 → 点 → 真の移動度 → GFT → 観測集合の順に部品を組み立て，「舞台」`MobilityCase` を返します．
s = fieldgsp.experiment.MobilitySetup();
settings = table(s.numNodes, s.numNeighbors, s.temperature, s.chanSlope, s.riverValue, s.leveeMob, s.outsideValue, ...
    'VariableNames', {'N','k','T','chanSlope','river','levee','outside'})
c = s.build();
%[text] 設定を変えるときは `with` を使います．たとえば `s.with('numNeighbors',6)` は，近傍数だけを変えた新しい設定を返します．元の `s` は変わりません．
%%
%[text] ## 真の移動度
%[text] 真の移動度 `LeveeTruth` は，場 $ U $ とは独立に手で与えます．河川（領域 1 の河床）の中は 4，河川とその外をまたぐ辺（堤防）は 0.2，河道の外は 0.8 です．
M = c.MedgeTrue;
[mi, mj, v] = find(triu(M));
inRiver = c.lab(mi)==1 & c.lab(mj)==1; crossing = xor(c.lab(mi)==1, c.lab(mj)==1);
edgeKinds = table([nnz(inRiver); nnz(crossing); nnz(~inRiver & ~crossing)], ...
    [mean(v(inRiver)); mean(v(crossing)); mean(v(~inRiver & ~crossing))], ...
    'VariableNames', {'numEdges','meanKappa'}, 'RowNames', {'river','levee','outside'})
%[text] 移動度は核に掛かります（$ q\_{mn} = k\_{mn}\\kappa\_{mn}e^{-(U\_n-U\_m)/2T} $）．真の移動度で作った GFT が `c.gftTrue`，$ \\kappa \\equiv 1 $ の公称の GFT が `c.gftNom` です．
%%
%[text] ## 推定モデル：領域定数と河岸の定数
%[text] 推定では，真の移動度の形を知らないとして，領域ごとの定数 $ \\kappa\_{rr} $（5 個）と，河床と他の領域の境界（河岸）の定数 $ \\kappa\_b $（1 個）の計 6 個のパラメータを置きます．これが `RegionConstantModel` です．領域の中の辺は $ \\kappa\_{rr} $，河岸の辺は $ \\kappa\_b $，その他の境界の辺は両側の調和平均をとります．
theta = c.kappaRef.'
%[text] `kappaRef` は真の移動度を領域・境界ごとに平均した参考値で，推定の正解です．河床 4，他の 4 領域は 0.8，河岸 0.2 となり，真の移動度はこのモデルの族にちょうど入っています．`model.at(theta)` で辺の移動度に戻すと，真の値と一致します．
Mmodel = c.model.at(c.kappaRef).edgeMobility(c.pts, c.mi, c.mj);
maxDiff = full(max(abs(Mmodel - c.MedgeTrue), [], "all"))
%%
%[text] ## 観測集合の規則
%[text] 観測できるのは $ M = 5 $ 点だけです（領域の数と同じ）．`SamplingRuleFactory.names()` に 6 つの規則があり，使う情報が違います．
%[text] - `random`：何も使わない（乱数）
%[text] - `spread`：座標だけ（中心から最遠点を順に足す）
%[text] - `field`，`fieldcover`：場の分割だけ（グラフ不要）
%[text] - `greedy`，`fieldgreedy`：GFT の基底（グラフが要る） \
%[text] 舞台には原稿の 3 つの集合が入っています．`field` は各領域の最も低い点，`greedy` は公称 GFT の低次 5 モードの列ピボット QR，`random` は `rng(3)` の一様抽出です．
setNames = string({c.sets.name}).';
regionsSeen = strings(numel(c.sets),1);
for is = 1:numel(c.sets), regionsSeen(is) = strjoin(string(c.lab(c.sets(is).idx).'), ","); end
table(setNames, regionsSeen)
%[text] 各行は観測点が属する領域の番号です．`field` は 5 つの領域を 1 点ずつ見ています．`greedy` は河床（1）に 3 点を置き，斜面（2）と窪地 well 2（3）には点がありません．`random` は斜面（2）に 4 点が偏り，河床（1）と well 2，well 3（3，4）には点がありません．この違いが，チュートリアル 4 で推定の成否を分けます．
%%
%[text] ## 図：領域と観測点
markers = ["o","s","^"];
gscatter(c.pts(:,1), c.pts(:,2), c.lab, lines(5), ".", 14); hold on
for is = 1:numel(c.sets)
    idx = c.sets(is).idx;
    plot(c.pts(idx,1), c.pts(idx,2), markers(is), "MarkerSize", 9+3*is, "LineWidth", 1.2, "Color", "k", ...
        "DisplayName", c.sets(is).rule)
end
hold off; axis image; xlim([-1 1]); ylim([-1 1]); box on
legend(["bed","slopes","well 2","well 3","well 4", string({c.sets.rule})], "Location", "eastoutside")
title("領域（色）と観測集合（黒の記号）")
%%
%[text] ## まとめ
%[text] - 設定は `MobilitySetup`，組み立てた舞台は `MobilityCase`（`c.pts`，`c.lab`，`c.gftTrue`，`c.sets` など）
%[text] - 真の移動度は河川 4／堤防 0.2／河道外 0.8 で，推定モデル（領域定数 5 個＋河岸 1 個）の族に入っている
%[text] - 観測集合の規則によって，見える領域が違う \
%[text] 次のチュートリアル 4 では，観測集合の時系列から移動度を推定し，予測に使います．

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
