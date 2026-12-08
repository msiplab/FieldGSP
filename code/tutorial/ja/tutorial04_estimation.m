%[text] # チュートリアル 4：推定と予測
%[text] チュートリアル 3 で組み立てた舞台の上で，観測集合の 5 点の時系列から移動度の 6 個のパラメータを推定します．推定できるかどうかは観測点の置き方で決まり，それは感度行列の特異値で読めます．最後に，推定した移動度で別の励振の応答を予測し，比較手法と誤差を比べます．
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "FieldGSP のリポジトリ直下か code/tutorial/ja で実行してください")
addpath(cands(k))
c = fieldgsp.experiment.MobilitySetup().build();
%%
%[text] ## 観測：一様乱数の励振を 5 点で 72 時刻
%[text] 学習の励振 $ \\mathbf{f}\_0 $ は全点に一様乱数を置いたもの（`c.f0{1}`）です．真の GFT で時間発展させ，観測集合の 5 点だけを $ \\Delta t = 0.05 $ 刻みで 72 時刻記録します．まずは雑音なしの観測を使います．
tList = 0.05*(1:72);
f0 = c.f0{1};
idxG = c.observationSet("greedy");
Y = c.gftTrue.trajectory(f0, tList, idxG);
size(Y)
%%
%[text] ## 推定：対数移動度の非線形最小二乗
%[text] `MobilityEstimator` は，パラメータ $ \\theta $ → モデルの移動度 → GFT → 観測点の軌跡 → 残差という一連の計算をまとめたものです．`fit` は $ \\log\\theta $ について非線形最小二乗を解きます（`lsqnonlin`）．初期値は $ \\kappa \\equiv 2, 1, 1/2 $ の 3 通りで，残差が最も小さい解を採ります．
est = c.estimator();
thetaHat = est.fit(Y, f0, tList, idxG);
result = array2table([c.kappaRef.'; thetaHat.'], 'VariableNames', ...
    {'bed','slopes','well2','well3','well4','kappa_b'}, 'RowNames', {'true','greedy'})
%[text] 真の移動度がモデルの族に入っているので，雑音なしでは 6 個すべてが正確に戻ります．`greedy` の集合は斜面と well 2 に点を置いていませんが，それでも推定できます．その領域の移動度が，観測点の時系列に影響しているためです．
%%
%[text] ## 同定できる条件：感度行列の特異値
%[text] 感度行列 $ J $ は，観測 $ Y $ の各要素を $ \\log\\theta\_i $ で微分した行列で，`est.sensitivity` が計算します．最小特異値 $ \\sigma\_{\\min} $ が小さいほど，観測からそのパラメータの組み合わせが見えません．3 つの観測集合で比べます．`random` の推定には「上下限に達した」という警告が出ることがあります．これは同定できていないことを知らせる警告なので，ここでは表示を止めて表で確かめます．
warning("off", "fieldgsp:lsq:atBound"); warning("off", "fieldgsp:lsq:notConverged")
rules = ["field","greedy","random"];
sigmaMin = zeros(3,1); kappaHat = zeros(3,6);
for ir = 1:3
    idx = c.observationSet(rules(ir));
    Yr = c.gftTrue.trajectory(f0, tList, idx);
    kappaHat(ir,:) = est.fit(Yr, f0, tList, idx).';
    sv = svd(est.sensitivity(c.kappaRef, f0, tList, idx));
    sigmaMin(ir) = sv(end);
end
warning("on", "fieldgsp:lsq:atBound"); warning("on", "fieldgsp:lsq:notConverged")
table(rules.', sigmaMin, kappaHat, 'VariableNames', {'set','sigmaMin','kappaHat'})
%[text] `field` と `greedy` は $ \\sigma\_{\\min} $ が $ 10^{-3} $ 以上あり，正しく推定できます．`random` は $ 3\\times10^{-5} $ と 2 桁小さく，well 3 の $ \\kappa $ が下限 $ e^{-20} \\approx 2\\times10^{-9} $ に張り付きます．`random` の集合は well 3 を見る点を持たないので，その領域の移動度が観測にほとんど現れないのです（原稿の命題 2）．各領域に 1 点ずつ置く `field` 規則は，場だけから決まり，グラフを使いません．
%%
%[text] ## 予測：新しい励振と誤差の定義
%[text] 推定の目的は予測です．学習とは別の励振（河道上流に置いた Gauss の山，`c.f0{2}`）に対する全点の応答を予測し，オラクル（真の GFT）と比べます．誤差は二つあります．
%[text] - 信号誤差 $ \\varepsilon\_f = \\|\\hat F - F\\|\_F / \\|F - f\_{\\mathrm{eq}}\\|\_F $：平衡値を除いた変動に対する相対誤差
%[text] - 水量誤差 $ \\varepsilon\_p = \\|\\Pi(\\hat F - F)\\|\_1 / \\|\\Pi(F - f\_{\\mathrm{eq}})\\|\_1 $：置き違えた水の総量（$ \\Pi = \\mathrm{diag}(\\pi) $） \
%[text] `PredictionExperiment` は，学習の観測に相対雑音を加え，手法ごとに学習 `fit` と予測 `predict` を行って誤差を表にします．原稿の 11 手法は約 25 秒かかるので，ここでは 4 手法・2 集合に絞り，雑音 1% で回します．
%[text] - `field+kappa_b`：提案法（場のグラフ＋領域定数と河岸の移動度）
%[text] - `field kappa=1`：場のグラフで移動度を推定しない
%[text] - `dist.+kappa`：場を使わない距離のグラフ＋一様な移動度
%[text] - `DMD on S`：観測点の時系列だけから線形の予測器を作る（観測点でしか予測できない） \
warning("off", "fieldgsp:lsq:atBound"); warning("off", "fieldgsp:lsq:notConverged"); warning("off", "fieldgsp:lsq:extreme")
pe = fieldgsp.experiment.PredictionExperiment();
pe.dt = 0.05; pe.noiseRel = 0.01;
pe.sets = ["greedy","random"];
pe.predictors = ["field+kappa_b","field kappa=1","dist.+kappa","DMD on S"];
pred = pe.run(c);
warning("on", "fieldgsp:lsq:atBound"); warning("on", "fieldgsp:lsq:notConverged"); warning("on", "fieldgsp:lsq:extreme")
epsF = array2table(pred.E(:,:,3), 'VariableNames', pred.methods, 'RowNames', cellstr(pred.useSets))
epsP = array2table(pred.E(:,:,5), 'VariableNames', pred.methods, 'RowNames', cellstr(pred.useSets))
%[text] 1 つ目の表が $ \\varepsilon\_f $，2 つ目が $ \\varepsilon\_p $ です（`DMD on S` は観測点の外を予測できないので $ \\varepsilon\_p $ は NaN）．提案法は `greedy` の集合で $ \\varepsilon\_f \\approx 1\\% $，$ \\varepsilon\_p \\approx 0.08\\% $ で，原稿の表 1 と図 4(b) の値です．移動度を推定しない `field kappa=1` は 40% 前後で，場を使わない `dist.+kappa` は変動と同程度の誤差になります．`random` の集合では提案法の $ \\varepsilon\_f $ が 38% に悪化しますが，$ \\varepsilon\_p $ は 0.02% のままです．同定できない well 3 には水がほとんど行かない（$ \\pi $ の質量が小さい）ので，水量の予測には効かないためです．
%%
%[text] ## 図：観測点の外での予測
%[text] 観測集合に入っていない点で，新しい励振の応答を比べます．オラクル（実線）に，提案法（破線）がほぼ重なります．
idxOut = setdiff(1:size(c.pts,1), idxG);
[~, iw] = max(abs(pred.Fnew(idxOut,end) - pred.Fnew(idxOut,1))); n = idxOut(iw);
Qg = pred.Qall{1};
plot(pred.tNew, pred.Fnew(n,:), "k-", "LineWidth", 1.5); hold on
plot(pred.tNew, Qg{1}(n,:), "--", "LineWidth", 1.5)
plot(pred.tNew, Qg{2}(n,:), ":", "LineWidth", 1.5)
plot(pred.tNew, Qg{3}(n,:), "-.", "LineWidth", 1.2); hold off
legend(["oracle", pred.methods(1:3)], "Location", "best", "Interpreter", "none")
xlabel("t"); ylabel("f(t) at x_{" + n + "}"); title("観測集合の外の点 x_{" + n + "} での予測（greedy，雑音 1%）")
%%
%[text] ## まとめ
%[text] - `MobilityEstimator.fit` は 3 初期値の $ \\log\\kappa $ の最小二乗．雑音なしでは真値が正確に戻る
%[text] - 同定できるかは感度行列の最小特異値で読む．見えない領域の $ \\kappa $ は上下限に張り付く
%[text] - 誤差は $ \\varepsilon\_f $（信号）と $ \\varepsilon\_p $（水量）．`PredictionExperiment` の `E(set, method, 3)` と `E(set, method, 5)` \
%[text] 次のチュートリアル 5 では，設定を一つずつ変えて効果を測るアブレーションと，自作の観測規則の試し方を扱います．

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
