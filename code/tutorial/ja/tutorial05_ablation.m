%[text] # チュートリアル 5：アブレーションと拡張
%[text] 部品に分けた目的は，一つの部品や設定だけを変えて，その効果を測ること（アブレーション）です．この回では `Ablation.sweep` で設定を一つずつ変えた表を作ります．観測集合を固定して効果を切り分ける方法と，自作の観測規則を試す方法も見ます．最後に，クラスとして部品を足す手順を示します．
cands = [string(pwd), fullfile(pwd,"code"), fullfile(pwd,".."), fullfile(pwd,"..","..")];
k = find(arrayfun(@(d) isfolder(fullfile(d,"+fieldgsp")), cands), 1);
assert(~isempty(k), "FieldGSP のリポジトリ直下か code/tutorial/ja で実行してください")
addpath(cands(k))
warning("off", "fieldgsp:lsq:atBound"); warning("off", "fieldgsp:lsq:notConverged"); warning("off", "fieldgsp:lsq:extreme")
%%
%[text] ## 設定を一つずつ変える
%[text] 変種は「名前」と「`MobilitySetup.with` に渡す名前と値の組」で与えます．各変種で舞台を組み立て直し，提案法 `field+kappa_b` を `greedy` の集合で学習して，新しい励振の $ \\varepsilon\_f $ と $ \\varepsilon\_p $ を測ります（チュートリアル 4 と同じく $ \\Delta t = 0.05 $，雑音 1%）．
base = fieldgsp.experiment.MobilitySetup();
variants = {"k=6", {'numNeighbors',6}; "T=0.1", {'temperature',0.1}; "no levee", {'leveeMob',0.8}};
tbl = fieldgsp.experiment.Ablation.sweep(base, variants, 'dt',0.05, 'noiseRel',0.01, ...
    'predictors',"field+kappa_b", 'sets',"greedy");
tbl(:, 1:5)
%[text] `regionsSeen` は観測集合が含む領域，`sigmaMin` は感度行列の最小特異値です．どちらも，表の読み違いを防ぐための列です．たとえば `k=6` では誤差が 28% に増えますが，$ \\sigma\_{\\min} $ も 2 桁小さくなっています．近傍数を変えると公称 GFT が変わり，`greedy` の選ぶ点も変わります．つまりこの悪化には，核の効果と集合の効果が混ざっています．
%%
%[text] ## 観測集合を固定して切り分ける
%[text] 点の実現が同じ変種どうしなら，`'fixedSet'` に基準の観測点を渡して，全変種で同じ 5 点を使えます．こうすると集合の変化を除いた，核や温度そのものの効果が見えます．
idx0 = base.build().observationSet("greedy");
tblFixed = fieldgsp.experiment.Ablation.sweep(base, variants, 'dt',0.05, 'noiseRel',0.01, ...
    'predictors',"field+kappa_b", 'fixedSet', idx0);
tblFixed(:, 1:5)
%[text] 集合を固定すると，`k=6` の $ \\varepsilon\_f $ は 28% から 2.9% に下がり，$ \\sigma\_{\\min} $ も基準より大きくなります．先の表の悪化の大部分は，核そのものではなく，`greedy` が選んだ点の変化によるものでした．
%%
%[text] ## 自作の観測規則を試す
%[text] 新しい規則は，まず関数として書き，`fixedSet` で試すのが手軽です．例として，各領域から $ \\pi $（Gibbs 測度）が最も大きい点，つまり最も低い点を 1 つずつ選ぶ規則を書いてみます．これは原稿の `field` 規則と同じ考え方で，場と領域だけを使います（この関数はファイル末尾にあります）．
c = base.build();
idxMine = lowestPointPerRegion(c.uval, c.lab)
tblMine = fieldgsp.experiment.Ablation.sweep(base, {}, 'dt',0.05, 'noiseRel',0.01, ...
    'predictors',"field+kappa_b", 'fixedSet', idxMine);
tblMine(:, 1:5)
%[text] 5 つの領域を 1 点ずつ見るので，$ \\sigma\_{\\min} $ は 0.012 と `greedy`（0.0015）の 8 倍になり，$ \\varepsilon\_f $ も 1.1% から 0.23% に下がります．一方，$ \\varepsilon\_p $ は 0.08% から 0.15% に増えます．どちらの誤差を重く見るかで，よい規則が変わることがわかります．
%%
%[text] ## 部品としてクラスに足す
%[text] 試した規則を他の実験でも使うには，抽象クラスを継承したクラスにし，工場に 1 行足します．
%[text] 1. `code/+fieldgsp/+sampling/` に `SamplingRule` を継承したクラスを作り，`select(obj, pts, numSample, ctx)` を実装する．`ctx` には `basinInfo`（場の分割），`basis`（GFT の基底），`uval`（場の値）が入る
%[text] 2. `SamplingRuleFactory` の `names` と `create` に名前を 1 行ずつ足す
%[text] 3. `MobilitySetup().with('samplingRules', ["mine","greedy"])` で舞台に載せる．`PredictionExperiment` と `Ablation` はそのまま使える
%[text] 4. `tests/tBasicExamples.m` の `spreadRulePicksCenterThenCorner` にならい，手で答えがわかる小さな点集合でテストを書く \
%[text] 予測手法は `Predictor`（`fit` → `predict`）と `PredictorFactory` に，移動度のモデルは `MobilityModel`（`edgeMobility`）に，場は `Field`（`value`）に，同じ形で足せます．各パッケージの既存のクラスがひな形になります．部品の一覧は `code/README.md` にあります．既存の部品の数値を変えるときは，同値テスト（`tests/t*Equivalence.m`）の許容誤差で意図を明示してください．
%%
%[text] ## まとめ
%[text] - `Ablation.sweep(base, variants, ...)` で設定を一つずつ変えた表を作る．`regionsSeen` と `sigmaMin` で読み違いを防ぐ
%[text] - `'fixedSet'` で観測集合を固定すると，集合の変化と部品の効果を切り分けられる
%[text] - 新しい規則は関数で試し，固まったら抽象クラスを継承して工場に 1 行足す \
%[text] 原稿の設定でのアブレーションの全表は，`code/run_ablation.m`（約 5 分）で作れます．
warning("on", "fieldgsp:lsq:atBound"); warning("on", "fieldgsp:lsq:notConverged"); warning("on", "fieldgsp:lsq:extreme")
%%
function idx = lowestPointPerRegion(uval, lab)
%LOWESTPOINTPERREGION 各領域で場の値が最も小さい点を 1 つずつ選ぶ（昇順の頂点番号）
regionIds = unique(lab).';
idx = zeros(numel(regionIds), 1);
for r = regionIds
    cand = find(lab == r);
    [~, im] = min(uval(cand));
    idx(r) = cand(im);
end
idx = sort(idx);
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
