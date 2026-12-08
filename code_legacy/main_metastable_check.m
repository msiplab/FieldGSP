%MAIN_METASTABLE_CHECK 命題（準安定近似下の一意性集合と誤差増幅）の数値検証
%
%   原稿（ICASSP 2027）の命題 2 を，main_sampling_study の結果（sampling_study.mat）
%   の上で検証する．仮定 M：低次モード u_0..u_{K-1} が各流域 b 上で定数で L^2(pi)
%   正規直交（Bovier–Gayrard–Klein 2005 の低温極限）．
%
%   検証項目
%     (1) 一意性集合の幾何的特徴づけ：S が一意性集合 ⇔ S がすべての流域に交わる．
%         random 規則の 400 試行（main_sampling_study と同じ乱数種）について，
%         「流域を欠く」と「失敗（gamma > 10 または inf）」の一致率を出す．
%     (2) 誤差増幅の閉形式：流域 b に n_b 点をもつ S に対し gamma^2 = (1/K) sum_b pi(b)/n_b
%         （流域内の位置に依らない）．全流域を覆う random 集合について，実測 gamma と
%         閉形式の比の分布を出す（比の広がりが有限温度の補正 O(delta) の大きさ）．
%     (3) 仮定 M からのずれ delta：u_k の，流域指示関数の張る空間への L^2(pi) 射影残差．
%     (4) 配分の最適性：sum_b n_b = M の整数配分を総当たりし，
%         貪欲則 argmax_b pi(b)/(n_b(n_b+1)) が sum_b pi(b)/n_b を最小にすることを確認．
%     (5) 過渡応答：任意の初期値 f(0) に対し，PW_K の外の成分（L^2(pi) エネルギー）が
%         exp(-2 lambda_K t) 以下の速さで消えることを，全モードの GFT で確認．
%
%   結果は results/metastable_check.mat に保存する．
%
%   参考: main_sampling_study, main_fieldmass_check, fcn_fieldgft

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'sampling_study.mat'), ...
    'pts','uval','basinInfo','gft','basisK','numBand','temperature','numNeighbors', ...
    'labelPts','sampleList','randStat');
pts = S.pts; basinInfo = S.basinInfo; basisK = S.basisK; numBand = S.numBand;
labelPts = S.labelPts(:); sampleList = S.sampleList; numNodes = size(pts,1);
gibbsPi = S.gft.gibbsPi(:);
numBasin = basinInfo.numBasin;
piBasin = accumarray(labelPts,gibbsPi,[numBasin 1]);      % 点上の Gibbs 質量（流域ごと）
fprintf('K = %d, 流域の Gibbs 質量（点上）: %s\n',numBand,mat2str(piBasin.',3));

%% (3) 仮定 M からのずれ：流域指示関数への L^2(pi) 射影残差
indPC = zeros(numNodes,numBasin);
for b = 1:numBasin, indPC(labelPts==b,b) = 1; end
delta = zeros(numBand,1); alphaPC = zeros(numBand,numBasin);
for k = 1:numBand
    uk = basisK(:,k);
    alphaPC(k,:) = (accumarray(labelPts,gibbsPi.*uk,[numBasin 1])./piBasin).';  % 流域ごとの pi 重み平均
    res = uk - indPC*alphaPC(k,:).';
    delta(k) = sqrt(sum(gibbsPi.*res.^2));                 % ||u_k||_pi = 1 に対する残差
end
fprintf('\n=== (3) 仮定 M からのずれ delta_k = ||u_k - P_pc u_k||_pi（||u_k||_pi = 1）===\n');
fprintf('  k = %s\n  delta = %s\n',mat2str(0:numBand-1),mat2str(delta.',3));
% alpha Lambda alpha^T = I の確認（仮定 M の下での直交性）
orthoErr = norm(alphaPC*diag(piBasin)*alphaPC.' - eye(numBand));
fprintf('  ||alpha Lambda alpha^T - I|| = %.3g\n',orthoErr);
% 診断：u_k の L^2(pi) エネルギーがどの流域にあるか，残差がどの流域にあるか
fprintf('  --- u_k の pi エネルギーの流域分布（行 k，列 b）と，残差エネルギーの流域分布 ---\n');
for k = 1:numBand
    uk = basisK(:,k); res = uk - indPC*alphaPC(k,:).';
    eB = accumarray(labelPts,gibbsPi.*uk.^2,[numBasin 1]).';
    rB = accumarray(labelPts,gibbsPi.*res.^2,[numBasin 1]).';
    fprintf('  u_%d: energy %s | residual %s\n',k-1,mat2str(round(eB,3)),mat2str(round(rB,3)));
end
% 診断：u_4 が河道（流域 1）内で河道方向 x に沿って変化するか（縦方向拡散モードとの混合の検証）
inCh = labelPts == 1;
for k = 2:numBand
    cc = corr(pts(inCh,1),basisK(inCh,k),'Weights',gibbsPi(inCh)/sum(gibbsPi(inCh)));
    fprintf('  流域1 内の u_%d と x の pi 重み相関: %+.2f\n',k-1,cc);
end

%% (1)(2) random 規則の 400 試行を再現し，流域被覆と失敗，閉形式との比を調べる
numTrialRand = 400;
fprintf('\n=== (1) 一意性集合 ⇔ 全流域を覆う（random 400 試行，gamma > 10 を失敗とする）===\n');
fprintf('   M  覆う&成功  覆う&失敗  欠く&成功  欠く&失敗   P(失敗|欠く) P(失敗|覆う)\n');
coverStat = zeros(numel(sampleList),4); ratioStat = zeros(numel(sampleList),3);
ratioAll = cell(numel(sampleList),1);
for im = 1:numel(sampleList)
    numSample = sampleList(im);
    rng(1000+im)
    cnt = zeros(2,2); ratios = [];
    missCnt = zeros(numBasin,2);                            % 流域 b を欠く試行の [成功 失敗] 数
    for it = 1:numTrialRand
        idxS = randperm(numNodes,numSample).';
        matA = basisK(idxS,:); sv = svd(matA);
        if numel(sv) < numBand || min(sv) < 1e-12, gam = inf; else, gam = sqrt(sum(1./sv.^2)/numBand); end
        nb = accumarray(labelPts(idxS),1,[numBasin 1]);
        covers = all(nb >= 1); fails = ~(gam <= 10);
        cnt(2-covers,1+fails) = cnt(2-covers,1+fails) + 1;
        for b = find(nb == 0).', missCnt(b,1+fails) = missCnt(b,1+fails) + 1; end
        if covers
            gamPred = sqrt(sum(piBasin./nb)/numBand);
            ratios(end+1,1) = gam/gamPred; %#ok<AGROW>
        end
    end
    coverStat(im,:) = [cnt(1,1) cnt(1,2) cnt(2,1) cnt(2,2)];
    missStat{im} = missCnt; %#ok<SAGROW>
    ratioAll{im} = ratios;
    ratioStat(im,:) = [median(ratios) prctile(ratios,10) prctile(ratios,90)];
    fprintf('  %2d  %8d  %8d  %8d  %8d     %6.2f       %6.2f\n',numSample,coverStat(im,:), ...
        cnt(2,2)/max(sum(cnt(2,:)),1),cnt(1,2)/max(sum(cnt(1,:)),1));
end
fprintf('\n--- 流域 b を欠く試行の失敗率 P(失敗 | b を欠く)（行 M，列 b；障壁 %s）---\n',mat2str(round(basinInfo.barrier(:).',3)));
for im = 1:numel(sampleList)
    mc = missStat{im}; pr = mc(:,2)./max(sum(mc,2),1);
    fprintf('  M = %2d: %s   (欠く試行数 %s)\n',sampleList(im),mat2str(round(pr.',2)),mat2str(sum(mc,2).'));
end
fprintf('\n=== (2) 全流域を覆う random 集合：実測 gamma / 閉形式 sqrt(sum pi(b)/n_b / K)（中央値 [10%%, 90%%]）===\n');
for im = 1:numel(sampleList)
    fprintf('  M = %2d: %.3f [%.3f, %.3f]  (n = %d)\n',sampleList(im),ratioStat(im,:),numel(ratioAll{im}));
end

%% (4) 配分の最適性：総当たり vs 貪欲則
fprintf('\n=== (4) sum_b pi(b)/n_b の最小化：総当たり vs 貪欲則 pi(b)/(n_b(n_b+1)) ===\n');
allocOK = true(numel(sampleList),1);
okStr = @(tf) subsref({"不一致","一致"},struct("type","{}","subs",{{tf+1}}));
for im = 1:numel(sampleList)
    M = sampleList(im);
    % 貪欲
    nb = ones(numBasin,1);
    while sum(nb) < M
        [~,b] = max(piBasin./(nb.*(nb+1))); nb(b) = nb(b)+1;
    end
    objGreedy = sum(piBasin./nb);
    % 総当たり（各 n_b >= 1，合計 M）
    best = inf; bestN = [];
    comps = nchoosek(1:M-1,numBasin-1);                     % 区切り位置
    for ic = 1:size(comps,1)
        cuts = [0 comps(ic,:) M]; n = diff(cuts).';
        obj = sum(piBasin./n);
        if obj < best, best = obj; bestN = n; end
    end
    allocOK(im) = abs(objGreedy-best) <= 1e-12*max(1,best);
    fprintf('  M = %2d: greedy n_b = %-16s obj %.4g | brute-force n_b = %-16s obj %.4g  %s\n', ...
        M,mat2str(nb.'),objGreedy,mat2str(bestN.'),best,okStr(allocOK(im)));
end

%% (5) 過渡応答：PW_K の外の成分の減衰
gftAll = fcn_fieldgft(pts,S.uval,S.temperature,S.numNeighbors,[]);   % 全モード
lam = gftAll.eigVal(:); V = gftAll.basis;
lamK = lam(numBand+1);                                              % lambda_K（配列は 1 始まり）
rng(3)
f0 = randn(numNodes,1); f0 = f0/sqrt(sum(gibbsPi.*f0.^2));         % ||f0||_pi = 1
c0 = V.'*(gibbsPi.*f0);                                             % L^2(pi) 係数
tList = [0 0.5 1 2 3 5]/lamK;
lamKm1 = lam(numBand);                                              % lambda_{K-1}
fprintf('\n=== (5) 過渡応答（lambda_K = %.3g, lambda_{K-1} = %.3g）===\n',lamK,lamKm1);
fprintf('  ||(I-P_K) e^{-tL} f||_pi <= e^{-lambda_K t} ||(I-P_K) f||_pi（厳密）と，帯域内外の比\n');
fprintf('   t/λ_K   ||out||   上界 e^{-λ_K t}||out_0||   out/in 比   比の上界 e^{-(λ_K-λ_{K-1})t}×初期比\n');
outFrac = zeros(size(tList)); outNorm = zeros(size(tList));
for it = 1:numel(tList)
    ct = exp(-lam*tList(it)).*c0;
    outNorm(it) = sqrt(sum(ct(numBand+1:end).^2));
    inNorm = sqrt(sum(ct(1:numBand).^2));
    outFrac(it) = outNorm(it)/inNorm;
    fprintf('  %5.1f   %.3e   %.3e            %.3e   %.3e\n',tList(it)*lamK,outNorm(it), ...
        outNorm(1)*exp(-lamK*tList(it)),outFrac(it),outFrac(1)*exp(-(lamK-lamKm1)*tList(it)));
end

%% (6) 温度掃引：T ごとに流域を再計算（barrierMin = T）し K = B(T) として仮定 M への近さを見る
%   低温ほど脱出時間 exp(Delta U/T) が河道内の緩和より速く伸びるので，仮定 M に近づくはず
S2 = load(fullfile(resultDir,'sampling_study.mat'),'chebCoef');
fprintf('\n=== (6) 温度掃引（流域は T ごとに再計算，K = B(T)，random M = K の 400 試行）===\n');
fprintf('    T    B  max delta_k  ||aLa^T-I||  lam_K/lam_{K-1}  P(失敗|欠く)  P(失敗|覆う)  gamma比 中央値[10,90]%% (n)\n');
tempList = [0.07 0.06 0.05 0.04];
sweep = nan(numel(tempList),9);
for itp = 1:numel(tempList)
    Tt = tempList(itp);
    bT = fcn_fieldbasins(S2.chebCoef,Tt,240,Tt);
    Bt = bT.numBasin;
    labT = fcn_labelat(bT,pts);
    g = fcn_fieldgft(pts,S.uval,Tt,S.numNeighbors,Bt+1);
    Vt = g.basis(:,1:Bt); piT = g.gibbsPi(:);
    piB = accumarray(labT,piT,[Bt 1]);
    indT = zeros(numNodes,Bt); for b = 1:Bt, indT(labT==b,b) = 1; end
    dl = zeros(Bt,1); al = zeros(Bt,Bt);
    for k = 1:Bt
        al(k,:) = (accumarray(labT,piT.*Vt(:,k),[Bt 1])./max(piB,realmin)).';
        dl(k) = sqrt(sum(piT.*(Vt(:,k)-indT*al(k,:).').^2));
    end
    oe = norm(al*diag(piB)*al.'-eye(Bt));
    gapT = g.eigVal(Bt+1)/g.eigVal(Bt);
    rng(1001)
    c2 = zeros(2,2); rt = [];
    for it = 1:numTrialRand
        idxS = randperm(numNodes,Bt).';
        sv = svd(Vt(idxS,:));
        if numel(sv) < Bt || min(sv) < 1e-12, gam = inf; else, gam = sqrt(sum(1./sv.^2)/Bt); end
        nb = accumarray(labT(idxS),1,[Bt 1]); covers = all(nb>=1); fails = ~(gam <= 10);
        c2(2-covers,1+fails) = c2(2-covers,1+fails)+1;
        if covers, rt(end+1,1) = gam/sqrt(sum(piB./nb)/Bt); end %#ok<AGROW>
    end
    if isempty(rt), rt = nan; end
    sweep(itp,:) = [Tt Bt max(dl) oe gapT c2(2,2)/max(sum(c2(2,:)),1) c2(1,2)/max(sum(c2(1,:)),1) median(rt) numel(rt)];
    fprintf('  %.3f  %2d   %8.3f    %8.3f      %6.2f          %6.2f        %6.2f      %.2f [%.2f, %.2f] (%d)\n', ...
        Tt,Bt,max(dl),oe,gapT,sweep(itp,6),sweep(itp,7),median(rt),prctile(rt,10),prctile(rt,90),numel(rt));
    fprintf('           delta_k = %s\n',mat2str(round(dl.',3)));
end

save(fullfile(resultDir,'metastable_check.mat'),'tempList','sweep','missStat','piBasin','delta','alphaPC','orthoErr', ...
    'sampleList','coverStat','ratioStat','allocOK','lamK','tList','outFrac');
fprintf('保存: metastable_check.mat\n');

% -------------------------------------------------------------------------
function labelPts = fcn_labelat(basinInfo,pts)
%FCN_LABELAT 各点が属する集水域の番号（格子ラベルの最近傍）
axisVec = basinInfo.gridX(1,:);
numGrid = numel(axisVec);
ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
labelPts = basinInfo.label(sub2ind([numGrid numGrid],iy,ix));
labelPts = labelPts(:);
end
