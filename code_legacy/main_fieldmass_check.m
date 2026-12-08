%MAIN_FIELDMASS_CHECK 追加標本を Gibbs 質量で窪地に配分する場の規則の検証
%
%   main_sampling_study の結果（sampling_study.mat）を読み，M > K の追加標本を
%   窪地に配分する規則を比較する．グラフは一切使わない（U と座標と窪地情報のみ）．
%
%   理論（準安定近似）
%     モード u_k は各窪地上でほぼ定数で，L2(pi) 正規直交なので，窪地 b に n_b 点
%     を置いた標本集合の誤差増幅率は
%         gamma^2 = (1/K) * sum_b pi(b) / n_b
%     で近似される（pi(b) は窪地 b の Gibbs 質量）．M = K では gamma = 1/sqrt(K)．
%     これを最小化する配分は n_b ∝ sqrt(pi(b)) で，貪欲には
%         b* = argmax_b pi(b) / (n_b (n_b+1))
%     の窪地に次の点を足せばよい．窪地内の位置は近似の範囲では無関係．
%
%   比較する規則
%     field     : 既存（窪地の最深点を種に，残りは座標の最遠点）
%     mass-deep : 上の配分規則．窪地内では未選択の最深頂点を足す
%     mass-fps  : 上の配分規則．窪地内では選択済み点から最も遠い頂点を足す
%     greedy    : グラフの基底から sigma_min を貪欲最大化（参照）
%     pred      : 理論値 sqrt(sum_b pi(b)/n_b / K)（mass 配分の n_b で評価）
%
%   参考: fcn_samplingset, fcn_fieldbasins, main_fieldgreedy_check
%
%   原稿（ICASSP 2027, Field GSP）との対応：4.4 節
%     mass-deep が表 1 の field 列（fcn_samplingset "field"）．pred = sqrt((1/K) sum_b pi(b)/n_b)
%     が「the field also predicts gamma itself … within 3%」の根拠．n_b の列が入れ子
%     S_M ⊂ S_{M+1} を示す．
%   引用先との対応：u_k が窪地上でほぼ定数という近似は Bovier et al. (2004) の準安定性と
%   Deuflhard & Weber (2005) の PCCA+（膜状固有ベクトル）に基づく．

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'sampling_study.mat'));

numBand = size(S.basisK,2);
ampOf = @(idx) sqrt(trace(inv(S.basisK(idx,:).'*S.basisK(idx,:)))/numBand);
labelPts = S.labelPts(:);
gibbsMass = S.basinInfo.gibbsMass(:);
numBasin = S.basinInfo.numBasin;

fprintf('窪地の Gibbs 質量 pi(b): %s\n',mat2str(gibbsMass.',3));

% 実現した基底が窪地上でどれだけ定数に近いか（準安定近似の確認）
fprintf('窪地ごとの u_k の平均 / 標準偏差（列 = モード k）\n');
for ib = 1:numBasin
    idxB = find(labelPts == ib);
    mu = mean(S.basisK(idxB,:),1); sd = std(S.basisK(idxB,:),0,1);
    fprintf('  窪地%d (n=%3d): ',ib,numel(idxB));
    fprintf('%+.3f/%.3f ',[mu;sd]); fprintf('\n');
end

sampleList = S.sampleList;
ampMassDeep = zeros(numel(sampleList),1);
ampMassFps  = zeros(numel(sampleList),1);
ampPred     = zeros(numel(sampleList),1);
allocStore  = zeros(numel(sampleList),numBasin);

fprintf('\n%4s %8s %9s %9s %8s %8s\n','M','field','mass-deep','mass-fps','pred','greedy');
for im = 1:numel(sampleList)
    M = sampleList(im);

    % --- 配分 n_b（各窪地 >= 1，以降は pi(b)/(n_b(n_b+1)) 最大の窪地へ）---
    nAlloc = ones(numBasin,1);
    while sum(nAlloc) < M
        gain = gibbsMass ./ (nAlloc.*(nAlloc+1));
        [~,ib] = max(gain);
        nAlloc(ib) = nAlloc(ib) + 1;
    end
    allocStore(im,:) = nAlloc.';
    ampPred(im) = sqrt(sum(gibbsMass./nAlloc)/numBand);

    % --- 窪地内の頂点選択：最深順 ---
    idxDeep = zeros(0,1);
    for ib = 1:numBasin
        cand = find(labelPts == ib);
        [~,ord] = sort(S.uval(cand),'ascend');
        take = min(nAlloc(ib),numel(cand));
        idxDeep = [idxDeep; cand(ord(1:take))]; %#ok<AGROW>
    end
    ampMassDeep(im) = ampOf(idxDeep);

    % --- 窪地内の頂点選択：最深点を種に窪地内で最遠点 ---
    idxFps = zeros(0,1);
    for ib = 1:numBasin
        cand = find(labelPts == ib);
        [~,iDeep] = min(S.uval(cand));
        sel = cand(iDeep);
        dmin = sum((S.pts(cand,:)-S.pts(sel,:)).^2,2);
        while numel(sel) < min(nAlloc(ib),numel(cand))
            [~,inext] = max(dmin);
            sel = [sel; cand(inext)]; %#ok<AGROW>
            dmin = min(dmin,sum((S.pts(cand,:)-S.pts(cand(inext),:)).^2,2));
        end
        idxFps = [idxFps; sel]; %#ok<AGROW>
    end
    ampMassFps(im) = ampOf(idxFps);

    fprintf('%4d %8.3f %9.3f %9.3f %8.3f %8.3f   n_b=%s\n', M, ...
        S.ampErr(im,S.ruleList=="field"), ampMassDeep(im), ampMassFps(im), ...
        ampPred(im), S.ampErr(im,S.ruleList=="greedy"), mat2str(nAlloc.'));
end

save(fullfile(resultDir,'fieldmass_check.mat'), ...
    'sampleList','ampMassDeep','ampMassFps','ampPred','allocStore','gibbsMass')
fprintf('保存: fieldmass_check.mat\n');
