function idxS = fcn_samplingset(pts,numSample,rule,opt)
%FCN_SAMPLINGSET 標本集合を四つの規則で選ぶ
%
%   idxS = FCN_SAMPLINGSET(pts,numSample,rule,opt)
%
%   規則
%     "random" : 頂点を一様無作為に選ぶ（設計しない場合の基準）
%     "spread" : 座標のみを用いた最遠点標本化（幾何だけを使う対照）
%     "field"  : 各準安定集水域の最深頂点を種とし，残りは Gibbs 質量 pi(b) で
%                窪地に配分する（次の点は pi(b)/(n_b(n_b+1)) 最大の窪地の
%                未選択最深頂点）．準安定近似では誤差増幅率が
%                gamma^2 = (1/K) sum_b pi(b)/n_b となり，この配分がそれを最小化する．
%                （グラフを一切作らずに決まる規則．opt.basinInfo が必要）
%     "fieldcover" : 同じ種から，残りを座標の最遠点で広げる（領域を覆う配置．
%                離散化のための N 点の配置に用いる）
%     "greedy" : グラフフーリエ基底から sigma_min を貪欲最大化する
%                （グラフとそのスペクトルを要する上限の基準．opt.basis が必要）
%     "fieldgreedy" : 最初の K 点を "field" で決め，残りを "greedy" と同じく
%                sigma_min の貪欲最大化で足す（opt.basinInfo と opt.basis が必要）
%
%   "field" だけが，グラフを構成する前に，場と点の座標のみから決まる．
%   これは離散化と標本化が同一の設計決定であることの実装上の表現である．
%
%   入力
%     pts        : N×2 の点座標
%     numSample  : 標本数 M
%     rule       : "random" | "spread" | "field" | "fieldcover" | "greedy" | "fieldgreedy"
%     opt.basinInfo : fcn_fieldbasins の出力（rule="field","fieldcover"）
%     opt.basis     : N×K のグラフフーリエ基底（rule="greedy"）
%
%   出力
%     idxS       : M×1 の標本頂点番号（昇順）
%
%   参考: fcn_fieldbasins, fcn_fieldgft, main_sampling_study
%
%   現行原稿（2026-09-24 版）との対応
%     5.1 節 表 1 (d)  観測集合は "greedy" と "random"（M = 5）．"greedy" は公称グラフ（kappa = 1）の
%                    低次 K = 5 モード V_K に対し，M = K なので列ピボット QR の段だけが走る（M > K なら
%                    残りは sigma_min の貪欲最大化）．"random" は rng(3) の非復元一様抽出．
%                    いずれも真の移動度を使わない．4.3 節 (ii)，5.2 節：貪欲法は bed に 3 点，w3，w4 に 1 点，
%                    無作為は bed, w2, w3 を欠く．
%
%   前版の原稿（2026-09-17 版，補足資料 Part B）との対応
%     3.5 節 命題 2  仮定 1（低次モードが流域上で定数）の下で，S が一意性集合 ⇔ 全流域に交わる，
%                    gamma^2 = (1/K) sum_b pi(b)/n_b（厳密），貪欲配分 pi(b)/(n_b(n_b+1)) が最適．
%                    "field" 規則はこの命題の (i)(iii) の実装．検証は main_metastable_check
%     3.5 節         一意性集合 [Pesenson 2008]，臨界標本数 M = K．既存の規則（sigma_min の
%                    貪欲最大化，spectral proxies，センサ選択）はグラフか基底を要する
%                    —— "greedy" がその代表として原稿の参照値になる
%     3.6 節 手順(c)(d)  (c) N 点の配置 = "fieldcover"，(d) 観測点の選択 = "field"
%     4.4 節・表 1   random / spread / field / greedy の誤差増幅率
%                    gamma = sqrt(tr((A'A)^{-1})/K)，A = V_K(S,:)（fcn_setquality）
%                    field：各窪地の最深頂点（種）＋ pi(b)/(n_b(n_b+1)) 最大の窪地へ追加．
%                    gamma^2 ≈ (1/K) sum_b pi(b)/n_b が field 列と 6% 以内で一致（N = 7200）．
%                    field と greedy は入れ子 S_M ⊂ S_{M+1}
%     4.4 節         N = 200 の配置を "fieldcover" で決めると離散化誤差 0.66（一様 2.95），
%                    M = 2K の増幅率 0.227（一様 0.585）
%
%   引用先の原著との対応
%     Pesenson (2008) Trans. Amer. Math. Soc. 360
%       PW_K 上で制限写像が単射になる頂点集合 = uniqueness set．gamma < inf がその判定．
%     Chen, Varma, Sandryhaila & Kovačević (2015) IEEE Trans. Signal Process. 63
%       帯域制限グラフ信号の標本化定理と，V_K の行の sigma_min を最大化する貪欲選択．
%       "greedy" の score = min(svd(basisK(S,:))) はこれ．初期化の列ピボット QR も同論文の流儀．
%     Anis, Gadde & Ortega (2016) IEEE Trans. Signal Process. 64
%       固有分解を避ける spectral proxies による貪欲選択．原稿 4.4 節では "greedy" の
%       出典として Chen 2015 と並記．本コードは N = 7200 なので eigs（シフト・インバート）で低次モードだけを求める．
%     Joshi & Boyd (2009) IEEE Trans. Signal Process. 57 / Manohar et al. (2018) IEEE Control Syst. Mag. 38
%       古典的なセンサ選択（凸緩和，QR ピボット）．いずれも基底 V_K を前提とする組合せ
%       探索のヒューリスティック（原稿 3.5 節）であり，場だけから決まる "field" の対比相手．
%     Bovier et al. (2004) / Deuflhard & Weber (2005)
%       u_k が各窪地上でほぼ定数という準安定近似が，gamma^2 の閉形式と Gibbs 質量に
%       よる配分規則の根拠（main_fieldmass_check で検証）．

arguments
    pts (:,2) double
    numSample (1,1) double {mustBePositive,mustBeInteger}
    rule (1,1) string {mustBeMember(rule,["random","spread","field","fieldcover","greedy","fieldgreedy"])}
    opt.basinInfo struct = struct([])
    opt.basis double = []
    opt.uval double = []
end

numNodes = size(pts,1);

switch rule
    case "random"
        idxS = randperm(numNodes,numSample).';

    case "spread"
        idxS = fcn_farthestpoint(pts,(1:numNodes).',numSample,[0 0]);

    case {"field","fieldcover"}
        basinInfo = opt.basinInfo;
        assert(~isempty(fieldnames(basinInfo)),"field 規則には basinInfo が要る")
        labelPts = fcn_labelat(basinInfo,pts);
        numBasin = basinInfo.numBasin;

        % 窪地ごとの候補を「深さ」の順に並べる（uval が無ければ極小点への距離で代用）
        candByBasin = cell(numBasin,1);
        for ib = 1:numBasin
            cand = find(labelPts == ib);
            if isempty(opt.uval)
                depth = vecnorm(pts(cand,:)-basinInfo.minPos(ib,:),2,2);
            else
                depth = opt.uval(cand);
            end
            [~,ord] = sort(depth,'ascend');
            candByBasin{ib} = cand(ord);
        end

        % 種：各準安定集水域の最深頂点（深い窪地から順に）
        %   帯域制限信号は各窪地にほぼ独立な自由度をもつため，
        %   一意性集合はすべての窪地を「触れ」なければならない．
        idxS = zeros(0,1);
        numTaken = zeros(numBasin,1);
        for ib = 1:min(numSample,numBasin)
            if isempty(candByBasin{ib}), continue, end
            idxS(end+1,1) = candByBasin{ib}(1); %#ok<AGROW>
            numTaken(ib) = 1;
        end

        if rule == "field"
            % 残余予算：Gibbs 質量 pi(b) で窪地に配分する（場のみを使う）
            %   準安定近似 gamma^2 = (1/K) sum_b pi(b)/n_b を最も下げる窪地，
            %   すなわち pi(b)/(n_b(n_b+1)) が最大の窪地に，未選択の最深頂点を足す．
            gibbsMass = basinInfo.gibbsMass(:);
            while numel(idxS) < numSample
                gain = gibbsMass./(max(numTaken,1).*(numTaken+1));
                for ib = 1:numBasin
                    if numTaken(ib) >= numel(candByBasin{ib}), gain(ib) = -inf; end
                end
                [~,ib] = max(gain);
                if isinf(gain(ib)), break, end
                numTaken(ib) = numTaken(ib) + 1;
                idxS(end+1,1) = candByBasin{ib}(numTaken(ib)); %#ok<AGROW>
            end
        else
            % 残余予算：既に置いた点から最も遠い頂点へ順に置く（座標のみを使う）
            if numel(idxS) < numSample
                distMin = min(pdist2(pts,pts(idxS,:)),[],2).^2;
                while numel(idxS) < numSample
                    [~,iNext] = max(distMin);
                    idxS(end+1,1) = iNext; %#ok<AGROW>
                    distMin = min(distMin,sum((pts-pts(iNext,:)).^2,2));
                end
            end
        end

    case {"greedy","fieldgreedy"}
        basisK = opt.basis;
        assert(~isempty(basisK),"greedy 規則には basis が要る")
        numBand = size(basisK,2);
        if rule == "fieldgreedy"
            % 最初の K 点は場の規則（各集水域の最深頂点）．グラフは追加点にだけ使う
            idxS = fcn_samplingset(pts,min(numSample,numBand),"field",basinInfo=opt.basinInfo,uval=opt.uval);
        else
            % 最初の K 点は列ピボット QR（標準的な貪欲標本化の初期化）
            [~,~,piv] = qr(basisK.',"vector");
            idxS = piv(1:min(numSample,numBand)).';
        end
        % 残りは sigma_min を貪欲に最大化する
        for it = numBand+1:numSample
            rest = setdiff((1:numNodes).',idxS);
            score = zeros(numel(rest),1);
            for ir = 1:numel(rest)
                score(ir) = min(svd(basisK([idxS;rest(ir)],:)));
            end
            [~,ibest] = max(score);
            idxS = [idxS; rest(ibest)]; %#ok<AGROW>
        end
end

idxS = sort(idxS(:));

end

% -------------------------------------------------------------------------
function idxSel = fcn_farthestpoint(pts,cand,numTake,seedPos)
%FCN_FARTHESTPOINT seedPos に最も近い点から始める最遠点標本化
numTake = min(numTake,numel(cand));
posC = pts(cand,:);
[~,iSeed] = min(sum((posC-seedPos).^2,2));
idxSel = cand(iSeed);
dmin = sum((posC-posC(iSeed,:)).^2,2);
for it = 2:numTake
    [~,inext] = max(dmin);
    idxSel = [idxSel; cand(inext)]; %#ok<AGROW>
    dmin = min(dmin,sum((posC-posC(inext,:)).^2,2));
end
end

% -------------------------------------------------------------------------
function labelPts = fcn_labelat(basinInfo,pts)
%FCN_LABELAT 各点が属する集水域の番号を格子から引く
axisVec = basinInfo.gridX(1,:);
numGrid = numel(axisVec);
ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
labelPts = basinInfo.label(sub2ind([numGrid numGrid],iy,ix));
end
