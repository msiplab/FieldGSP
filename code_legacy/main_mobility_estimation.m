%MAIN_MOBILITY_ESTIMATION 場からグラフを作り，観測データから移動度 kappa をデータ駆動で推定する
%
%   設定（原稿 2026-09-24 版：ICASSP 2027 投稿と信号処理シンポジウム 2026 予稿）
%     場 U（河道に傾斜あり，chanSlope）→ 離散化（N = 100 点，k = 10 近傍）→ 観測点 S（公称
%     kappa = 1 のグラフの低次モードで貪欲法／場の規則／無作為，M = 5）→ 時系列観測 f(t_j)|_S
%     （J = 72 時刻，等間隔 dt）→ 領域ごとの移動度 kappa_rr と河岸の kappa_b の推定（P = 6）．
%   真の移動度は U とは独立に与える（fcn_mobilityedges_true：河川内 4，堤防 0.2，河道外 0.8．
%     原稿 5.1 節 表 1 (c)）．河川の範囲は推定モデルの河床領域（bed）と同じ．堤防の値は人工構造物の
%     事前知識で，U からは読めない．
%   推定モデル（原稿 4 章 式(5)）：場から定めた領域 bed, slp, w2, w3, w4（fcn_regionlabels）ごとの
%     定数 kappa_rr，河岸（bed と他領域の境界）に独立な kappa_b，他の境界は両側の調和平均
%     （fcn_mobilityedges_model）．U は既知，kappa は未知．
%   励振 f0（初期状態）は既知：(i) 一様に広がる乱数（学習），(ii) 河道上流の Gauss 山（試験）．
%
%   推定法（原稿 式(7)，表 1 (e)）：非線形最小二乗（lsqnonlin，log kappa でパラメータ化，中心差分，
%     初期値 kappa ≡ 2, 1, 1/2 の最良解：fcn_fitmobility）
%     r(kappa) = y - [ V(kappa) e^{-Lambda(kappa) t_j} V(kappa)^T Pi f0 ]_S   （全モードで厳密）
%   同定可能性（原稿 命題 2 式(8)，5.2 節 図 4(a)）：真の kappa における感度 max_t |d f(t)(x)/d log kappa_i|
%     を中心差分で求め，観測点 x の領域ごとに中央値をとる．深い点から高い領域のパラメータは
%     Gibbs 比 pi(N_i)/pi_x ≈ e^{-Delta U/T} の因子で減衰して見えない．
%   時間標本化（原稿 4.3 節 (iii)，5.1 節）：dt は最も速い脱出を分解し，J dt は最も遅い緩和の
%     減衰が読める長さ（平衡まで待つ必要はない）．dt を 2 通り試す．
%
%   参考: fcn_terrainpotential(chanSlope), fcn_langevingenerator(mobility), fcn_fieldgft, fcn_samplingset

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');

%% パラメータ
rng(7)
chanSlope = 0.3; T = 0.07; numNodes = 100; numNeighbors = 10; chebDegree = 64;
depthDelta = 0.75;                                      % 推定モデルの領域：河道流域を河床（河道底から depthDelta 以内）と斜面に分ける
leveeMob = 0.2;                                        % 真の設定：河道内外をまたぐ辺の移動度（堤防・河岸）
ifacePairs = [1 0];                                    % 推定モデルの境界パラメータ：河床（河川，1）と他の全領域の境界 = 河岸・堤防
numTime = 72;                                          % 観測時刻数 J
dtList = [0.05 0.5];                                   % 時間刻み（速い緩和を解像する／しない）
kappaInit = 2;                                         % 推定の初期値（全流域共通）

%% 1. 場と流域（点もグラフも使わない）
fieldFun = @(x,y) fcn_terrainpotential(x,y,chanSlope);
chebCoef = fcn_chebcoef2d(fieldFun,chebDegree);
basinInfo = fcn_fieldbasins(chebCoef,T,240,T);
B = basinInfo.numBasin; K = B;
[~,chanBasin] = min(basinInfo.minVal);                 % 最深の流域 = 河道
fprintf('=== 1. 場（河道傾斜 %.2f）：流域 B = %d，河道の流域 = %d，障壁 %s，Gibbs 質量 %s\n', ...
    chanSlope,B,chanBasin,mat2str(round(basinInfo.barrier(:).',3)),mat2str(basinInfo.gibbsMass(:).',2));

%% 2. 離散化，推定モデルの領域，真の移動度（U とは独立に与える）
pts = 2*rand(numNodes,2)-1;
uval = fcn_chebval2d(chebCoef,pts(:,1),pts(:,2));
[lab,regionInfo] = fcn_regionlabels(basinInfo,chebCoef,pts,depthDelta);   % 推定モデル：場から定めた領域
P = regionInfo.numRegion; K = P;
[mi,mj] = fcn_edgelist(pts,uval,T,numNeighbors);                         % k 近傍グラフの辺
[MedgeTrue,trueInfo] = fcn_mobilityedges_true(pts,mi,mj,leveeMob,lab==1);% 真の辺移動度（河川 = 河床領域：内 4，堤防 0.2，外 0.8）
mobTrue = trueInfo.mobNode;                                               % 真の節点移動度（河川内 4，河川外は偏り）
useTrend = false;                                                         % 領域定数のみ（true にすると一次の傾き x1, x2 を推定モデルに加える．補足資料の検討用）
numParam = P + size(ifacePairs,1) + 2*useTrend;
paramName = [regionInfo.name, {'banks (river boundary)'}, {'trend a1','trend a2'}]; paramName = paramName(1:numParam);
kappaRef = zeros(numParam,1);                                             % 参考値：領域は真の節点値の平均（傾きを除いた切片），界面は真の辺値の平均
if useTrend
    aTrue = [0.3; -0.2]; kappaRef(P+size(ifacePairs,1)+(1:2)) = aTrue;   % 真の偏り（useTrend のときは fcn_mobilityedges_true にも渡す）
    for r = 1:P, if r == 1, kappaRef(r) = mean(mobTrue(lab==r)); else, kappaRef(r) = mean(mobTrue(lab==r) - pts(lab==r,:)*aTrue); end, end
else
    for r = 1:P, kappaRef(r) = mean(mobTrue(lab==r)); end
end
for q = 1:size(ifacePairs,1)
    a = ifacePairs(q,1); b = ifacePairs(q,2);
    if b == 0, m = xor(lab(mi)==a,lab(mj)==a); else, m = (lab(mi)==a & lab(mj)==b) | (lab(mi)==b & lab(mj)==a); end
    kappaRef(P+q) = mean(nonzeros(MedgeTrue(sub2ind([numNodes numNodes],mi(m),mj(m)))));
end
kappaTrue = kappaRef;                                                     % 以降の相対誤差はこの参考値に対して測る
gftModel = @(theta) fcn_fieldgft(pts,uval,T,numNeighbors,[],fcn_mobilityedges_model(theta,lab,mi,mj,ifacePairs,pts));
fprintf('  パラメータ %s\n  各領域の点数 %s，参考値（領域平均・界面平均）%s，河川内の辺 %d 本，堤防の辺 %d 本\n',strjoin(paramName,' / '), ...
    mat2str(accumarray(lab,1,[P 1]).'),mat2str(round(kappaRef.',3)),trueInfo.numRiver,trueInfo.numCross);

%% 3. 観測点：公称 kappa = 1 の作用素の GFT で貪欲法（場の規則・無作為も比較用）
gftNom = fcn_fieldgft(pts,uval,T,numNeighbors,[]);
gftTrue = fcn_fieldgft(pts,uval,T,numNeighbors,[],MedgeTrue);
fprintf('  公称 lambda_1..%d = %s\n  真   lambda_1..%d = %s\n',2*K,mat2str(gftNom.eigVal(2:2*K+1).',3),2*K,mat2str(gftTrue.eigVal(2:2*K+1).',3));
for kk = 1:2*K   % 真のモードの領域ごとの pi 質量（どの領域のモードか）
    m = accumarray(lab,gftTrue.gibbsPi.*gftTrue.basis(:,kk+1).^2,[P 1]);
    fprintf('    真のモード %d（lambda = %.3g）の領域別 pi 質量 %s\n',kk,gftTrue.eigVal(kk+1),mat2str(m.',2));
end
sets = struct('name',{},'idx',{});
M = K;
sets(end+1) = struct('name',sprintf('field  M=%d',M),'idx',fcn_fieldset_local(uval,lab,P)); %#ok<SAGROW>
sets(end+1) = struct('name',sprintf('greedy M=%d',M),'idx',fcn_samplingset(pts,M,"greedy",basis=gftNom.basis(:,1:K))); %#ok<SAGROW>
rng(3); sets(end+1) = struct('name',sprintf('random M=%d',K),'idx',fcn_samplingset(pts,K,"random")); %#ok<SAGROW>
for is = 1:numel(sets), fprintf('  %-14s 観測点の領域 %s\n',sets(is).name,mat2str(lab(sets(is).idx).')); end

%% 4. 初期パターン（既知の励振）
yc = -0.64 + 0.12*sin(3.0*(-0.6));
f0 = {rand(numNodes,1), exp(-((pts(:,1)+0.6).^2 + (pts(:,2)-yc).^2)/(2*0.15^2))};
f0name = {'uniform random','Gaussian bump'};

%% 5. 推定と同定可能性
opts = optimoptions('lsqnonlin','Display','off','FunctionTolerance',1e-14,'StepTolerance',1e-12, ...
    'OptimalityTolerance',1e-12,'MaxFunctionEvaluations',5000,'FiniteDifferenceType','central');
results = struct('set',{},'f0',{},'dt',{},'kappaHat',{},'relErr',{},'relErrB',{},'sv',{},'sens',{});
fprintf('\n=== 5. 領域ごとの移動度 theta_r の推定（参考値 = 領域平均 %s，初期値 %g）===\n',mat2str(round(kappaTrue.',3)),kappaInit);
for idt = 1:numel(dtList)
    dt = dtList(idt); tList = dt*(1:numTime);
    fprintf('\n--- dt = %.3g，t ∈ [%.3g, %.3g]（1/lambda_1 = %.3g，1/lambda_%d = %.3g）---\n', ...
        dt,tList(1),tList(end),1/gftTrue.eigVal(2),2*K,1/gftTrue.eigVal(2*K+1));
    fprintf('%-14s %-16s %-30s %-8s %-30s %s\n','観測点','初期値','推定 kappa_b','rel.err','流域別 |err|/kappa','感度行列の特異値（真値）');
    for is = 1:numel(sets)
        idxS = sets(is).idx;
        for ic = 1:2
            Y = fcn_trajectory(gftTrue,f0{ic},tList,idxS);
            resid = @(z) Y(:) - reshape(fcn_trajectory(gftModel(fcn_unpack(z,numParam,useTrend)),f0{ic},tList,idxS),[],1);
            z1 = fcn_fitmobility(resid,numParam-2*useTrend,numParam,kappaInit,opts);
            kHat = fcn_unpack(z1,numParam,useTrend);
            relErrB = abs(kHat-kappaTrue)./max(abs(kappaTrue),1e-6); relErr = norm(kHat-kappaTrue)/norm(kappaTrue);
            % 同定可能性：真値での感度行列（中心差分）の特異値と，列ノルム（流域ごとの感度）
            Jm = zeros(numel(Y),numParam); h = 1e-4;
            zt = fcn_pack(kappaTrue,numParam,useTrend);
            for b = 1:numParam
                lp = zt; lm = zt; lp(b) = lp(b)+h; lm(b) = lm(b)-h;
                Jm(:,b) = reshape(fcn_trajectory(gftModel(fcn_unpack(lp,numParam,useTrend)),f0{ic},tList,idxS) ...
                        - fcn_trajectory(gftModel(fcn_unpack(lm,numParam,useTrend)),f0{ic},tList,idxS),[],1)/(2*h);
            end
            sv = svd(Jm); sens = sqrt(sum(Jm.^2,1)).';
            fprintf('%-14s %-16s %-30s %-8.3f %-30s %s\n',sets(is).name,f0name{ic},mat2str(round(kHat.',3)), ...
                relErr,mat2str(round(relErrB.',3)),mat2str(sv.',2));
            results(end+1) = struct('set',sets(is).name,'f0',f0name{ic},'dt',dt,'kappaHat',kHat,'relErr',relErr, ...
                'relErrB',relErrB,'sv',sv,'sens',sens); %#ok<SAGROW>
        end
    end
end
%% 6. 感度の領域依存（命題の確認）：dt = dtList(end)，一様励振で，全点 x での
%     max_t |d f(t)(x)/d log theta_c| を，x の領域ごとに集計する（参考値 kappaRef で評価）．
%     可逆性から |d f(t)(x)/d theta_c| <= t ||L^(c) f|| pi(N_c)/pi(x)：
%     領域 c より深い点（pi(x) >> pi(N_c)）からは theta_c は見えない．
tList = dtList(end)*(1:numTime); h = 1e-4; piN = gftTrue.gibbsPi(:);
sensAll = zeros(numNodes,numParam);
zt = fcn_pack(kappaTrue,numParam,useTrend);
for b = 1:numParam
    lp = zt; lm = zt; lp(b) = lp(b)+h; lm(b) = lm(b)-h;
    Yp = fcn_trajectory(gftModel(fcn_unpack(lp,numParam,useTrend)),f0{1},tList,1:numNodes);
    Ym = fcn_trajectory(gftModel(fcn_unpack(lm,numParam,useTrend)),f0{1},tList,1:numNodes);
    sensAll(:,b) = max(abs(Yp-Ym),[],2)/(2*h);
end
piBasin = accumarray(lab,piN,[P 1]);
sensByBasin = zeros(P,numParam);     % 行：観測点の流域，列：kappa_c，値：中央値
fprintf('\n=== 6. 感度 max_t |d f(t)(x)/d log theta_c| の中央値（行：x の領域，列：c；dt = %.3g，一様励振）===\n',dtList(end));
fprintf('  領域の Gibbs 質量 pi(R_c) = %s\n',mat2str(piBasin.',2));
for bx = 1:P
    sensByBasin(bx,:) = median(sensAll(lab==bx,:),1);
    fprintf('  x in region %d (%s): %s\n',bx,regionInfo.name{bx},mat2str(sensByBasin(bx,:),2));
end
% 6b. 同じ感度を dtList の各記録で求めて保存する（2026-09-30 追加．上の sensAll, sensByBasin は従来どおり
%     dtList(end) = 0.5 の値のまま）．表 1 の推定・予測は dtList(1) = 0.05 の記録なので，図 4(a) を
%     推定と同じ記録で描くときは sensByBasinDt(:,:,1) を使う（main_mobility_figure2 の FIELDGSP_FIG4_SENSDT）．
sensAllDt = zeros(numNodes,numParam,numel(dtList)); sensByBasinDt = zeros(P,numParam,numel(dtList));
for idt = 1:numel(dtList)
    tList = dtList(idt)*(1:numTime);
    for b = 1:numParam
        lp = zt; lm = zt; lp(b) = lp(b)+h; lm(b) = lm(b)-h;
        Yp = fcn_trajectory(gftModel(fcn_unpack(lp,numParam,useTrend)),f0{1},tList,1:numNodes);
        Ym = fcn_trajectory(gftModel(fcn_unpack(lm,numParam,useTrend)),f0{1},tList,1:numNodes);
        sensAllDt(:,b,idt) = max(abs(Yp-Ym),[],2)/(2*h);
    end
    for bx = 1:P, sensByBasinDt(bx,:,idt) = median(sensAllDt(lab==bx,:,idt),1); end
    if dtList(idt) ~= dtList(end)
        fprintf('  （dt = %.3g の記録，t ≤ %.3g）\n',dtList(idt),tList(end));
        for bx = 1:P, fprintf('  x in region %d (%s): %s\n',bx,regionInfo.name{bx},mat2str(sensByBasinDt(bx,:,idt),2)); end
    end
end
save(fullfile(resultDir,'mobility_estimation.mat'),'chanSlope','T','numNodes','numNeighbors','kappaTrue','kappaRef','mobTrue','chanBasin', ...
    'basinInfo','regionInfo','depthDelta','P','numParam','paramName','ifacePairs','leveeMob','useTrend','mi','mj','MedgeTrue','trueInfo', ...
    'pts','uval','lab','sets','dtList','numTime','f0','f0name','results','kappaInit','sensAll','sensByBasin','piBasin','sensAllDt','sensByBasinDt');
fprintf('保存: mobility_estimation.mat\n');

% -------------------------------------------------------------------------
function Y = fcn_trajectory(g,f0,tList,idxS)
%FCN_TRAJECTORY GFT で f(t) = V e^{-Lambda t} V^T Pi f0 を計算し，S に制限する（M×J）
c0 = g.basis.'*(g.gibbsPi(:).*f0);
Y = g.basis(idxS,:)*(exp(-g.eigVal(:)*tList).*c0);
end

function theta = fcn_unpack(z,numParam,useTrend)
%FCN_UNPACK 最適化変数 z（正のパラメータは log，傾きはそのまま）→ theta
nPos = numParam - 2*useTrend; theta = [exp(min(max(z(1:nPos),-20),20)); z(nPos+1:end)];
end
function z = fcn_pack(theta,numParam,useTrend)
nPos = numParam - 2*useTrend; z = [log(theta(1:nPos)); theta(nPos+1:end)];
end

function idxS = fcn_fieldset_local(uval,lab,P)
%FCN_FIELDSET_LOCAL 場の規則：各領域の最深点（U 最小）を 1 点ずつ選ぶ（M = P）
idxS = zeros(P,1);
for r = 1:P, cand = find(lab==r); [~,im] = min(uval(cand)); idxS(r) = cand(im); end
idxS = sort(idxS);
end

function labelPts = fcn_labelat_local(basinInfo,pts) %#ok<DEFNU>
axisVec = basinInfo.gridX(1,:); numGrid = numel(axisVec);
ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
labelPts = basinInfo.label(sub2ind([numGrid numGrid],iy,ix)); labelPts = labelPts(:);
end
