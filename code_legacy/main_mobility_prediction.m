%MAIN_MOBILITY_PREDICTION 推定した移動度による予測を，移動度を使わない基準と予測誤差で比べる
%
%   設定は main_mobility_estimation と同じ（その結果 mobility_estimation.mat を読む）．
%   学習：一様励振 f0 を観測点 S（M = K = 5）で J 時刻観測（等間隔 dt）．雑音は環境変数
%   FIELDGSP_NOISE（既定 0，原稿では 0.01）：学習観測 Y = f(t_j)|_S に平均 0 の Gauss 雑音を加え，
%   標準偏差は std(Y(:)) の FIELDGSP_NOISE 倍（原稿 5.1 節 表 1 (d)「1% の雑音」）．dt は FIELDGSP_DT．
%   FIELDGSP_MAXFEVAL（既定 5000）：lsqnonlin の評価回数の上限（反復回数の上限も比例して上げる）．既定以外では
%   結果を mobility_prediction_<tag>_feval<値>.mat に保存する（2026-09-30 追加．信号処理シンポジウム用の再比較）．
%   手法
%     (1) field + kappa_b   : 場のグラフ上で流域ごとの移動度 kappa_b を非線形最小二乗で推定（提案）
%     (2) field + kappa     : 同じく単一の kappa を推定（流域ごとの必要性を見る）
%     (3) field, kappa = 1  : 公称作用素（推定なし）
%     (4) field modes + rates: 場のグラフの公称 GFT 基底 V_K（kappa = 1）を辞書に固定し，各モードの
%                             減衰率 lambda_k（k = 1..K-1，lambda_0 = 0）を時系列全体から非線形最小二乗で
%                             学習する（初期係数は変数射影で消去）．モードを固定した DMD に相当し，
%                             K > M でも決まる．K = 4, 8, 16（移動度を使わないデータ駆動）
%     (3b) dist.+kappa       : 場を使わない距離重みグラフ（同じ k 近傍，重み k_mn のみ，組合せラプラシアン L_d）上の
%                             拡散 f(t) = e^{-t kappa L_d} f0 で，一様な kappa だけを学習（U を全く使わない基準）
%     (5) distance modes + rates: 場を使わない距離重みグラフ（同じ k 近傍，重み k_mn のみ，組合せ
%                             ラプラシアン，Euclid 正規直交基底）で (4) と同じ．K = 4, 8, 16
%     (6) DMD on S          : 観測系列 y_j だけの exact DMD（場もグラフも使わない．S 上のみ予測）
%   試験
%     T1 先読み（同じ励振）：t ∈ (t_J, 3 t_J] を S 上と全 N 点で予測
%     T2 新しい励振（Gauss 山）：f0 を既知として t ∈ (0, 3 t_J] を全 N 点で予測
%   誤差（原稿 5.3 節）：F, Fhat を全 N 点・試験時刻の f(t) を列に並べた行列，f_eq = <f0>_pi として
%     信号誤差 eps_f = ||Fhat - F||_F / ||F - f_eq 1^T||_F（relerr），
%     水量誤差 eps_p = ||Pi(Fhat - F)||_1 / ||Pi(F - f_eq 1^T)||_1（masserr：保存量なので置き違えた総量）．
%   原稿との対応：図 4(b) は T2（新励振，全 N 点）の eps_f, eps_p，図 3(c) は同じ設定の時刻ごとの eps_f(t)，
%   本文の数値（10^-8，0.08%，1.1%，3 分の 2）は本スクリプトの出力．手法名の対応：
%     field+kappa_b = 提案（kappa_rr と kappa_b），field+kappa = unif.，field kappa=1 = 公称，
%     dist.+kappa = dist.，field modes K=10 = modes（公称モード固定の DMD）．
%
%   参考: main_mobility_estimation

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'mobility_estimation.mat'));
pts = S.pts; uval = S.uval; lab = S.lab; T = S.T; k = S.numNeighbors; B = S.numParam; K = S.P;   % B = パラメータ数，K = 領域数 = 低次モード数
mi = S.mi; mj = S.mj; ifacePairs = S.ifacePairs; useTrend = S.useTrend; nPos = B - 2*useTrend;
gftModel = @(theta) fcn_fieldgft(pts,uval,T,k,[],fcn_mobilityedges_model(theta,lab,mi,mj,ifacePairs,pts));
unpack = @(z) [exp(min(max(z(1:nPos),-20),20)); z(nPos+1:end)];
numNodes = size(pts,1); numTime = S.numTime; kappaTrue = S.kappaTrue; kappaInit = S.kappaInit;
dt = str2double(getenv('FIELDGSP_DT')); if isnan(dt), dt = S.dtList(end); end
noiseRel = str2double(getenv('FIELDGSP_NOISE')); if isnan(noiseRel), noiseRel = 0; end   % 観測雑音（変動幅に対する相対標準偏差）
priorMu = str2double(getenv('FIELDGSP_PRIOR')); if isnan(priorMu), priorMu = 0; end      % 弱い事前分布：sqrt(mu)*(log kappa_b - mean(log kappa)) を残差に足す（同定できない kappa_b を他の平均に留める）
maxFeval = str2double(getenv('FIELDGSP_MAXFEVAL')); if isnan(maxFeval), maxFeval = 5000; end   % lsqnonlin の評価回数の上限（既定 5000 は投稿版と同じ．2026-09-30 追加：信号処理シンポジウム用の再比較）
tTrain = dt*(1:numTime); tTest = dt*(numTime+1:3*numTime); tNew = dt*(1:3*numTime);
setName = string({S.sets.name}); useSets = string(arrayfun(@(nm) nm,setName));
gTrue = fcn_fieldgft(pts,uval,T,k,[],S.MedgeTrue); gNom = fcn_fieldgft(pts,uval,T,k,[]);   % 真の辺移動度で生成
piN = gTrue.gibbsPi(:);
f0Train = S.f0{1}; f0New = S.f0{2};
Ftrain = fcn_traj(gTrue,f0Train,tTrain,1:numNodes); Ftest = fcn_traj(gTrue,f0Train,tTest,1:numNodes);
Fnew = fcn_traj(gTrue,f0New,tNew,1:numNodes);
opts = optimoptions('lsqnonlin','Display','off','FunctionTolerance',1e-14,'StepTolerance',1e-12, ...
    'OptimalityTolerance',1e-12,'MaxFunctionEvaluations',maxFeval,'FiniteDifferenceType','central');
if maxFeval ~= 5000, opts.MaxIterations = max(400,ceil(maxFeval/10)); end   % 上限を上げるときは反復回数の上限（既定 400）も上げる
relerr = @(Fh,F,f0) norm(Fh-F,'fro')/norm(F-sum(piN.*f0),'fro');   % 信号 f：平衡値を除いた変動に対する相対誤差
% 水量 p = Pi f：誤配置された水の割合（L1）．オラクル（真の移動度）の p(t) に対する相対誤差
masserr = @(Fh,F,f0) sum(abs(piN.*(Fh-F)),'all')/sum(abs(piN.*(F-sum(piN.*f0))),'all');
Klist = [K 2*K 16];
methods = [{'field+kappa_b','field+kappa','field kappa=1','dist.+kappa'}, ...
    arrayfun(@(K) sprintf('field modes K=%d',K),Klist,'UniformOutput',false), ...
    arrayfun(@(K) sprintf('dist. modes K=%d',K),Klist,'UniformOutput',false), {'DMD on S'}];
numMethod = numel(methods); iDMD = numMethod;
E = nan(numel(useSets),numMethod,5); Qall = cell(1,numel(useSets)); Pall = Qall;   % 試験 1: T1 on S, 2: T1 all nodes, 3: T2 all nodes（以上は信号 f），4: T1 all 水量 p，5: T2 all 水量 p
% 距離重みグラフ（場を使わない）：kernelW は k_mn（mobility = 1，U = 0 で呼ぶと e^{-U/T} = 1）
[~,kernelW] = fcn_langevingenerator(pts,zeros(numNodes,1),T,k);
Ld = diag(sum(kernelW,2)) - full(kernelW);
[Vd,ld] = eig((Ld+Ld.')/2,'vector'); [ld,od] = sort(ld,'ascend'); Vd = Vd(:,od); ld = max(ld,0);
kappaHat = cell(numel(useSets),1);
fprintf('=== 予測誤差（dt = %.3g，J = %d，学習 t ≤ %.3g，先読み t ≤ %.3g，雑音 %.3g，事前分布 mu = %g）===\n',dt,numTime,tTrain(end),tTest(end),noiseRel,priorMu);
fprintf('%-12s %-18s %9s %9s %9s %9s %9s   kappa_hat\n','S','method','T1 on S','T1 all','T2 all','T1 water','T2 water');
for is = 1:numel(useSets)
    idxS = S.sets(setName==useSets(is)).idx; M = numel(idxS);
    Y = Ftrain(idxS,:);
    rng(11); Y = Y + noiseRel*std(Y(:))*randn(size(Y));              % 学習データの雑音（既定 0）
    % (1) 流域ごとの kappa_b
    resid = @(z) [Y(:) - reshape(fcn_traj(gftModel(unpack(z)),f0Train,tTrain,idxS),[],1); ...
                  sqrt(priorMu)*norm(Y(:))*(z(1:nPos)-mean(z(1:nPos)))];
    z1 = fcn_fitmobility(resid,nPos,B,kappaInit,opts);
    kB = unpack(z1); kappaHat{is} = kB;
    g1 = gftModel(kB);
    % (2) 単一 kappa
    resid1 = @(lk) Y(:) - reshape(fcn_traj(fcn_fieldgft(pts,uval,T,k,[],exp(lk)*ones(numNodes,1)),f0Train,tTrain,idxS),[],1);
    lks = fcn_lsqcheck(resid1,log(kappaInit),opts,useSets(is)+" 一様 kappa"); g2 = fcn_fieldgft(pts,uval,T,k,[],exp(lks)*ones(numNodes,1));
    % (4)(5) モード固定・減衰率学習（K = 4, 8, 16）：場の公称基底（L^2(pi) 内積）と距離グラフ基底（Euclid 内積）
    P = cell(1,numMethod); Q = cell(1,numMethod);
    P{1} = fcn_traj(g1,f0Train,tTest,1:numNodes); P{2} = fcn_traj(g2,f0Train,tTest,1:numNodes);
    P{3} = fcn_traj(gNom,f0Train,tTest,1:numNodes);
    Q{1} = fcn_traj(g1,f0New,tNew,1:numNodes); Q{2} = fcn_traj(g2,f0New,tNew,1:numNodes); Q{3} = fcn_traj(gNom,f0New,tNew,1:numNodes);
    % (3b) 距離重みグラフ＋一様 kappa（U を使わない）：f(t) = V_d e^{-kappa Lambda_d t} V_d^T f0，kappa を学習
    trajD = @(kap,f0,tL,idx) Vd(idx,:)*(exp(-kap*ld(:)*tL).*(Vd.'*f0));
    residD = @(lk) Y(:) - reshape(trajD(exp(lk),f0Train,tTrain,idxS),[],1);
    lkd = fcn_lsqcheck(residD,0,opts,useSets(is)+" 距離グラフ kappa"); kd = exp(lkd);
    P{4} = trajD(kd,f0Train,tTest,1:numNodes); Q{4} = trajD(kd,f0New,tNew,1:numNodes);
    for iK = 1:numel(Klist)
        Kf = Klist(iK);
        [P{4+iK},Q{4+iK}] = fcn_ratefit(gNom.basis(:,1:Kf),gNom.eigVal(1:Kf),piN,idxS,Y,tTrain,tTest,tNew,f0New,opts);
        [P{4+numel(Klist)+iK},Q{4+numel(Klist)+iK}] = fcn_ratefit(Vd(:,1:Kf),ld(1:Kf),ones(numNodes,1),idxS,Y,tTrain,tTest,tNew,f0New,opts);
    end
    % (6) DMD on S
    Ay = Y(:,2:end)*pinv(Y(:,1:end-1));
    Yf = zeros(M,numel(tTest)); y = Y(:,end); for j = 1:numel(tTest), y = Ay*y; Yf(:,j) = y; end
    y = f0New(idxS); Yn = zeros(M,numel(tNew)); for j = 1:numel(tNew), y = Ay*y; Yn(:,j) = y; end
    for im = 1:iDMD-1
        E(is,im,1) = relerr(P{im}(idxS,:),Ftest(idxS,:),f0Train); E(is,im,2) = relerr(P{im},Ftest,f0Train);
        E(is,im,3) = relerr(Q{im},Fnew,f0New);
        E(is,im,4) = masserr(P{im},Ftest,f0Train); E(is,im,5) = masserr(Q{im},Fnew,f0New);
    end
    E(is,iDMD,1) = relerr(Yf,Ftest(idxS,:),f0Train);
    E(is,iDMD,3) = relerr(Yn,Fnew(idxS,:),f0New);    % DMD on S は S 上のみ（他と対象が異なる）
    Qall{is} = Q; Pall{is} = P;                                        % 図用に全点の予測を保存（全集合）
    if startsWith(useSets(is),"field"), Qfield = Q; Pfield = P; end
    for im = 1:numMethod
        if im == 1, ks = mat2str(round(kB.',3)); elseif im == 2, ks = sprintf('%.3f',exp(lks)); elseif im == 4, ks = sprintf('%.3g',kd); else, ks = ''; end
        fprintf('%-12s %-18s %9.3g %9.3g %9.3g %9.3g %9.3g   %s\n',useSets(is),methods{im},E(is,im,1),E(is,im,2),E(is,im,3),E(is,im,4),E(is,im,5),ks);
    end
end
tag = sprintf('dt%g_noise%g',dt,noiseRel); if priorMu > 0, tag = sprintf('%s_prior%g',tag,priorMu); end
if maxFeval ~= 5000, tag = sprintf('%s_feval%d',tag,maxFeval); end   % 既定以外は別名で保存（投稿版の結果を上書きしない）
save(fullfile(resultDir,['mobility_prediction_' tag '.mat']),'E','methods','useSets','kappaHat','kappaTrue','dt','numTime','noiseRel','Klist','priorMu', ...
    'Qfield','Pfield','Qall','Pall','tNew','tTest','Fnew','Ftest','f0New','f0Train','piN');
fprintf('保存: mobility_prediction_%s.mat（DMD on S の T2 は S 上の誤差）\n',tag);

function [Pf,Qn] = fcn_ratefit(V,lam0,w,idxS,Y,tTrain,tTest,tNew,f0New,opts)
%FCN_RATEFIT モード V（列は内積 <.,.>_w で正規直交）を固定し，減衰率 lambda_1..K-1 を観測 Y から学習する
%   y_j ≈ V(S,:) diag(e^{-lambda t_j}) c0．c0 は変数射影（線形最小二乗）で消去し，log lambda を lsqnonlin で
%   推定する（初期値は基底のもとの固有値；距離グラフでは先に尺度 s を 1 パラメータで合わせる）．
%   出力：Pf = 先読み（学習した c0 を tTest まで進める，全点），Qn = 新励振（c0 = V^T diag(w) f0New，tNew）
K = size(V,2); VS = V(idxS,:); yv = Y(:);
resid = @(lam) yv - reshape(VS*(exp(-lam(:)*tTrain).*(fcn_lsq(VS,lam,tTrain,Y))),[],1);
lam0 = max(lam0(:),0); lam0(1) = 0;
% 尺度合わせ（1 パラメータ，距離グラフ基底に必要．場の基底では s ≈ 1 のはず）
sFit = fcn_lsqcheck(@(ls) resid([0; exp(ls)*lam0(2:end)]),0,opts,sprintf('モード固定 K = %d の尺度',K));
lamInit = [0; exp(sFit)*lam0(2:end)];
logl = fcn_lsqcheck(@(ll) resid([0; exp(ll)]),log(max(lamInit(2:end),1e-6)),opts,sprintf('モード固定 K = %d の減衰率',K));
lam = [0; exp(logl)];
c0 = fcn_lsq(VS,lam,tTrain,Y);
Pf = V*(exp(-lam*tTest).*c0);
Qn = V*(exp(-lam*tNew).*(V.'*(w(:).*f0New)));
end

function c0 = fcn_lsq(VS,lam,tList,Y)
%FCN_LSQ 減衰率 lam を与えて初期係数 c0 を線形最小二乗で解く（変数射影）
K = numel(lam); M = size(VS,1); J = numel(tList);
Phi = zeros(M*J,K);
for j = 1:J, Phi((j-1)*M+(1:M),:) = VS.*exp(-lam(:).'*tList(j)); end
c0 = lsqminnorm(Phi,Y(:));
end

function Y = fcn_traj(g,f0,tList,idxS)
c0 = g.basis.'*(g.gibbsPi(:).*f0);
Y = g.basis(idxS,:)*(exp(-g.eigVal(:)*tList).*c0);
end
