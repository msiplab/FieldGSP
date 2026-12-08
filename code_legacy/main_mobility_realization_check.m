%MAIN_MOBILITY_REALIZATION_CHECK 点の実現を変えて移動度推定の再現性を確かめる
%
%   main_mobility_estimation と同じ場・温度・真の移動度で，N 点の一様乱数配置を
%   種 1..numSeed で変え，観測集合（場の規則・貪欲法・無作為，M = K）ごとに
%   kappa の推定誤差と感度行列の最小特異値を記録する（一様励振，J = 72；dt と雑音は環境変数
%   FIELDGSP_DT, FIELDGSP_NOISE）．結果は補足資料 Part A（docs/supplement.tex）の表に用い，
%   原稿本文には数値を載せていない（2026-09-24 版）．
%
%   参考: main_mobility_estimation

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
chanSlope = 0.3; T = 0.07; numNodes = 100; numNeighbors = 10; chebDegree = 64;
depthDelta = 0.75; leveeMob = 0.2; ifacePairs = [1 0];
numTime = 72; kappaInit = 2; numSeed = 10;
dt = str2double(getenv('FIELDGSP_DT')); if isnan(dt), dt = 0.5; end   % 環境変数で時間刻みを変えられる
noiseRel = str2double(getenv('FIELDGSP_NOISE')); if isnan(noiseRel), noiseRel = 0; end   % 観測雑音（相対標準偏差）

fieldFun = @(x,y) fcn_terrainpotential(x,y,chanSlope);
chebCoef = fcn_chebcoef2d(fieldFun,chebDegree);
basinInfo = fcn_fieldbasins(chebCoef,T,240,T);
[~,rInfo] = fcn_regionlabels(basinInfo,chebCoef,[0 0],depthDelta); K = rInfo.numRegion; useTrend = false; B = K + size(ifacePairs,1) + 2*useTrend;   % K = 領域数，B = パラメータ数
nPos = B - 2*useTrend; unpack = @(z) [exp(min(max(z(1:nPos),-20),20)); z(nPos+1:end)]; pack = @(th) [log(th(1:nPos)); th(nPos+1:end)]; aTrue = [0.3; -0.2];
tList = dt*(1:numTime);
opts = optimoptions('lsqnonlin','Display','off','FunctionTolerance',1e-14,'StepTolerance',1e-12, ...
    'OptimalityTolerance',1e-12,'MaxFunctionEvaluations',5000,'FiniteDifferenceType','central');
ruleList = ["field","greedy","random"];
relErr = nan(numSeed,numel(ruleList)); sigMin = relErr; resNorm = relErr; meetsAll = relErr; relErrB = nan(numSeed,numel(ruleList),B);
errNewF = relErr; errNewP = relErr; errFcF = relErr; errFcP = relErr;   % 予測誤差：新励振／先読み × 信号 f／水量 p
tTest = dt*(numTime+1:3*numTime); tNew = dt*(1:3*numTime);
ycB = -0.64 + 0.12*sin(3.0*(-0.6));
fprintf('seed  rule    meets  new f    new p    fc. f    fc. p    sigma_min  resid     theta_hat\n');
for seed = 1:numSeed
    rng(seed)
    pts = 2*rand(numNodes,2)-1; uval = fcn_chebval2d(chebCoef,pts(:,1),pts(:,2));
    lab = fcn_regionlabels(basinInfo,chebCoef,pts,depthDelta);
    if any(accumarray(lab,1,[K 1])==0), fprintf('seed %d: 点のない領域あり，飛ばす\n',seed); continue, end
    [mi,mj] = fcn_edgelist(pts,uval,T,numNeighbors); MedgeTrue = fcn_mobilityedges_true(pts,mi,mj,leveeMob,lab==1);
    [~,tInfo] = fcn_mobilityedges_true(pts,mi,mj,leveeMob,lab==1); mobTrue = tInfo.mobNode;
    kappaTrue = zeros(B,1); for r = 1:K, kappaTrue(r) = mean(mobTrue(lab==r)); end   % 参考値：領域平均と界面平均
    if useTrend, for r = 2:K, kappaTrue(r) = mean(mobTrue(lab==r) - pts(lab==r,:)*aTrue); end, kappaTrue(nPos+1:end) = aTrue; end
    for q = 1:size(ifacePairs,1)
        a = ifacePairs(q,1); b = ifacePairs(q,2);
        if b == 0, m = xor(lab(mi)==a,lab(mj)==a); else, m = (lab(mi)==a & lab(mj)==b) | (lab(mi)==b & lab(mj)==a); end
        kappaTrue(K+q) = mean(nonzeros(MedgeTrue(sub2ind([numNodes numNodes],mi(m),mj(m)))));
    end
    gftModel = @(theta) fcn_fieldgft(pts,uval,T,numNeighbors,[],fcn_mobilityedges_model(theta,lab,mi,mj,ifacePairs,pts));
    gftNom = fcn_fieldgft(pts,uval,T,numNeighbors,[]); gftTrue = fcn_fieldgft(pts,uval,T,numNeighbors,[],MedgeTrue);
    f0 = rand(numNodes,1);
    f0New = exp(-((pts(:,1)+0.6).^2 + (pts(:,2)-ycB).^2)/(2*0.15^2));      % 試験用の新しい励振（河道上流の Gauss 山）
    piN = gftTrue.gibbsPi(:);
    Fnew = fcn_trajectory(gftTrue,f0New,tNew,1:numNodes); Ftest = fcn_trajectory(gftTrue,f0,tTest,1:numNodes);
    relerr = @(Fh,F,g0) norm(Fh-F,'fro')/norm(F-sum(piN.*g0),'fro');
    masserr = @(Fh,F,g0) sum(abs(piN.*(Fh-F)),'all')/sum(abs(piN.*(F-sum(piN.*g0))),'all');
    for ir = 1:numel(ruleList)
        switch ruleList(ir)
            case "field",  idxS = zeros(K,1); for r = 1:K, cand = find(lab==r); [~,im] = min(uval(cand)); idxS(r) = cand(im); end; idxS = sort(idxS);
            case "greedy", idxS = fcn_samplingset(pts,K,"greedy",basis=gftNom.basis(:,1:K));
            case "random", idxS = fcn_samplingset(pts,K,"random");
        end
        Y = fcn_trajectory(gftTrue,f0,tList,idxS);
        Y = Y + noiseRel*std(Y(:))*randn(size(Y));
        resid = @(z) Y(:) - reshape(fcn_trajectory(gftModel(unpack(z)),f0,tList,idxS),[],1);
        % 2 点から出発し残差の小さい方を採る（雑音なしなら真値で残差 0．残差が残れば局所解）
        [z1,rn1] = fcn_fitmobility(resid,nPos,B,kappaInit,opts);
        kHat = unpack(z1); resNorm(seed,ir) = sqrt(rn1)/norm(Y(:));
        Jm = zeros(numel(Y),B); h = 1e-4; zt = pack(kappaTrue);
        for b = 1:B
            lp = zt; lm = zt; lp(b) = lp(b)+h; lm(b) = lm(b)-h;
            Jm(:,b) = reshape(fcn_trajectory(gftModel(unpack(lp)),f0,tList,idxS) ...
                    - fcn_trajectory(gftModel(unpack(lm)),f0,tList,idxS),[],1)/(2*h);
        end
        relErr(seed,ir) = norm(kHat-kappaTrue)/norm(kappaTrue); relErrB(seed,ir,:) = abs(kHat-kappaTrue)./max(abs(kappaTrue),1e-6);
        sigMin(seed,ir) = min(svd(Jm)); meetsAll(seed,ir) = all(accumarray(lab(idxS),1,[K 1])>0);
        gHat = gftModel(kHat);
        Qn = fcn_trajectory(gHat,f0New,tNew,1:numNodes); Pf = fcn_trajectory(gHat,f0,tTest,1:numNodes);
        errNewF(seed,ir) = relerr(Qn,Fnew,f0New); errNewP(seed,ir) = masserr(Qn,Fnew,f0New);
        errFcF(seed,ir) = relerr(Pf,Ftest,f0); errFcP(seed,ir) = masserr(Pf,Ftest,f0);
        fprintf('%4d  %-6s  %d      %.3f    %.3f    %.3f    %.3f    %.1e    %.1e   %s\n',seed,ruleList(ir),meetsAll(seed,ir), ...
            errNewF(seed,ir),errNewP(seed,ir),errFcF(seed,ir),errFcP(seed,ir),sigMin(seed,ir),resNorm(seed,ir),mat2str(round(kHat.',3)));
    end
end
fprintf('\n=== まとめ（%d 実現，M = K = %d，dt = %.3g，雑音 %.3g）===\n',numSeed,K,dt,noiseRel);
for ir = 1:numel(ruleList)
    fprintf('%-6s: 全領域に交わる %d/%d，新励振 f 誤差 中央値 %.3g 最大 %.3g（< 10%% が %d/%d），水量 p 誤差 中央値 %.3g 最大 %.3g，先読み f 中央値 %.3g，p 中央値 %.3g，sigma_min 最小 %.1e\n', ...
        ruleList(ir),sum(meetsAll(:,ir)==1),numSeed,median(errNewF(:,ir),'omitnan'),max(errNewF(:,ir)),sum(errNewF(:,ir)<0.1),numSeed, ...
        median(errNewP(:,ir),'omitnan'),max(errNewP(:,ir)),median(errFcF(:,ir),'omitnan'),median(errFcP(:,ir),'omitnan'),min(sigMin(:,ir)));
end
save(fullfile(resultDir,sprintf('mobility_realization_check_dt%g_noise%g.mat',dt,noiseRel)),'relErr','relErrB','sigMin','resNorm','meetsAll','ruleList','numSeed','dt','numTime','noiseRel','errNewF','errNewP','errFcF','errFcP');

function Y = fcn_trajectory(g,f0,tList,idxS)
c0 = g.basis.'*(g.gibbsPi(:).*f0);
Y = g.basis(idxS,:)*(exp(-g.eigVal(:)*tList).*c0);
end
function labelPts = fcn_labelat_local(basinInfo,pts)
axisVec = basinInfo.gridX(1,:); numGrid = numel(axisVec);
ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
labelPts = basinInfo.label(sub2ind([numGrid numGrid],iy,ix)); labelPts = labelPts(:);
end
