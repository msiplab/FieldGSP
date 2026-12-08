%MAIN_SAMPLING_STUDY 場に基づく標本化設計の検証（ICASSP 用の主実験）
%
%   問い：帯域制限信号を復元できる標本集合を，グラフを作る前に，場だけから
%   決められるか．
%
%   検証項目
%     (1) 場の準安定な集水域の個数が，スペクトルギャップ以下のモード数と一致し，
%         各モードが各集水域に一対一で対応する（帯域幅 K が場から決まる）
%     (2) 場だけから決めた標本集合が，臨界標本数 M=K において，グラフの
%         スペクトルを使う貪欲法と同等の誤差増幅率を与える．無作為配置は
%         過半の試行で一意性集合にならない
%     (3) 同一の原子測度 mu_N が，スペクトル誤差と復元誤差の両方を決める
%
%   結果は results/sampling_study.mat に保存する．
%
%   参考: fcn_fieldbasins, fcn_fieldgft, fcn_samplingset
%
%   原稿（ICASSP 2027, Field GSP）との対応
%     セクション 1  → 4.1 節 (a)(b)，4.3 節：B = 5，障壁 0.08–0.60，T = 0.07
%     セクション 2  → 4.3 節：lambda_1..lambda_4 = 5.3e-5, 2.0e-4, 7.9e-4, 1.9e-3（N = 7200），
%                     ギャップ lambda_5/lambda_4 = 3.85，井戸のモードの rho_k(b) = 0.89–0.94，u_4 は河道の 2 流域に分かれる
%     セクション 3  → 4.4 節 表 1（random の中央値・90% 点・失敗率，spread，field，greedy）
%     セクション 4  → 図 3(c)(d) に載せる実現（雑音 sigma = 0.10）
%     セクション 5  → 3.5 節 式(design) の両項を同一の mu_N で測る：N = 200 で
%                     離散化誤差 0.66（一様 2.95），M = 2K の増幅率 0.227（一様 0.585）（4.4 節）
%   乱数種は rng(7)（点過程），rng(1000+im)（random 規則），rng(23)（雑音），
%   rng(11)/rng(5)/rng(600+it)/rng(700+it)（セクション 5）．変えると表 1 が再現しない．
%   2026-09-17 に N = 7200 で再実行し，上記の数値を原稿に反映した（N = 900 の旧値は git 履歴を参照）．

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
if ~isfolder(resultDir), mkdir(resultDir), end

%% パラメータ
rng(7)
numNodes = 7200;                 % 2026-09-17: 900 では河道（幅 0.06）を解像できず結果が点の実現に依存し，3600 でも 10 実現中 2 で崩れる．7200 で 10/10 が貪欲法の 2.5% 以内（main_realization_check）
temperature = 0.07;
numNeighbors = 10;
chebDegree = 64;
barrierMin = temperature;      % 熱エネルギー以下の障壁は準安定を生まない

%% 1. 場だけから決まる領域（グラフに触れない段階）
chebCoef = fcn_chebcoef2d(@fcn_terrainpotential,chebDegree);
basinInfo = fcn_fieldbasins(chebCoef,temperature,240,barrierMin);
numBand = basinInfo.numBasin;             % 帯域幅 K を場から決める

fprintf('=== 1. 場だけから決まる準安定領域（障壁 >= T = %.2f）===\n',barrierMin);
fprintf('  窪地   位置              深さ      障壁     面積比\n');
for ib = 1:numBand
    fprintf('  %3d  (%+.2f,%+.2f)  %8.3f  %8.3f  %8.3f\n', ...
        ib,basinInfo.minPos(ib,1),basinInfo.minPos(ib,2), ...
        basinInfo.minVal(ib),basinInfo.barrier(ib),basinInfo.areaFrac(ib));
end
fprintf('→ 場から予測される帯域幅 K = %d\n',numBand);

%% 2. 点過程・グラフ・グラフフーリエ基底
pts = 2*rand(numNodes,2)-1;
uval = fcn_chebval2d(chebCoef,pts(:,1),pts(:,2));
gft = fcn_fieldgft(pts,uval,temperature,numNeighbors,12);
basisK = gft.basis(:,1:numBand);
labelPts = fcn_labelpts(basinInfo,pts);

fprintf('\n=== 2. スペクトルが場の予測を裏づける ===\n');
fprintf('lambda_0..lambda_%d = %s\n',numBand+1,mat2str(gft.eigVal(1:numBand+2).',3));
fprintf('スペクトルギャップ lambda_%d/lambda_%d = %.2f\n', ...
    numBand,numBand-1,gft.eigVal(numBand+1)/gft.eigVal(numBand));
fprintf('  モード  ');
fprintf('窪地%-5d',1:numBand); fprintf(' 最大の窪地\n');
modeEnergy = zeros(numBand+2,numBand);
for m = 1:numBand+2
    vec = gft.basis(:,m); vec = vec/norm(vec);
    for ib = 1:numBand
        modeEnergy(m,ib) = sum(vec(labelPts==ib).^2);
    end
    [peakVal,peakIdx] = max(modeEnergy(m,:));
    fprintf('  %5d  ',m-1); fprintf('%8.3f',modeEnergy(m,:));   % 数式の添字は0始まり
    if m == 1
        fprintf('   直流（面積比に一致）\n');
    else
        fprintf('   窪地%d (%.2f)\n',peakIdx,peakVal);
    end
end

%% 3. 標本化規則の比較
sampleList = [5 6 8 10 12 15 20];
numTrialRand = 400;
ruleList = ["random" "spread" "field" "greedy"];
ampErr = zeros(numel(sampleList),numel(ruleList));
sigMin = zeros(numel(sampleList),numel(ruleList));
randStat = zeros(numel(sampleList),3);     % [中央値 90%点 失敗率]
setStore = cell(numel(sampleList),numel(ruleList));

for im = 1:numel(sampleList)
    numSample = sampleList(im);
    for ir = 1:numel(ruleList)
        rule = ruleList(ir);
        switch rule
            case "random"
                rng(1000+im)
                ampTrial = zeros(numTrialRand,1);
                for it = 1:numTrialRand
                    idxS = fcn_samplingset(pts,numSample,rule);
                    [sg,ap] = fcn_setquality(basisK,idxS);
                    ampTrial(it) = ap;
                    if it == 1, setStore{im,ir} = idxS; sigMin(im,ir) = sg; end
                    % 図に載せる「失敗する無作為配置」の例を一つ残す
                    if im == 1 && ap > 10 && ~exist('idxRandFail','var')
                        idxRandFail = idxS; ampRandFail = ap;
                    end
                end
                randStat(im,:) = [median(ampTrial) prctile(ampTrial,90) ...
                    mean(ampTrial > 10)];
                ampErr(im,ir) = median(ampTrial);
            case "field"
                idxS = fcn_samplingset(pts,numSample,rule, ...
                    basinInfo=basinInfo,uval=uval);
            case "greedy"
                idxS = fcn_samplingset(pts,numSample,rule,basis=basisK);
            otherwise
                idxS = fcn_samplingset(pts,numSample,rule);
        end
        if rule ~= "random"
            [sigMin(im,ir),ampErr(im,ir)] = fcn_setquality(basisK,idxS);
            setStore{im,ir} = idxS;
        end
    end
end

fprintf('\n=== 3. 標本化規則の比較（K = %d，誤差増幅率 sqrt(tr(inv(A''A))/K)）===\n',numBand);
fprintf('  M   random(中央値)  random(90%%点) random失敗率  spread    field   greedy\n');
for im = 1:numel(sampleList)
    fprintf('%4d %13.3f %14.1f %11.0f%% %9.3f %8.3f %8.3f\n', ...
        sampleList(im),randStat(im,1),randStat(im,2),100*randStat(im,3), ...
        ampErr(im,2),ampErr(im,3),ampErr(im,4));
end
fprintf('（失敗率は増幅率が 10 を超えた試行の割合．greedy はグラフとその\n');
fprintf('  スペクトルを必要とし，field は場と点の座標のみで決まる）\n');

%% 4. 帯域制限信号の復元
%   f = sum_k c_k u_k（決定論的），観測 y = f(S) + n, n ~ N(0,sigma^2 I)
coefTrue = 1./(1:numBand).';
coefTrue = coefTrue/norm(coefTrue);
sigTrue = basisK*coefTrue;
noiseStd = 0.10;                            % 観測雑音の標準偏差
rng(23)
noiseAll = noiseStd*randn(numNodes,1);

% 期待誤差は解析的に求まる：E||chat-c||^2 = sigma^2 tr(inv(A'A))
%   ||f||_{L^2(pi)} = ||c|| = 1 と正規化してあるので相対誤差に等しい
errRel = noiseStd*sqrt(numBand)*ampErr;

% 図に載せる実現（field 規則，M = K）
idxDemo = setStore{1,ruleList=="field"};
coefDemo = basisK(idxDemo,:)\(sigTrue(idxDemo)+noiseAll(idxDemo));
sigDemo = basisK*coefDemo;
errDemo = norm(coefDemo-coefTrue);

fprintf('\n=== 4. 帯域制限信号の相対復元誤差（L^2(pi)，雑音 sigma=%.2f）===\n',noiseStd);
fprintf('  M   ');
fprintf('%10s',ruleList); fprintf('\n');
for im = 1:numel(sampleList)
    fprintf('%4d  ',sampleList(im)); fprintf('%10.4f',errRel(im,:)); fprintf('\n');
end
fprintf('M=K=%d の実現（field 規則，雑音1回）: 相対誤差 %.4f\n',numBand,errDemo);

%% 5. 一つの配置決定が二つの誤差を同時に決めること（式(design)）
%   mu_N を置くこと自体が離散化であり，同時に観測点集合でもある．
%   そこで「センサをどこに置くか」を規則で変え，同じ mu_N に対して
%     (a) スペクトル誤差 |log(lambda_k(mu_N)/lambda_k(mu))|（1<=k<K．lambda_0=0 は除く）
%     (b) 復元の誤差増幅率
%   を同時に測る．参照 lambda_k(mu) は N=7200 の実現で近似する．
nodeList = [200 400 800 1600];
numRef = 7200;
numTrialPlace = 20;
rng(11)
ptsRef = 2*rand(numRef,2)-1;
uvalRef = fcn_chebval2d(chebCoef,ptsRef(:,1),ptsRef(:,2));
gftRef = fcn_fieldgft(ptsRef,uvalRef,temperature,numNeighbors,numBand+1);
lamRef = gftRef.eigValScaled(2:numBand);

rng(5)
poolPts = 2*rand(6000,2)-1;
poolU = fcn_chebval2d(chebCoef,poolPts(:,1),poolPts(:,2));

specField = zeros(numel(nodeList),1); ampFieldN = zeros(numel(nodeList),1);
specRand  = zeros(numel(nodeList),2); ampRandN  = zeros(numel(nodeList),1);
for in = 1:numel(nodeList)
    numPlace = nodeList(in);

    % 場の規則で置いた配置（グラフを作る前に決まる）：種 + 最遠点で領域を覆う
    idxPlace = fcn_samplingset(poolPts,numPlace,"fieldcover", ...
        basinInfo=basinInfo,uval=poolU);
    ptsF = poolPts(idxPlace,:); uvalF = poolU(idxPlace);
    gftF = fcn_fieldgft(ptsF,uvalF,temperature,numNeighbors,numBand+1);
    specField(in) = max(abs(log(gftF.eigValScaled(2:numBand)./lamRef)));
    idxObs = fcn_samplingset(ptsF,2*numBand,"field", ...
        basinInfo=basinInfo,uval=uvalF);
    [~,ampFieldN(in)] = fcn_setquality(gftF.basis(:,1:numBand),idxObs);

    % 無作為に置いた配置
    specTrial = zeros(numTrialPlace,1); ampTrial = zeros(numTrialPlace,1);
    for it = 1:numTrialPlace
        rng(600+it)
        ptsR = 2*rand(numPlace,2)-1;
        uvalR = fcn_chebval2d(chebCoef,ptsR(:,1),ptsR(:,2));
        gftR = fcn_fieldgft(ptsR,uvalR,temperature,numNeighbors,numBand+1);
        specTrial(it) = max(abs(log(gftR.eigValScaled(2:numBand)./lamRef)));
        rng(700+it)
        [~,ampTrial(it)] = fcn_setquality(gftR.basis(:,1:numBand), ...
            fcn_samplingset(ptsR,2*numBand,"random"));
    end
    specRand(in,:) = [median(specTrial) prctile(specTrial,90)];
    ampRandN(in) = median(ampTrial);
end

fprintf('\n=== 5. 一つの配置が二つの誤差を決める（観測数 M = 2K = %d）===\n',2*numBand);
fprintf('    N |  スペクトル誤差 field  random(中央値/90%%点) |  増幅率 field  random\n');
for in = 1:numel(nodeList)
    fprintf('%5d | %16.2f %11.2f /%6.2f | %11.3f %7.3f\n', ...
        nodeList(in),specField(in),specRand(in,1),specRand(in,2), ...
        ampFieldN(in),ampRandN(in));
end
fprintf('（スペクトル誤差は max_k |log(lambda_k(mu_N)/lambda_k(mu))|，1<=k<=%d）\n',numBand-1);

%% 6. 保存
save(fullfile(resultDir,'sampling_study.mat'), ...
    'pts','uval','chebCoef','basinInfo','gft','basisK','numBand', ...
    'temperature','numNeighbors','labelPts', ...
    'sampleList','ruleList','ampErr','sigMin','randStat','setStore', ...
    'errRel','coefTrue','sigTrue','noiseStd','noiseAll','modeEnergy', ...
    'idxDemo','sigDemo','errDemo','idxRandFail','ampRandFail', ...
    'nodeList','specField','specRand','ampFieldN','ampRandN')
fprintf('\n保存: %s\n',fullfile(resultDir,'sampling_study.mat'));

% -------------------------------------------------------------------------
function [sigMinVal,ampVal] = fcn_setquality(basisK,idxS)
%FCN_SETQUALITY 標本集合の一意性余裕 sigma_min と誤差増幅率
matA = basisK(idxS,:);
numBand = size(basisK,2);
sv = svd(matA);
if numel(sv) < numBand || min(sv) < 1e-12
    sigMinVal = 0;
    ampVal = inf;
else
    sigMinVal = min(sv);
    ampVal = sqrt(sum(1./sv.^2)/numBand);
end
end

% -------------------------------------------------------------------------
function labelPts = fcn_labelpts(basinInfo,pts)
%FCN_LABELPTS 各点が属する集水域の番号
axisVec = basinInfo.gridX(1,:);
numGrid = numel(axisVec);
ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
labelPts = basinInfo.label(sub2ind([numGrid numGrid],iy,ix));
end
