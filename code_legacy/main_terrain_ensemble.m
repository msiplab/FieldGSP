%MAIN_TERRAIN_ENSEMBLE 場の多様性に対する頑健性：乱数生成した地形のアンサンブルで主結果を再検証
%
%   原稿は一つの地形（fcn_terrainpotential）で検証している．本スクリプトは
%   fcn_randomterrain で生成した地形 numTerrain 個について，同じ手順
%   （Chebyshev 表現 → persistence で流域と K → 点過程 → GFT → 場の規則 vs 貪欲法）を
%   自動で回し，次を集計する（補足資料 docs/supplement_terrains.md に書き出す）．
%     (1) B = K，スペクトルギャップ lambda_K/lambda_{K-1}
%     (2) 誤差増幅率：field / greedy（M = K と M = 2K）
%     (3) 仮定 1 からのずれ delta_k の最大値と，delta_k > 0.3 のモード数
%     (4) 場による予測：時間スケール比 R_b < 10 の流域数（限界流域）
%     (5) 命題 2(i) の十分性：全流域を覆う一様標本（各流域 1 点，200 試行）の失敗数
%
%   参考: fcn_randomterrain, main_sampling_study, main_metastable_check, main_kramers_check

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
docDir = fullfile(thisDir,'..','docs'); if ~isfolder(docDir), mkdir(docDir), end

% 点数 N は環境変数 FIELDGSP_N，地形の族は FIELDGSP_FAMILY，地形数は FIELDGSP_NT で上書きできる
numNodes = 900; envN = getenv('FIELDGSP_N'); if ~isempty(envN), numNodes = str2double(envN); end
family = "random"; envF = getenv('FIELDGSP_FAMILY'); if ~isempty(envF), family = string(envF); end
numTerrain = 20; envT = getenv('FIELDGSP_NT'); if ~isempty(envT), numTerrain = str2double(envT); end
temperature = 0.07; numNeighbors = 10; chebDegree = 64;
gridBasin = 240; gridGen = 120; numTrialCover = 200; Rthresh = 10;
rows = [];
nRow = ceil(numTerrain/5); fig = figure('Color','w','Units','centimeters','Position',[1 1 24 5*nRow],'Visible','off');
tl = tiledlayout(fig,nRow,5,'TileSpacing','compact','Padding','compact');
fprintf('seed  B  gap   gamma_field/greedy(M=K)  (M=2K)  max delta  #delta>0.3  #limiting(R<%d)  cover-fail/%d\n',Rthresh,numTrialCover);
for seed = 1:numTerrain
    [fieldFun,par] = fcn_randomterrain(seed,family);
    chebCoef = fcn_chebcoef2d(fieldFun,chebDegree);
    basinInfo = fcn_fieldbasins(chebCoef,temperature,gridBasin,temperature);
    B = basinInfo.numBasin;
    rng(100+seed)
    pts = 2*rand(numNodes,2)-1;
    uval = fcn_chebval2d(chebCoef,pts(:,1),pts(:,2));
    gft = fcn_fieldgft(pts,uval,temperature,numNeighbors,B+2);
    basisK = gft.basis(:,1:B); piN = gft.gibbsPi(:);
    lab = fcn_labelat_local(basinInfo,pts);
    gap = gft.eigVal(B+1)/max(gft.eigVal(B),realmin);
    gam = @(idx) sqrt(trace(inv(basisK(idx,:)'*basisK(idx,:)))/B);
    % (2) field vs greedy
    r = nan(1,2);
    for j = 1:2
        M = j*B;
        idxF = fcn_samplingset(pts,M,"field",basinInfo=basinInfo,uval=uval);
        idxG = fcn_samplingset(pts,M,"greedy",basis=basisK);
        if numel(unique(lab(idxF))) < B, gF = inf; else, gF = gam(idxF); end
        r(j) = gF/gam(idxG);
    end
    % (3) delta_k
    piB = accumarray(lab,piN,[B 1]); indPC = zeros(numNodes,B); for b = 1:B, indPC(lab==b,b) = 1; end
    delta = zeros(B,1);
    for k = 1:B
        al = (accumarray(lab,piN.*basisK(:,k),[B 1])./max(piB,realmin)).';
        delta(k) = sqrt(sum(piN.*(basisK(:,k)-indPC*al.').^2));
    end
    % (4) R_b（格子 gridGen 上の連続生成作用素を流域に制限）
    % (4)(7) 場だけから時間スケールと帯域を予測（fcn_fieldtimescales：脱出率は容量で見積もる）
    try
        ts = fcn_fieldtimescales(chebCoef,temperature,basinInfo,gridGen);
        Rb = ts.ratioR; lamRel = ts.lamRel; lamEsc = ts.lamEscC;
        deepest = ts.deepest; selB = setdiff(ts.inBand,deepest); Kpp = ts.K; gapPred = ts.gapPred;
    catch ME
        warning('seed %d: 時間スケールの計算に失敗（%s）',seed,ME.message);
        Rb = nan(B,1); lamRel = nan(B,1); lamEsc = nan(B,1); [~,deepest] = min(basinInfo.minVal); selB = []; Kpp = 1; gapPred = NaN;
    end
    rpp = NaN; dKpp = NaN; gapKpp = NaN;
    if Kpp >= 2 && all(isfinite(lamRel))
        basisKpp = gft.basis(:,1:Kpp); gamKpp = @(idx) sqrt(trace(inv(basisKpp(idx,:)'*basisKpp(idx,:)))/Kpp);
        useB = [deepest selB]; idxFpp = zeros(Kpp,1);
        for j = 1:Kpp, cb = find(lab==useB(j)); [~,im] = min(uval(cb)); idxFpp(j) = cb(im); end
        [~,~,piv] = qr(basisKpp.',"vector"); idxGpp = piv(1:Kpp).';
        rpp = gamKpp(idxFpp)/gamKpp(idxGpp);
        dl = zeros(Kpp,1);
        for k = 1:Kpp
            al = (accumarray(lab,piN.*basisKpp(:,k),[B 1])./max(piB,realmin)).';
            dl(k) = sqrt(sum(piN.*(basisKpp(:,k)-indPC*al.').^2));
        end
        dKpp = max(dl); gapKpp = gft.eigVal(Kpp+1)/max(gft.eigVal(Kpp),realmin);
    end
    % (5) 十分性
    rng(500+seed); nfail = 0;
    for t = 1:numTrialCover
        idx = zeros(B,1); ok = true;
        for b = 1:B, cb = find(lab==b); if isempty(cb), ok = false; break, end, idx(b) = cb(randi(numel(cb))); end
        if ~ok, nfail = NaN; break, end
        sv = svd(basisK(idx,:)); g = sqrt(sum(1./sv.^2)/B); nfail = nfail + ~(g <= 10);
    end
    % (6) 時間スケール基準で数え直した帯域 K' = #{b : R_b >= Rthresh}．限界流域は標本化せず，
    %     K' 本の最低次モードで gamma を評価する（場の規則 = 頑健な流域の最深頂点）
    robustB = find(Rb >= Rthresh); Kp = numel(robustB); rp = NaN; dKp = NaN; gapKp = NaN;
    if Kp >= 2
        basisKp = gft.basis(:,1:Kp); gamKp = @(idx) sqrt(trace(inv(basisKp(idx,:)'*basisKp(idx,:)))/Kp);
        idxFp = zeros(Kp,1);
        for j = 1:Kp, cb = find(lab==robustB(j)); [~,im] = min(uval(cb)); idxFp(j) = cb(im); end
        [~,~,piv] = qr(basisKp.',"vector"); idxGp = piv(1:Kp).';
        rp = gamKp(idxFp)/gamKp(idxGp);
        dl = zeros(Kp,1);
        for k = 1:Kp
            al = (accumarray(lab,piN.*basisKp(:,k),[B 1])./max(piB,realmin)).';
            dl(k) = sqrt(sum(piN.*(basisKp(:,k)-indPC*al.').^2));
        end
        dKp = max(dl); gapKp = gft.eigVal(Kp+1)/max(gft.eigVal(Kp),realmin);
    end
    rows(end+1,:) = [seed B gap r max(delta) sum(delta>0.3) sum(Rb<Rthresh) nfail par.hasChannel min(basinInfo.barrier) Kp gapKp rp dKp Kpp gapPred gapKpp rpp dKpp]; %#ok<AGROW>
    fprintf('        K''''=%d 予測ギャップ %6.2f 実現ギャップ %6.2f ratio'''' %7.3f maxdelta'''' %.2f\n',Kpp,gapPred,gapKpp,rpp,dKpp);
    fprintf(' %2d   %d  %5.2f     %5.3f              %5.3f    %5.2f      %d           %d              %-4s | chan %d  minbar %.2f  K''=%d gap'' %5.2f  ratio'' %6.3f  maxdelta'' %.2f\n', ...
        seed,B,gap,r(1),r(2),max(delta),sum(delta>0.3),sum(Rb<Rthresh),num2str(nfail),par.hasChannel,min(basinInfo.barrier),Kp,gapKp,rp,dKp);
    % 図：地形・流域境界・M = K の場の集合
    ax = nexttile(tl);
    [gx,gy] = meshgrid(linspace(-1,1,150)); gu = fcn_chebval2d(chebCoef,gx,gy);
    contourf(ax,gx,gy,gu,16,'LineColor','none'); colormap(ax,parula); hold(ax,'on')
    contour(ax,basinInfo.gridX,basinInfo.gridY,basinInfo.label,0.5:1:(B-0.5),'LineColor','k','LineWidth',0.6)
    idxF = fcn_samplingset(pts,B,"field",basinInfo=basinInfo,uval=uval);
    plot(ax,pts(idxF,1),pts(idxF,2),'o','MarkerSize',5,'MarkerFaceColor',[0.77 0.35 0.07],'MarkerEdgeColor','k')
    axis(ax,'image'); set(ax,'XTick',[],'YTick',[]);
    title(ax,sprintf('seed %d: B=%d, \\gamma_F/\\gamma_G=%.2f, lim=%d',seed,B,r(1),sum(Rb<Rthresh)),'FontSize',8)
end
sfx = sprintf('_N%d',numNodes); if family ~= "random", sfx = sprintf('_%s%s',family,sfx); end
exportgraphics(fig,fullfile(resultDir,['fig_terrain_ensemble' sfx '.png']),'Resolution',150)
save(fullfile(resultDir,['terrain_ensemble' sfx '.mat']),'rows','temperature','numNodes','numNeighbors','Rthresh');

%% 集計と補足資料
ok = isfinite(rows(:,4));
fprintf('\n=== 集計（%d 地形）===\n',numTerrain);
fprintf('  B の分布: %s\n',mat2str(histcounts(rows(:,2),0.5:1:10.5)));
fprintf('  gamma_field/greedy at M=K : 中央値 %.3f, 最大 %.3f, 1.05 以下 %d/%d, 有限 %d/%d\n', ...
    median(rows(ok,4)),max(rows(ok,4)),sum(rows(ok,4)<=1.05),sum(ok),sum(ok),numTerrain);
fprintf('  gamma_field/greedy at M=2K: 中央値 %.3f, 最大 %.3f\n',median(rows(ok,5)),max(rows(ok,5)));
fprintf('  仮定 1 の破れ（delta>0.3 のモード）がある地形: %d/%d，限界流域（R<%d）がある地形: %d/%d，両者が一致: %d\n', ...
    sum(rows(:,7)>0),numTerrain,Rthresh,sum(rows(:,8)>0),numTerrain,sum((rows(:,7)>0)==(rows(:,8)>0)));
fprintf('  覆う一様標本の失敗: 合計 %d / %d\n',nansum(rows(:,9)),numTrialCover*sum(isfinite(rows(:,9))));
okpp = isfinite(rows(:,19));
fprintf('  大域基準で数え直した K'''' : 有効 %d/%d，ratio'''' 中央値 %.3f，最大 %.3f，1.05 以下 %d/%d，max delta'''' 中央値 %.2f\n', ...
    sum(okpp),numTerrain,median(rows(okpp,19)),max(rows(okpp,19)),sum(rows(okpp,19)<=1.05),sum(okpp),median(rows(okpp,20)));
g5 = okpp & rows(:,17) >= 5;
fprintf('  予測ギャップ >= 5 の地形 %d：ratio'''' 中央値 %.3f，最大 %.3f，1.05 以下 %d\n',sum(g5),median(rows(g5,19)),max(rows(g5,19)),sum(rows(g5,19)<=1.05));
okp = isfinite(rows(:,14));
fprintf('  時間スケール基準で数え直した K'' (R_b >= %d): 有効 %d/%d，gamma_field''/greedy'' 中央値 %.3f，最大 %.3f，1.05 以下 %d/%d，max delta'' 中央値 %.2f\n', ...
    Rthresh,sum(okp),numTerrain,median(rows(okp,14)),max(rows(okp,14)),sum(rows(okp,14)<=1.05),sum(okp),median(rows(okp,15)));
fid = fopen(fullfile(docDir,['supplement_terrains' sfx '.md']),'w','n','UTF-8');
fprintf(fid,'# Supplement: robustness over an ensemble of terrains\n\n');
fprintf(fid,'Generated by `code/main_terrain_ensemble.m` (family %s, T = %.2f, N = %d, k = %d, P = %d). ',family,temperature,numNodes,numNeighbors,chebDegree);
fprintf(fid,'Each row is one terrain from `fcn_randomterrain(seed)`: slope, optional meandering channel, 2–5 Gaussian wells.\n\n');
fprintf(fid,'| seed | channel | B=K | min barrier | λ_K/λ_{K−1} | γ_field/γ_greedy (M=K) | (M=2K) | max δ_k | #δ_k>0.3 | #limiting (R_b<%d) | covering failures /%d | K'' (R_b≥%d) | γ ratio at K'' | K'''' (global) | predicted gap | realized gap at K'''' | γ ratio at K'''' | max δ at K'''' |\n',Rthresh,numTrialCover,Rthresh);
fprintf(fid,'|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n');
for i = 1:size(rows,1)
    fprintf(fid,'| %d | %d | %d | %.2f | %.2f | %.3f | %.3f | %.2f | %d | %d | %s | %d | %.3f | %d | %.2f | %.2f | %.3f | %.2f |\n',rows(i,1),rows(i,10),rows(i,2),rows(i,11),rows(i,3),rows(i,4),rows(i,5),rows(i,6),rows(i,7),rows(i,8),num2str(rows(i,9)),rows(i,12),rows(i,14),rows(i,16),rows(i,17),rows(i,18),rows(i,19),rows(i,20));
end
fprintf(fid,'\nSummary: median γ_field/γ_greedy at M=K %.3f (max %.3f); terrains with a mode violating Assumption 1 (δ_k>0.3): %d/%d; terrains with a limiting basin (R_b<%d): %d/%d; agreement of the two indicators: %d/%d; failures among covering uniform samples: %d/%d.\n\n', ...
    median(rows(ok,4)),max(rows(ok,4)),sum(rows(:,7)>0),numTerrain,Rthresh,sum(rows(:,8)>0),numTerrain,sum((rows(:,7)>0)==(rows(:,8)>0)),numTerrain,nansum(rows(:,9)),numTrialCover*sum(isfinite(rows(:,9))));
fprintf(fid,'![terrain ensemble](../results/fig_terrain_ensemble%s.png)\n',sfx);
fclose(fid);
fprintf('保存: terrain_ensemble%s.mat, fig_terrain_ensemble%s.png, docs/supplement_terrains%s.md\n',sfx,sfx,sfx);

% -------------------------------------------------------------------------
function labelPts = fcn_labelat_local(basinInfo,pts)
axisVec = basinInfo.gridX(1,:); numGrid = numel(axisVec);
ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
labelPts = basinInfo.label(sub2ind([numGrid numGrid],iy,ix)); labelPts = labelPts(:);
end
