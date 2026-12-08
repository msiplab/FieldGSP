%MAIN_MOBILITY_SUPPLEMENT_TABLES 移動度推定（2026-09-24 版原稿）の補足資料用の表を docs/tab_mob_*.tex に書き出す
%
%   読むファイル（results/）：mobility_estimation.mat，mobility_prediction_dt*_noise*.mat，
%   mobility_realization_check_dt*_noise*.mat．出力は docs/supplement.tex が \input する．
%     tab_mob_setup.tex        パラメータ（領域と界面）：Gibbs 質量，点数，真の移動度の平均・範囲
%     tab_mob_sens.tex         感度 max_t |df/dlog theta_c| の領域別中央値（P × (P+Q)）
%     tab_mob_estimate.tex     集合×励振×dt の推定 theta，参考値に対する相対誤差，感度行列の特異値
%     tab_mob_pred_<tag>.tex   予測誤差（全手法，信号 f と水量 p，DMD on S と K = 16 を含む）
%     tab_mob_real_<tag>.tex   10 実現の予測誤差と sigma_min（集合ごと）
%
%   参考: main_mobility_estimation, main_mobility_prediction, main_mobility_realization_check

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results'); docDir = fullfile(thisDir,'..','docs');
fmt = @(x) strrep(sprintf('%.3g',x),'e-0','e-');
tex = @(x) regexprep(fmt(x),'(\d)e([-+]?\d+)','$1\\times10^{$2}');
% 原稿（2026-09-24 版）の領域名・パラメータ名：bed, slp, w2, w3, w4 と河岸 kappa_b
short = @(nm) regexprep(regexprep(regexprep(nm,'^channel bed$','bed'),'^channel slopes$','slp'),'^well (\d+)$','w$1');

%% setup
S = load(fullfile(resultDir,'mobility_estimation.mat'));
P = S.P; numParam = S.numParam; nR = accumarray(S.lab,1,[P 1]);
gT = fcn_fieldgft(S.pts,S.uval,S.T,S.numNeighbors,[],S.MedgeTrue); gN = fcn_fieldgft(S.pts,S.uval,S.T,S.numNeighbors,[]);
piR = accumarray(S.lab,gT.gibbsPi(:),[P 1]); mobT = S.mobTrue;
fid = fopen(fullfile(docDir,'tab_mob_setup.tex'),'w');
fprintf(fid,'\\begin{tabular}{@{}lllrrrrr@{}}\\toprule\n$i$ & region $r$ & parameter & $\\pi(\\mathcal{R}_r)$ & points & true mean & true min & true max\\\\\\midrule\n');
for r = 1:P
    fprintf(fid,'%d & %s (%s) & $\\kappa_{rr}$ & $%s$ & %d & $%.3g$ & $%.3g$ & $%.3g$\\\\\n',r,short(S.paramName{r}),S.paramName{r},tex(piR(r)),nR(r),S.kappaRef(r),min(mobT(S.lab==r)),max(mobT(S.lab==r)));
end
for q = P+1:numParam
    fprintf(fid,'%s & banks (bed vs.\\ others) & $\\kappa_b$ & -- & -- & $%.3g$ & -- & --\\\\\n',char('b'+(q-P-1)),S.kappaRef(q));
end
fprintf(fid,'\\midrule\n\\multicolumn{8}{@{}l}{$\\lambda_1,\\dots,\\lambda_8$ nominal ($\\kappa\\equiv1$): $%s$}\\\\\n',strjoin(arrayfun(@(x) sprintf('%.3g',x),gN.eigVal(2:9).','UniformOutput',false),', '));
fprintf(fid,'\\multicolumn{8}{@{}l}{$\\lambda_1,\\dots,\\lambda_8$ true: $%s$}\\\\\n',strjoin(arrayfun(@(x) sprintf('%.3g',x),gT.eigVal(2:9).','UniformOutput',false),', '));
fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);

%% sensitivity by region
fid = fopen(fullfile(docDir,'tab_mob_sens.tex'),'w');
fprintf(fid,'\\begin{tabular}{@{}l%s@{}}\\toprule\n$\\mathbf{x}\\in$',repmat('r',1,numParam));
for c = 1:numParam
    if c <= P, fprintf(fid,' & %s',short(S.paramName{c})); else, fprintf(fid,' & b ($\\kappa_b$)'); end
end
fprintf(fid,'\\\\\\midrule\n');
for r = 1:P, fprintf(fid,'%s',short(S.paramName{r})); for c = 1:numParam, fprintf(fid,' & $%s$',tex(S.sensByBasin(r,c))); end; fprintf(fid,'\\\\\n'); end
fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);

%% estimates (all sets, excitations, dt)
R = S.results;
fid = fopen(fullfile(docDir,'tab_mob_estimate.tex'),'w');
fprintf(fid,'\\begin{tabular}{@{}llrlrl@{}}\\toprule\nset & excitation & $\\Delta t$ & $\\hat{\\boldsymbol\\kappa}$ & rel.\\ err. & singular values of the Jacobian\\\\\\midrule\n');
for i = 1:numel(R)
    fprintf(fid,'%s & %s & $%g$ & $(%s)$ & $%s$ & $%s$\\\\\n',strrep(R(i).set,'  ',' '),R(i).f0,R(i).dt, ...
        strjoin(arrayfun(@(x) sprintf('%.3g',x),R(i).kappaHat.','UniformOutput',false),', '),tex(R(i).relErr), ...
        strjoin(arrayfun(@(x) tex(x),R(i).sv.','UniformOutput',false),', '));
end
fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);

%% prediction tables
tags = {'dt0.5_noise0','dt0.5_noise0.01','dt0.05_noise0','dt0.05_noise0.01'};
colHead = ' & fc. $f$ on $\mathcal S$ & fc. $f$ & new $f$ & fc. $p$ & new $p$';
for it = 1:numel(tags)
    Pr = load(fullfile(resultDir,['mobility_prediction_' tags{it} '.mat']));
    nS = numel(Pr.useSets);
    fid = fopen(fullfile(docDir,['tab_mob_pred_' strrep(tags{it},'.','p') '.tex']),'w');
    % 観測集合は行ブロックにする（列方向に並べると本文幅を超える）
    fprintf(fid,'\\begin{tabular}{@{}ll%s@{}}\\toprule\nset & method%s\\\\\\midrule\n',repmat('r',1,5),colHead);
    for is = 1:nS
        setName = strrep(Pr.useSets(is),'  ',' ');
        for im = 1:numel(Pr.methods)
            if im == 1, fprintf(fid,'%s',setName); else, fprintf(fid,' '); end
            fprintf(fid,' & %s',strrep(Pr.methods{im},'_','\_'));
            for q = 1:5, v = Pr.E(is,im,q); if isnan(v), fprintf(fid,' & --'); else, fprintf(fid,' & $%s$',tex(v)); end; end
            fprintf(fid,'\\\\\n');
        end
        fprintf(fid,' & $\\hat{\\boldsymbol\\kappa}$ (prop.) & \\multicolumn{5}{l}{$(%s)$}\\\\\n', ...
            strjoin(arrayfun(@(x) sprintf('%.3g',x),Pr.kappaHat{is}.','UniformOutput',false),', '));
        if is < nS, fprintf(fid,'\\midrule\n'); end
    end
    fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);
end

%% realization tables
for it = 1:numel(tags)
    Q = load(fullfile(resultDir,['mobility_realization_check_' tags{it} '.mat']));
    fid = fopen(fullfile(docDir,['tab_mob_real_' strrep(tags{it},'.','p') '.tex']),'w');
    nr = numel(Q.ruleList);
    % 規則は行ブロックにする（列方向に並べると本文幅を超える）
    fprintf(fid,'\\begin{tabular}{@{}lrrrrrr@{}}\\toprule\nrule & seed & meets & new $f$ & new $p$ & fc. $f$ & $\\sigma_{\\min}$\\\\\\midrule\n');
    for ir = 1:nr
        for sd = 1:Q.numSeed
            if sd == 1, fprintf(fid,'%s',Q.ruleList(ir)); else, fprintf(fid,' '); end
            fprintf(fid,' & %d & %d & $%s$ & $%s$ & $%s$ & $%s$\\\\\n',sd,Q.meetsAll(sd,ir), ...
                tex(Q.errNewF(sd,ir)),tex(Q.errNewP(sd,ir)),tex(Q.errFcF(sd,ir)),tex(Q.sigMin(sd,ir)));
        end
        fprintf(fid,' & median & & $%s$ & $%s$ & &\\\\\n',tex(median(Q.errNewF(:,ir),'omitnan')),tex(median(Q.errNewP(:,ir),'omitnan')));
        if ir < nr, fprintf(fid,'\\midrule\n'); end
    end
    fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);
end
fprintf('docs/tab_mob_*.tex を書き出しました\n');
