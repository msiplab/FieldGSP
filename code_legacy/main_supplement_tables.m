%MAIN_SUPPLEMENT_TABLES 著者共有用の補足資料（docs/supplement.tex）に含める LaTeX 表を results/*.mat から生成
%
%   生成物（docs/）
%     tab_realization.tex      main_realization_check の結果（N × 実現）
%     tab_ensemble_N*.tex      main_terrain_ensemble の結果（20 地形，N = 900/3600/7200）
%     tab_timescales.tex       原稿の地形の場だけからの時間スケール（fcn_fieldtimescales）
%     tab_metastable.tex       命題 2 の有限温度での検証（main_metastable_check）
%   その後 docs/supplement.tex を pdflatex でコンパイルする（Makefile 相当は README 参照）．
%
%   参考: main_realization_check, main_terrain_ensemble, fcn_fieldtimescales, main_metastable_check

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results'); docDir = fullfile(thisDir,'..','docs');

%% 実現依存性
R = load(fullfile(resultDir,'realization_check.mat'));
fid = fopen(fullfile(docDir,'tab_realization.tex'),'w','n','UTF-8');
fprintf(fid,'\\begin{tabular}{rr*{10}{r}}\n\\toprule\n$N$ & & \\multicolumn{10}{c}{point-process seed} \\\\\n & & %s \\\\\n\\midrule\n',strjoin(arrayfun(@(s)sprintf('%d',s),R.seedList,'UniformOutput',false),' & '));
for in = 1:numel(R.nodeList)
    r5 = squeeze(R.res(in,:,1)); r4 = squeeze(R.res(in,:,2)); md = squeeze(R.res(in,:,3));
    fprintf(fid,'%d & $\\gamma_{\\rm field}/\\gamma_{\\rm greedy}$, $K=5$ & %s \\\\\n',R.nodeList(in),strjoin(arrayfun(@(v)sprintf('%.2f',v),r5,'UniformOutput',false),' & '));
    fprintf(fid,'   & same, $K=4$ (basins 1,3,4,5) & %s \\\\\n',strjoin(arrayfun(@(v)sprintf('%.2f',v),r4,'UniformOutput',false),' & '));
    fprintf(fid,'   & $\\max_{k\\le 4}\\delta_k$ & %s \\\\\n',strjoin(arrayfun(@(v)sprintf('%.2f',v),md,'UniformOutput',false),' & '));
    if in < numel(R.nodeList), fprintf(fid,'\\midrule\n'); end
end
fprintf(fid,'\\bottomrule\n\\end{tabular}\n'); fclose(fid);

%% 地形アンサンブル（random 族の N = 900/3600/7200 と，N = 7200 の各族）
ensList = {'terrain_ensemble_N900','terrain_ensemble_N3600','terrain_ensemble_N7200', ...
    'terrain_ensemble_confluence_N7200','terrain_ensemble_branch_N7200','terrain_ensemble_few_N7200', ...
    'terrain_ensemble_many_N7200','terrain_ensemble_nochannel_N7200'};
agg = zeros(0,6);   % [naive ok, naive n, K'' ok, K'' valid, gap>=5 ok, gap>=5 n]
for ie = 1:numel(ensList)
    f = fullfile(resultDir,[ensList{ie} '.mat']); if ~isfile(f), continue, end
    E = load(f); rows = E.rows;
    fid = fopen(fullfile(docDir,['tab_' strrep(ensList{ie},'terrain_ensemble','ensemble') '.tex']),'w','n','UTF-8');
    fprintf(fid,'\\begin{tabular}{rcrrrrrrrrrrr}\n\\toprule\n');
    fprintf(fid,'seed & ch. & $B$ & min bar. & $\\lambda_B/\\lambda_{B-1}$ & $\\gamma_{\\rm F}/\\gamma_{\\rm G}$ ($M{=}B$) & $\\max\\delta_k$ & fail$/200$ & $K^{\\prime\\prime}$ & pred.\\ gap & real.\\ gap & $\\gamma_{\\rm F}/\\gamma_{\\rm G}$ ($K^{\\prime\\prime}$) & $\\max\\delta$ ($K^{\\prime\\prime}$) \\\\\n\\midrule\n');
    for i = 1:size(rows,1)
        fprintf(fid,'%d & %d & %d & %.2f & %.2f & %s & %.2f & %s & %d & %.2f & %.2f & %s & %.2f \\\\\n', ...
            rows(i,1),rows(i,10),rows(i,2),rows(i,11),rows(i,3),fmtRatio(rows(i,4)),rows(i,6),num2str(rows(i,9)),rows(i,16),rows(i,17),rows(i,18),fmtRatio(rows(i,19)),rows(i,20));
    end
    ok = isfinite(rows(:,4)); okpp = isfinite(rows(:,19)); g5 = okpp & rows(:,17) >= 5; nT = size(rows,1);
    fprintf(fid,'\\midrule\n\\multicolumn{13}{l}{median $\\gamma_{\\rm F}/\\gamma_{\\rm G}$: %.3f at $M{=}B$ (within 5\\%%: %d/%d); %.3f at $K^{\\prime\\prime}$ (within 5\\%%: %d/%d valid); predicted gap $\\ge 5$: %d terrains, within 5\\%%: %d} \\\\\n', ...
        median(rows(ok,4)),sum(rows(ok,4)<=1.05),nT,median(rows(okpp,19)),sum(rows(okpp,19)<=1.05),sum(okpp),sum(g5),sum(rows(g5,19)<=1.05));
    fprintf(fid,'\\bottomrule\n\\end{tabular}\n'); fclose(fid);
    if E.numNodes == 7200, agg(end+1,:) = [sum(rows(ok,4)<=1.05) nT sum(rows(okpp,19)<=1.05) sum(okpp) sum(rows(g5,19)<=1.05) sum(g5)]; end %#ok<AGROW>
end
if ~isempty(agg)
    t = sum(agg,1);
    fid = fopen(fullfile(docDir,'tab_aggregate.tex'),'w','n','UTF-8');
    fprintf(fid,'\\begin{tabular}{lrrr}\n\\toprule\n & bare basin count $K=B$ & field-counted band $K^{\\prime\\prime}$ & predicted gap $\\ge 5$ \\\\\n\\midrule\n');
    fprintf(fid,'terrains within 5\\%% of greedy & %d / %d & %d / %d & %d / %d \\\\\n',t(1),t(2),t(3),t(4),t(5),t(6));
    fprintf(fid,'\\bottomrule\n\\end{tabular}\n'); fclose(fid);
    fprintf('集計（N = 7200，全族）: 素朴 %d/%d，K'''' %d/%d，予測ギャップ>=5 %d/%d\n',t);
end

%% 原稿の地形の時間スケール
Tt = load(fullfile(resultDir,'fieldtimescales_paper.mat')); ts = Tt.ts;
Kc = load(fullfile(resultDir,'kramers_check.mat'),'kramers');
fid = fopen(fullfile(docDir,'tab_timescales.tex'),'w','n','UTF-8');
fprintf(fid,'\\begin{tabular}{crrrrr}\n\\toprule\nbasin $b$ & $\\lambda_{\\rm rel}(b)$ (Neumann 2nd) & $\\lambda_{\\rm esc}(b)$ (Dirichlet 1st) & $\\lambda_{\\rm esc}(b)$ (capacity) & Kramers $k_b$ & $R_b=\\lambda_{\\rm rel}/\\lambda_{\\rm esc}^{\\rm cap}$ \\\\\n\\midrule\n');
for b = 1:numel(ts.lamRel)
    kb = real(Kc.kramers(b)); if ~(kb > 0), kbs = '--'; else, kbs = sprintf('%.3g',kb); end
    fprintf(fid,'%d & %.3g & %.3g & %.3g & %s & %.1f \\\\\n',b,ts.lamRel(b),ts.lamEscD(b),ts.lamEscC(b),kbs,ts.ratioR(b));
end
fprintf(fid,'\\midrule\n\\multicolumn{6}{l}{deepest basin %d; basins in band %s; predicted $K=%d$; predicted gap $\\min_b\\lambda_{\\rm rel}/\\max_{b\\in{\\rm band}}\\lambda^{\\rm cap}_{\\rm esc} = %.2f$} \\\\\n\\bottomrule\n\\end{tabular}\n', ...
    ts.deepest,mat2str(ts.inBand),ts.K,ts.gapPred); fclose(fid);

%% 命題 2 の有限温度検証
Mc = load(fullfile(resultDir,'metastable_check.mat'));
fid = fopen(fullfile(docDir,'tab_metastable.tex'),'w','n','UTF-8');
fprintf(fid,'\\begin{tabular}{rrrrrrc}\n\\toprule\n$M$ & cover \\& ok & cover \\& fail & miss \\& ok & miss \\& fail & $P({\\rm fail}\\mid{\\rm miss})$ & $\\gamma/\\gamma_{\\rm pred}$ (covering), median [10\\%%, 90\\%%] \\\\\n\\midrule\n');
for im = 1:numel(Mc.sampleList)
    c = Mc.coverStat(im,:); rs = Mc.ratioStat(im,:);
    fprintf(fid,'%d & %d & %d & %d & %d & %.2f & %.2f [%.2f, %.2f] \\\\\n',Mc.sampleList(im),c(1),c(2),c(3),c(4),c(4)/max(c(3)+c(4),1),rs(1),rs(2),rs(3));
end
fprintf(fid,'\\midrule\n\\multicolumn{7}{l}{$\\delta_k$ ($k=0,\\dots,4$): %s; greedy allocation equals brute force for all $M$: %s} \\\\\n\\bottomrule\n\\end{tabular}\n', ...
    mat2str(round(Mc.delta.',3)),mat2str(all(Mc.allocOK))); fclose(fid);
fprintf('LaTeX 表を %s に書き出しました\n',docDir);

function s = fmtRatio(v)
if ~isfinite(v), s = '--'; elseif v >= 100, s = sprintf('%.0f',v); elseif v >= 10, s = sprintf('%.1f',v); else, s = sprintf('%.3f',v); end
end
