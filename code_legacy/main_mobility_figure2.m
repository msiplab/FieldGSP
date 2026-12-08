%MAIN_MOBILITY_FIGURE2 移動度推定の第 2 図（原稿 図 4）：感度と予測誤差を図で示す
%
%   (a) 感度の熱地図（原稿 5.2 節）：行 = 観測点 x の領域（bed, slp, w2, w3, w4），列 = パラメータ kappa_i
%       （領域名は kappa_rr，b は堤防 kappa_b），色 = log10 max_t |kappa_i d f(t)(x)/d kappa_i|（真の kappa で
%       評価，一様励振）．深い点から高い領域が見えないこと（命題 2 の Gibbs 比の因子 e^{-Delta U/T}）が
%       白い三角形として読める．
%   (b) 予測誤差のドット図（原稿 5.3 節）：オラクルに対する新励振の誤差（全 N 点）．行 = 手法，
%       ○ = eps_f（信号），● = eps_p（水量），色 = 観測集合（濃い青 = 貪欲法，淡い橙 = 無作為）．対数軸．
%
%   文字は 9 pt 以上（ICASSP Paper Kit）．LaTeX 側は原寸で貼る．
%
%   環境変数 FIELDGSP_FIG4_NOISE（既定 0）：(b) に使う予測の観測雑音．既定では投稿版と同じ
%   雑音なしの図を fig_mobility_errors.{pdf,png} に出す．0.01 を与えると雑音 1% の予測
%   （mobility_prediction_dt*_noise0.01.mat）で描き，fig_mobility_errors_noise0.01.{pdf,png} に出す．
%   最終原稿はこちらを使う：雑音なしの無作為な観測集合は同定が弱く（ヤコビ行列の最小特異値 3e-5），
%   推定の到達点が計算機によって変わる（Linux では局所解，Windows では真値）．雑音 1% ではどちらでも
%   ε_f = 0.38，ε_p = 1.9e-4 で一致する（2026-09-30 確認）．
%
%   環境変数 FIELDGSP_FIG4_SENSDT（既定なし）：(a) の感度を求める記録の dt．既定では従来どおり
%   dtList(end) = 0.5（t ≤ 36）の感度 S.sensByBasin を描く．0.05 を与えると表 1 の推定・予測と同じ
%   記録（t ≤ 3.6）の感度 S.sensByBasinDt で描き，出力名に _sens0.05 を付ける（2026-09-30 追加．
%   最終原稿は FIELDGSP_FIG4_NOISE=0.01 FIELDGSP_FIG4_SENSDT=0.05）．
%
%   環境変数 FIELDGSP_FIG4_LINES（既定 0）：1 で (b) の同じマーカー（観測集合 × 誤差の種類）を手法の行をまたいで
%   薄い線でつなぐ（白抜き eps_f は点線，塗り eps_p は実線．比較の系列を読みやすくする．2026-11-03 追加，
%   信号処理シンポジウム用）．出力名に _lines を付ける．
%
%   環境変数 FIELDGSP_FIG_PRINT（既定 0）：1 で印刷向けの描き方にする（2026-11-06 追加，信号処理シンポジウム用．
%   出力名に _print を付ける）：(a) の熱地図を imagesc（ラスタ画像．軸の枠からはみ出し，セルの境界が目盛とずれる）
%   ではなく 1 セル 1 矩形のパッチで描き，カラーバーも矩形の帯で描く．縦軸ラベルを「point x_n in」にして
%   目盛ラベルと重ならない位置に置く（(a) を 0.2 cm 右へ）．
%
%   参考: main_mobility_estimation, main_mobility_prediction, main_mobility_figure

clear
close all
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'mobility_estimation.mat'));
dt = S.dtList(1);
noiseFig = str2double(getenv('FIELDGSP_FIG4_NOISE')); if isnan(noiseFig), noiseFig = 0; end
Pr = load(fullfile(resultDir,sprintf('mobility_prediction_dt%g_noise%g.mat',dt,noiseFig)));
if noiseFig == 0, sfx = ''; else, sfx = sprintf('_noise%g',noiseFig); end
sensDt = str2double(getenv('FIELDGSP_FIG4_SENSDT'));   % (a) の感度の記録の dt（既定：従来どおり dtList(end) = 0.5）
if isnan(sensDt)
    sensBasin = S.sensByBasin;
else
    idt = find(abs(S.dtList - sensDt) < 1e-12,1);
    assert(~isempty(idt) && isfield(S,'sensByBasinDt'), ...
        'FIELDGSP_FIG4_SENSDT = %g の感度がない（main_mobility_estimation を再実行する）',sensDt);
    sensBasin = S.sensByBasinDt(:,:,idt); sfx = sprintf('%s_sens%g',sfx,sensDt);
end
linesFig = str2double(getenv('FIELDGSP_FIG4_LINES')); if isnan(linesFig), linesFig = 0; end
if linesFig, sfx = [sfx '_lines']; end
printFig = str2double(getenv('FIELDGSP_FIG_PRINT')); if isnan(printFig), printFig = 0; end
if printFig, sfx = [sfx '_print']; end
P = S.P; numParam = S.numParam;

msipBlue = [0.180 0.459 0.714]; msipOrange = [0.773 0.353 0.067];
fontPt = 9;
fig = figure('Color','w','Units','centimeters','Position',[2 2 8.45 3.9]);
yB = 1.45; hA = 2.2;   % 下側は回転した目盛ラベルと小見出しの分を確保
ax1 = axes(fig,'Units','centimeters','Position',[1.15 yB 2.05 hA]);
ax2 = axes(fig,'Units','centimeters','Position',[5.2 yB 3.0 hA]);
if linesFig, set(ax2,'Position',[5.1 yB 3.0 hA]); end   % R2026b では小見出しの右端が段幅 (242 pt) を 1 pt 超えるので 0.1 cm 左へ（_lines のみ）
xA = 1.15; if printFig, xA = 1.35; set(ax1,'Position',[xA yB 2.05 hA]); end   % 縦軸ラベルが目盛ラベルに重ならないよう右へ
% 小見出しは図の下に置く（軸の目盛数値の下）
pan = @(ax,str) text(ax,0.5,-0.36,str,'Units','normalized','HorizontalAlignment','center', ...
    'VerticalAlignment','top','Interpreter','latex');

%% (a) 感度の熱地図
Sens = max(sensBasin,1e-8);                      % 0（到達しない）は下限に丸める
cmapSens = interp1(linspace(0,1,4),[1 1 1; 0.78 0.86 0.93; 0.30 0.52 0.74; 0.06 0.17 0.36],linspace(0,1,256));
if printFig   % 1 セル 1 矩形（ベクター）．imagesc と同じ向き（行 1 が上）
    cOf = @(v) cmapSens(min(max(round((v+8)/7*255)+1,1),256),:);
    hold(ax1,'on')
    for i = 1:P, for j = 1:numParam
        patch(ax1,j+[-0.5 0.5 0.5 -0.5],i+[-0.5 -0.5 0.5 0.5],cOf(log10(Sens(i,j))),'EdgeColor','none')
    end, end
    hold(ax1,'off')
    set(ax1,'YDir','reverse','XLim',[0.5 numParam+0.5],'YLim',[0.5 P+0.5],'Box','on','Layer','top')
else
    imagesc(ax1,log10(Sens)); axis(ax1,'tight')
end
colormap(ax1,cmapSens); clim(ax1,[-8 -1])
set(ax1,'XTick',1:numParam,'XTickLabel',{'bed','slp','w2','w3','w4','b'},'XTickLabelRotation',90, ...
        'YTick',1:P,'YTickLabel',{'bed','slp','w2','w3','w4'},'TickLength',[0 0],'FontSize',fontPt)
if printFig
    ylabel(ax1,'point $\mathbf{x}_n$ in','Interpreter','latex')
    % カラーバーも矩形の帯で描く（colorbar はラスタ画像として出力される）
    cb = axes(fig,'Units','centimeters','Position',[xA+2.05+0.06 yB 0.15 hA]);
    hold(cb,'on'); nb = 64; ed = linspace(-8,-1,nb+1);
    for q = 1:nb   % 縁を面と同じ色で描き，帯の継ぎ目の細線を出さない
        cq = cmapSens(round((q-0.5)/nb*255)+1,:);
        patch(cb,[0 1 1 0],[ed(q) ed(q) ed(q+1) ed(q+1)],cq,'EdgeColor',cq,'LineWidth',0.3)
    end
    hold(cb,'off')
    set(cb,'XLim',[0 1],'YLim',[-8 -1],'XTick',[],'YTick',[-8 -4 -1],'YAxisLocation','right','Box','on','Layer','top', ...
        'TickLength',[0 0],'TickLabelInterpreter','latex','YTickLabel',{'$10^{-8}$','$10^{-4}$','$10^{-1}$'},'FontSize',fontPt)
else
    ylabel(ax1,'point $\mathbf{x}$ in','Interpreter','latex')
    cb = colorbar(ax1,'Units','centimeters','Position',[1.15+2.05+0.06 yB 0.15 hA]);
    cb.Ticks = [-8 -4 -1]; cb.TickLabels = {'10^{-8}','10^{-4}','10^{-1}'}; cb.FontSize = fontPt;
    if linesFig   % R2026b の PDF 出力では tex の上付きが崩れる（指数が別の位置に出る）ので latex で描く（_lines のみ）
        cb.TickLabelInterpreter = 'latex'; cb.TickLabels = {'$10^{-8}$','$10^{-4}$','$10^{-1}$'};
    end
end
pan(ax1,'(a) sensitivity to $\kappa_i$')   % 横軸：$\kappa_{rr}$ の領域名，b は堤防 $\kappa_b$

%% (b) 予測誤差のドット図（新励振，全 N 点）
mName = string(Pr.methods);
rows = ["field+kappa_b","field+kappa","field kappa=1","dist.+kappa",sprintf("field modes K=%d",2*P)];
rowLab = {'prop.','unif.\ $\kappa$','$\kappa\equiv1$','dist.','modes'};
if linesFig, rowLab{1} = '\textbf{prop.}'; end   % 提案法の行を太字に（_lines のみ，2026-11-03）
setsShow = ["greedy","random"]; setMk = {'o','s'};
% 貪欲な観測集合（提案の主結果）は濃く，無作為な対照は薄く：形と濃さの両方で区別し，
% 対照が主結果より目立たないようにする（対照の誤差が大きいのは命題 2 のとおり）．
setCol = [0.08 0.28 0.58; 0.90 0.60 0.30];   % 濃い青＝貪欲（主結果），淡い橙＝対照（明度 0.26 / 0.64）
if noiseFig == 0
    xLim = [1e-12 60]; xTick = [1e-10 1e-5 1];
else
    xLim = [3e-5 6]; xTick = [1e-4 1e-2 1];   % 雑音ありでは誤差の下限が 1e-4 程度
end
hold(ax2,'on')
xF = zeros(numel(rows),numel(setsShow)); xP = xF; yR = xF;   % 行ごとの誤差（点線でつなぐ用）
for ir = 1:numel(rows)
    y = numel(rows)-ir+1;
    for is = 1:numel(setsShow)
        k = find(startsWith(Pr.useSets,setsShow(is)),1);
        im = find(mName==rows(ir),1);
        ef = Pr.E(k,im,3); ep = Pr.E(k,im,5);
        xF(ir,is) = max(ef,2e-12); xP(ir,is) = max(ep,2e-12); yR(ir,is) = y+0.16*(2*is-3);
    end
end
if linesFig   % 同じマーカーを手法の行をまたいでつなぐ（マーカーの下に薄く描く．白抜き eps_f は点線，塗り eps_p は実線）
    for is = 1:numel(setsShow)
        lc = 0.45*setCol(is,:) + 0.55;   % 集合の色を白に寄せる
        dotline(ax2,xF(:,is),yR(:,is),lc,xLim,[0.4 numel(rows)+0.6])   % 荒い点線（MATLAB の ':' は細かすぎる）
        plot(ax2,xP(:,is),yR(:,is),'-','Color',lc,'LineWidth',0.5)
    end
end
for ir = 1:numel(rows)
    for is = 1:numel(setsShow)
        hf(is) = plot(ax2,xF(ir,is),yR(ir,is),setMk{is},'MarkerSize',4,'Color',setCol(is,:),'LineWidth',0.9); %#ok<SAGROW>
        hp(is) = plot(ax2,xP(ir,is),yR(ir,is),setMk{is},'MarkerSize',4,'MarkerFaceColor',setCol(is,:),'MarkerEdgeColor',setCol(is,:)); %#ok<SAGROW>
    end
end
hold(ax2,'off')
set(ax2,'XScale','log','XLim',xLim,'YLim',[0.4 numel(rows)+0.6], ...
    'YTick',1:numel(rows),'YTickLabel',fliplr(rowLab),'TickLabelInterpreter','latex', ...
    'XTick',xTick,'XTickLabelRotation',0,'XGrid','on','Box','on','FontSize',fontPt)
pan(ax2,'(b) error vs.\ oracle ($\leftarrow$)')   % 左ほど良い

set(findall(fig,'-property','FontSize'),'FontSize',fontPt)
set(findall(fig,'Type','text'),'FontSize',fontPt+1)
cb.FontSize = fontPt;
set(ax2,'XTickLabelRotation',0)
exportgraphics(fig,fullfile(resultDir,['fig_mobility_errors' sfx '.pdf']),'ContentType','vector','BackgroundColor','white')
exportgraphics(fig,fullfile(resultDir,['fig_mobility_errors' sfx '.png']),'Resolution',300,'BackgroundColor','white')
fprintf('図を保存: %s\n',fullfile(resultDir,['fig_mobility_errors' sfx '.pdf']));

function dotline(ax,x,y,col,xLim,yLim)
%DOTLINE 対数 x 軸の折れ線を，等間隔の小さな点で描く（荒い点線）．x, y は折れ線の頂点
u = (log10(x(:))-log10(xLim(1)))/(log10(xLim(2))-log10(xLim(1)));   % 軸の正規化座標
v = (y(:)-yLim(1))/(yLim(2)-yLim(1));
dSpace = 0.04;                                   % 点の間隔（軸の幅に対する割合）
U = []; V = []; carry = 0;
for i = 1:numel(u)-1
    len = hypot(u(i+1)-u(i),v(i+1)-v(i)); if len == 0, continue, end
    t = (carry:dSpace:len)/len; carry = mod(len-carry,dSpace); carry = dSpace-carry; if carry >= dSpace, carry = 0; end
    U = [U; u(i)+t(:)*(u(i+1)-u(i))]; V = [V; v(i)+t(:)*(v(i+1)-v(i))]; %#ok<AGROW>
end
plot(ax,10.^(log10(xLim(1))+U*(log10(xLim(2))-log10(xLim(1)))),yLim(1)+V*(yLim(2)-yLim(1)), ...
    '.','Color',col,'MarkerSize',3)
end
