%MAIN_MOBILITY_FIGURE 移動度推定の主図（原稿 図 3）
%
%   main_mobility_estimation の結果（mobility_estimation.mat）から作る．dt = 0.05（S.dtList(1)），J = 72．
%   (c) は main_mobility_prediction の雑音 1% の結果（mobility_prediction_dt0.05_noise0.01.mat）を読む．
%     (a) 傾斜した河道をもつ場 U，N = 100 の点，場だけから決めた領域（bed, slp, w2, w3, w4），
%         観測点：公称グラフ（kappa = 1）の低次 K = 5 モードに対する貪欲法（○，M = 5）
%     (b) 真の辺移動度 kappa_e(m,n)（河川内 4，河岸＝堤防 0.2，河道外 0.8）を辺の色で示す．推定モデルは
%         この 3 値を領域と境界の定数として表せるので，雑音なしでは厳密に回復される
%     (c) 新しい励振（Gauss 山）に対する時刻ごとの信号誤差 eps_f(t) = ||fhat(t)-f(t)||/||f(t)-f_eq 1||
%         （全 N 点，学習データに雑音 1%）：kappa_rr（提案），kappa（単一），kappa = 1（公称），
%         DMD（公称モード K = 10 本固定，減衰率のみ学習；main_mobility_prediction の 'field modes K=10'）
%
%   文字は 9 pt 以上（ICASSP Paper Kit）．LaTeX 側は原寸で貼る．白黒でも読める配色・線種．
%
%   環境変数 FIELDGSP_FIG_PRINT（既定 0）：1 で印刷向けの描き方にする（2026-11-06 追加，信号処理シンポジウム用．
%   出力名に _print を付ける）：(b) の河川の辺を黒の実線，堤防の辺を中間の濃さにし，各辺を 3 区画の破線に分けて
%   描く（MATLAB の破線は辺が短いと最初の 1 区画しか描かれず実線に見える）．(c) の凡例の線見本を 14 pt に伸ばし，
%   破線・点線・一点鎖線が見分けられるようにする．
%
%   参考: main_mobility_estimation, main_mobility_prediction（先に実行しておく）, main_icassp_figure

clear
close all
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'mobility_estimation.mat'));
pts = S.pts; uval = S.uval; lab = S.lab; T = S.T; k = S.numNeighbors; B = S.P; K = S.P;   % 領域数
basinInfo = S.basinInfo; numNodes = size(pts,1); numTime = S.numTime; dt = S.dtList(1);   % 主設定 dt = 0.05
printFig = str2double(getenv('FIELDGSP_FIG_PRINT')); if isnan(printFig), printFig = 0; end
if printFig, sfx = '_print'; else, sfx = ''; end
[gridX,gridY] = meshgrid(linspace(-1,1,300),linspace(-1,1,300));
gridU = fcn_terrainpotential(gridX,gridY,S.chanSlope);

msipBlue   = [0.180 0.459 0.714];
msipGreen  = [0.329 0.510 0.208];
msipOrange = [0.773 0.353 0.067];
cmapTerrain = interp1(linspace(0,1,4),[0.10 0.25 0.50; msipGreen; 0.90 0.62 0.25; 1 1 1],linspace(0,1,256));
cmapTerrainLight = 0.55*cmapTerrain + 0.45;   % 地形は薄く塗り，番号・記号の可読性を上げる
cmapWater = interp1(linspace(0,1,4),[0.93 0.96 1.0; 0.62 0.79 0.93; 0.18 0.46 0.71; 0.03 0.13 0.35],linspace(0,1,256));   % 水量は寒色（薄い水色 → 濃紺）
basinCol = [0.10 0.10 0.10; 0.45 0.45 0.45; msipBlue; msipOrange; msipGreen];   % 領域 1..5（河床 黒，斜面 灰，窪地 3 色）
basinLS  = {'-','-','--',':','-.'}; basinMk = {'o','v','s','d','^'};

setName = string({S.sets.name});
idxField  = S.sets(startsWith(setName,"field")).idx;
idxGreedy = S.sets(startsWith(setName,"greedy")).idx;
resName = string({S.results.set}); resF0 = string({S.results.f0}); resDt = [S.results.dt];
rG = S.results(startsWith(resName,"greedy") & resF0=="uniform random" & resDt==dt);   % 主設定：場のグラフ上の貪欲法
kappaHat = rG.kappaHat;

%% 予測（main_mobility_prediction の保存結果 dt = 0.05，雑音 1%，貪欲法の集合）
gTrue = fcn_fieldgft(pts,uval,T,k,[],S.MedgeTrue);
gHat = fcn_fieldgft(pts,uval,T,k,[],fcn_mobilityedges_model(kappaHat,lab,S.mi,S.mj,S.ifacePairs,pts));
traj = @(g,f0,tL,idx) g.basis(idx,:)*(exp(-g.eigVal(:)*tL).*(g.basis.'*(g.gibbsPi(:).*f0)));
tTrain = dt*(1:numTime); f0Train = S.f0{1};
Pr = load(fullfile(resultDir,sprintf('mobility_prediction_dt%g_noise0.01.mat',dt)));   % (c) は雑音 1% の場合（雑音なしでは提案法の誤差が 1e-9 で図に載らない）
tNew = Pr.tNew; Fnew = Pr.Fnew; fluct = Fnew - sum(Pr.piN.*Pr.f0New);
mName = string(Pr.methods);
% (c) に描く 4 本：kappa_b（提案），単一 kappa，kappa = 1，固定モード＋減衰率学習（場のモード，K = 2P = 10）
pick = ["field+kappa_b","field+kappa","field kappa=1",sprintf("field modes K=%d",2*K)];
errT = zeros(numel(pick),numel(tNew));
for im = 1:numel(pick)
    Pm = Pr.Qall{startsWith(Pr.useSets,"greedy")}{mName==pick(im)};
    errT(im,:) = vecnorm(Pm-Fnew,2,1)./vecnorm(fluct,2,1);   % 時刻ごとの相対誤差
    fprintf('T2 誤差（全期間）%s: %.3g\n',pick(im),norm(Pm-Fnew,'fro')/norm(fluct,'fro'));
end

%% 図
fontPt = 9;
% 下段：上流の降雨に対する水量 p(t) = Pi e^{-tL} Pi^{-1} p0 のスナップショット（真の kappa）
tSnap = [0 0.5 2 10]; snapSide = 1.5; snapGap = 0.16; ySnap = 0.5;   % 右端の色見本と目盛数値が図幅 8.6 cm に収まる寸法
fig = figure('Color','w','Units','centimeters','Position',[2 2 8.45 3.9+snapSide+ySnap+0.5]);   % 段幅 8.49 cm 未満
sqSide = 2.35; yB = ySnap+snapSide+1.0;   % 上段の見出しの分を空ける
axPos = [0.5 yB 2.35 2.35; 3.0 yB 2.35 2.35; 6.15 yB 2.2 2.35];   % (a)(b) は地図（正方形），(c) は誤差曲線
newAx = @(kk) axes(fig,'Units','centimeters','Position',axPos(kk,:));
subcap = @(ax,str) text(ax,0.5,-0.17,str,'Units','normalized','HorizontalAlignment','center', ...
    'VerticalAlignment','top','Interpreter','latex');

% (a) 場・点・流域・観測点
ax1 = newAx(1);
contourf(ax1,gridX,gridY,gridU,16,'LineColor',[0.25 0.25 0.25],'LineWidth',0.2)
colormap(ax1,cmapTerrainLight)
hold(ax1,'on')
contour(ax1,basinInfo.gridX,basinInfo.gridY,basinInfo.label,0.5:1:(basinInfo.numBasin-0.5),'LineColor','k','LineWidth',0.8)
contour(ax1,basinInfo.gridX,basinInfo.gridY,double(S.regionInfo.bedGrid),[0.5 0.5],'LineColor','k','LineWidth',0.5,'LineStyle','--')   % 河床（領域 1）の境界
plot(ax1,pts(:,1),pts(:,2),'.','MarkerSize',3,'Color',[0.1 0.1 0.1])
% 観測点は貪欲法の集合（主設定）．場の規則の集合は補足資料のみ
plot(ax1,pts(idxGreedy,1),pts(idxGreedy,2),'o','MarkerSize',6,'MarkerFaceColor',msipOrange,'MarkerEdgeColor','w','LineWidth',1.1)
plot(ax1,pts(idxGreedy,1),pts(idxGreedy,2),'o','MarkerSize',6,'MarkerFaceColor','none','MarkerEdgeColor','k','LineWidth',0.5)
regName = {'bed','slp','w2','w3','w4'};                    % 領域名は図 2(b)・図 4(a) と同じ
gxv = basinInfo.gridX(1,:); gyv = basinInfo.gridY(:,1);
for b = 1:B
    if b == 1                                               % 河床：帯の中で観測点のない x = 0.15 の位置
        [~,ic] = min(abs(gxv-0.14)); p = [0.14 mean(gyv(logical(S.regionInfo.bedGrid(:,ic))))+0.02];
    elseif b == 2                                           % 斜面：領域の中央（図 2(b) の R_slp と同じ）
        p = [-0.55 -0.30];
    else                                                    % 窪地：最深点の上
        p = S.regionInfo.minPos(b,:) + [0 0.2];
    end
    p = [min(max(p(1),-0.72),0.70) min(max(p(2),-0.82),0.85)];
    text(ax1,p(1),p(2),regName{b},'FontSize',fontPt,'HorizontalAlignment','center', ...
        'BackgroundColor',[1 1 1],'Margin',0.1,'EdgeColor',[0.4 0.4 0.4],'LineWidth',0.3)
end
hold(ax1,'off')
axis(ax1,'image'); xlim(ax1,[-1 1]); ylim(ax1,[-1 1])
set(ax1,'XTick',[-1 0 1],'YTick',[-1 0 1],'Box','on','Layer','top')
subcap(ax1,'(a) $U$, $\mu_N$, $\mathcal{S}$')

% (b) 真の辺移動度（河川 4，堤防 0.2，河道外 0.8）
ax2 = newAx(2);
% 低い移動度ほど淡く細く，高いほど濃く太く（輝度が単調なので白黒でも読める）
cmapMob = interp1(linspace(0,1,4),[0.93 0.93 0.88; 0.72 0.80 0.86; 0.30 0.50 0.70; 0.05 0.13 0.30],linspace(0,1,256));
miE = S.mi; mjE = S.mj; upE = miE < mjE; ei = miE(upE); ej = mjE(upE);
vTrue = full(S.MedgeTrue(sub2ind([numNodes numNodes],ei,ej)));
cIdx = @(v) min(max(round((log10(v)+1)/2*255)+1,1),256);          % 色は log10 m in [-1, 1]
contour(ax2,gridX,gridY,gridU,12,'LineColor',[0.86 0.86 0.86],'LineWidth',0.25)
hold(ax2,'on')
ordE = [find(vTrue >= 0.5 & vTrue <= 2); find(vTrue < 0.5); find(vTrue > 2)];   % 河道外→堤防→河川の順に重ねる
% 3 種の辺を線種・太さ・濃さで区別する（白黒でも読める）
%   河川内 4：実線・太・濃，堤防 0.2：破線・中，河道外 0.8：実線・細・淡
styOf = @(v) styleFor(v,printFig);
for e = ordE.'
    [cE,lwE,lsE] = styOf(vTrue(e));
    if printFig && vTrue(e) < 0.5   % 堤防：辺を 3 区画の破線に分けて描く（短い辺でも破線に見える）
        plotDashed(ax2,pts(ei(e),:),pts(ej(e),:),cE,lwE)
    else
        plot(ax2,[pts(ei(e),1) pts(ej(e),1)],[pts(ei(e),2) pts(ej(e),2)],lsE,'Color',cE,'LineWidth',lwE)
    end
end
contour(ax2,basinInfo.gridX,basinInfo.gridY,basinInfo.label,0.5:1:(basinInfo.numBasin-0.5),'LineColor','k','LineWidth',0.6)
% 河岸（堤防）＝河床領域の境界：白で縁取った太線にして辺の塊の上でも見えるようにする
contour(ax2,basinInfo.gridX,basinInfo.gridY,double(S.regionInfo.bedGrid),[0.5 0.5],'LineColor','w','LineWidth',2.2)
contour(ax2,basinInfo.gridX,basinInfo.gridY,double(S.regionInfo.bedGrid),[0.5 0.5],'LineColor','k','LineWidth',1.1)
% 凡例：左上に縦一列（値と色の対応．色見本の代わり．横並びは文字が重なる）
patch(ax2,[-1 -0.2 -0.2 -1],[0.34 0.34 1 1],'w','EdgeColor',[0.75 0.75 0.75],'LineWidth',0.3)
ysL = [0.86 0.64 0.42]; vsL = [4 0.8 0.2]; nmL = {'4','0.8','0.2'};   % 移動度の降順
for q = 1:3
    [cE,lwE,lsE] = styOf(vsL(q));
    if printFig && vsL(q) < 0.5
        plotDashed(ax2,[-0.94 ysL(q)],[-0.76 ysL(q)],cE,max(lwE,0.9))
    else
        plot(ax2,[-0.94 -0.76],[ysL(q) ysL(q)],lsE,'Color',cE,'LineWidth',max(lwE,0.9))
    end
    text(ax2,-0.70,ysL(q),nmL{q},'FontSize',fontPt,'VerticalAlignment','middle')
end
hold(ax2,'off')
axis(ax2,'image'); xlim(ax2,[-1 1]); ylim(ax2,[-1 1])
set(ax2,'XTick',[-1 0 1],'YTick',[-1 0 1],'XTickLabel',[],'YTickLabel',[],'Box','on','Layer','top')   % 尺度は (a) と共通
subcap(ax2,'(b) true $\kappa_{e(m,n)}$')

% (c) 新しい励振に対する予測誤差
ax3 = newAx(3);
hold(ax3,'on')
hl(4) = plot(ax3,tNew,errT(4,:),'-.','Color',msipGreen,'LineWidth',1.0);
hl(3) = plot(ax3,tNew,errT(3,:),':','Color',[0.4 0.4 0.4],'LineWidth',1.2);
hl(2) = plot(ax3,tNew,errT(2,:),'--','Color',msipBlue,'LineWidth',1.0);
hl(1) = plot(ax3,tNew,errT(1,:),'-','Color',msipOrange,'LineWidth',1.4);
hold(ax3,'off')
set(ax3,'YScale','log','Box','on'); xlim(ax3,[0 tNew(end)]); set(ax3,'XTick',[0 5 10])
ylim(ax3,[3e-6 10]); set(ax3,'YTick',[1e-4 1e-2 1]); grid(ax3,'on')   % 下に空き帯を作って凡例を置く
% 凡例は曲線の無い帯（10^-5〜10^-1）に 2 列で置く（上の 3 本と下の kappa_b を隠さない）
lg = legend(ax3,hl,{'$\kappa_{rr}$','$\kappa$','$\kappa=1$','DMD'},'Interpreter','latex','NumColumns',2);
lg.Box = 'on'; lg.EdgeColor = [0.85 0.85 0.85]; lg.ItemTokenSize = [6 6];
if printFig, lg.ItemTokenSize = [14 6]; end   % 線見本を伸ばして線種を見分けられるようにする
lg.Units = 'centimeters';
subcap(ax3,'(c) error vs.\ $t$')

%% (d) 水量の時間発展（一様な降雨，真の kappa）：マスター方程式 dp/dt = -L^T p，p = Pi f
%     一様降雨だと窪地にも水が溜まり（t ≈ 0.5），その後河道へ流出する様子が見える
massT = @(g,p0,t) g.gibbsPi(:).*(g.basis*(exp(-g.eigVal(:)*t).*(g.basis.'*p0)));
p0 = ones(numNodes,1)/numNodes;
axS = gobjects(1,numel(tSnap));
for j = 1:numel(tSnap)
    axS(j) = axes(fig,'Units','centimeters','Position',[0.55+(j-1)*(snapSide+snapGap) ySnap snapSide snapSide]);
    p = max(massT(gTrue,p0,tSnap(j)),1e-12);
    contour(axS(j),gridX,gridY,gridU,10,'LineColor',[0.8 0.8 0.8],'LineWidth',0.25)
    hold(axS(j),'on')
    contour(axS(j),basinInfo.gridX,basinInfo.gridY,basinInfo.label,0.5:1:(basinInfo.numBasin-0.5),'LineColor',[0.35 0.35 0.35],'LineWidth',0.5)
    scatter(axS(j),pts(:,1),pts(:,2),2+90*sqrt(p),log10(p),'filled','MarkerEdgeColor',[0.25 0.25 0.25],'LineWidth',0.25)
    hold(axS(j),'off')
    colormap(axS(j),cmapWater); caxis(axS(j),[-5 0])
    axis(axS(j),'image'); xlim(axS(j),[-1 1]); ylim(axS(j),[-1 1]); set(axS(j),'XTick',[],'YTick',[],'Box','on','Layer','top')
    text(axS(j),0.02,0.98,sprintf('$t=%g$',tSnap(j)),'Units','normalized','Interpreter','latex', ...
        'HorizontalAlignment','left','VerticalAlignment','top','FontSize',fontPt,'BackgroundColor','w','Margin',0.5)
end
text(axS(1),0,-0.06,'(d) water $\mathbf{p}(t)$ after uniform rain, true mobility','Units','normalized', ...
    'HorizontalAlignment','left','VerticalAlignment','top','Interpreter','latex')
cbS = colorbar(axS(end),'Units','centimeters','Position',[0.55+4*(snapSide+snapGap)+0.05 ySnap 0.18 snapSide]);


set([ax1 ax2 ax3],'XTickLabelRotation',0)
set([ax1 ax2 ax3 axS],'Units','normalized')
drawnow
set(findall(fig,'-property','FontSize'),'FontSize',fontPt)
set(findall(fig,'Type','text'),'FontSize',fontPt+1)
lg.FontSize = fontPt+1;
if printFig, lg.FontSize = fontPt; lg.ItemTokenSize = [9 6]; end   % 線見本を伸ばした分，文字を 9 pt にして 2 列が軸の幅に収まるようにする
cbS.Ticks = [-5 -3 -1]; cbS.TickLabels = {'10^{-5}','10^{-3}','10^{-1}'}; cbS.TickLabelInterpreter = 'tex'; cbS.FontSize = fontPt;   % 水量 p（対数目盛）
% 凡例は曲線の無い帯（10^-6〜10^-1）に収める：フォント確定後に図座標（cm）で高さも固定する
lg.Units = 'centimeters'; lg.Position = [axPos(3,1)+0.08 axPos(3,2)+0.05 axPos(3,3)-0.16 0.78];   % 曲線の無い下側（3e-6〜約 1e-4）に置く
drawnow
exportgraphics(fig,fullfile(resultDir,['fig_mobility_estimation' sfx '.pdf']),'ContentType','vector','BackgroundColor','white')
exportgraphics(fig,fullfile(resultDir,['fig_mobility_estimation' sfx '.png']),'Resolution',300,'BackgroundColor','white')
fprintf('図を保存: %s\n',fullfile(resultDir,['fig_mobility_estimation' sfx '.pdf']));

function [c,lw,ls] = styleFor(v,printFig)
%STYLEFOR 真の辺移動度の 3 種（河川 4／堤防 0.2／河道外 0.8）を線種・太さ・濃さで表す
%   色は種類を表す（白黒印刷でも明度差と線種で判別できる：0.23 / 0.35 / 0.84）
%   printFig = 1 では河川を黒，堤防を中間の濃さ（明度 0.45）にして濃さの差を広げる（破線は plotDashed で描く）
if nargin < 2, printFig = 0; end
if v > 2
    c = [0.06 0.24 0.55]; lw = 1.0; ls = '-';          % 河川内（濃い青・太・実線）
    if printFig, c = [0 0 0]; end
elseif v < 0.5
    c = [0.78 0.25 0.12]; lw = 0.9; ls = '--';         % 堤防（赤・破線．人工構造物）
    if printFig, c = [0.45 0.45 0.45]; lw = 1.0; end
else
    c = [0.80 0.84 0.88]; lw = 0.5; ls = '-';          % 河道外（淡い灰青・細・実線）
end
end

function plotDashed(ax,pA,pB,c,lw)
%PLOTDASHED 線分 pA–pB を 3 区画の破線として描く（MATLAB の '--' は短い線分では実線に見える）
seg = [0 0.24; 0.38 0.62; 0.76 1];
for q = 1:size(seg,1)
    plot(ax,pA(1)+seg(q,:)*(pB(1)-pA(1)),pA(2)+seg(q,:)*(pB(2)-pA(2)),'-','Color',c,'LineWidth',lw)
end
end
