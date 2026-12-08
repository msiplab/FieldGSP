%MAIN_FIELD_GFT_FIGURE 3 章の図（原稿 図 2）：場が与える GFT 基底と，未知数が乗る辺
%
%   (a) 場が与えるスペクトル：公称（kappa = 1）と真の移動度での lambda_k．帯は記録 [dt, t_J] が
%       分解できる範囲 1/t_J < lambda < 1/dt．場がモードを決め，移動度がその速さを伸縮する．
%   (c) 命題 2（式(8)）の Gibbs 比の因子：河道を通る縦断面で，河床の頂点 n（●）から Delta U だけ高い
%       窪地の頂点集合 N_r（□）へは pi(N_r)/pi_n ≈ e^{-Delta U/T}．深い点から高い領域は見えない．
%   (b) 場から定めた分割 R_bed, R_slp, R_w2..R_w4（薄い塗り）と，辺 1 本ずつの例：領域内 kappa_rr（青），
%       領域間 kappa_rr'（緑の破線，調和平均），河岸をまたぐ kappa_b（赤）．
%
%   文字は 9 pt 以上（ICASSP Paper Kit）．LaTeX 側は原寸で貼る．
%
%   環境変数 FIELDGSP_FIG_PRINT（既定 0）：1 で印刷向けの描き方にする（2026-11-06 追加，信号処理シンポジウム用．
%   出力名に _print を付ける）：(b) の領域の塗りを画像（ラスタ）ではなく contourf のベクターのパッチで描く，
%   凡例と例示の辺の kappa_rr を中間の濃さの細線，kappa_b を黒の太線にして白黒でも線幅と濃さで判別できるようにする，
%   (a) の目盛「12」と (b) の「-1」が接しないよう (b) を 0.12 cm 右へ，R_bed のラベルを軸の枠内に収める．
%
%   参考: main_mobility_estimation, fcn_fieldgft, fcn_mobilityedges_model

clear
close all
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'mobility_estimation.mat'));
pts = S.pts; uval = S.uval; lab = S.lab; T = S.T; k = S.numNeighbors; P = S.P;
basinInfo = S.basinInfo; numNodes = size(pts,1);
[gridX,gridY] = meshgrid(linspace(-1,1,300),linspace(-1,1,300));
gridU = fcn_terrainpotential(gridX,gridY,S.chanSlope);
gNom = fcn_fieldgft(pts,uval,T,k,[]);
printFig = str2double(getenv('FIELDGSP_FIG_PRINT')); if isnan(printFig), printFig = 0; end
if printFig, sfx = '_print'; else, sfx = ''; end

fontPt = 9;
fig = figure('Color','w','Units','centimeters','Position',[2 2 8.25 3.7]);   % 段幅 243 pt 以内に収める
yB = 1.2; sq = 2.0;   % 小見出しの分の余白を下に取る
ax1 = axes(fig,'Units','centimeters','Position',[1.05 yB 1.40 sq]);
ax2 = axes(fig,'Units','centimeters','Position',[2.85 yB sq sq]);        % 分割の地図（辺は描かない）
ax2s = axes(fig,'Units','centimeters','Position',[4.92 yB 0.85 sq]);     % 辺の種類とパラメータ（ラベル直付け）
if printFig, set(ax2,'Position',[2.97 yB sq sq]); set(ax2s,'Position',[5.04 yB 0.85 sq]); end   % (a) の「12」と (b) の「-1」を離す
ax3 = axes(fig,'Units','centimeters','Position',[6.52 yB 1.46 sq]);
pan = @(ax,str) text(ax,0.5,-0.26,str,'Units','normalized','HorizontalAlignment','center', ...   % 目盛数値から離す
    'VerticalAlignment','top','Interpreter','latex');

%% (a) 場が与えるスペクトルと，観測が見る窓
%   公称（kappa = 1）の固有値は場だけで決まり，移動度はそれを領域ごとに伸縮する．
%   記録 [dt, t_J] が見えるのは 1/t_J < lambda < 1/dt の帯（それ以外は平衡済み／速すぎ）．
gTrue = fcn_fieldgft(pts,uval,T,k,[],S.MedgeTrue);
dt = S.dtList(1); tJ = dt*S.numTime; kk = 1:12;   % lambda_0 = 0 は除く
msipBlue = [0.180 0.459 0.714]; msipOrange = [0.773 0.353 0.067];
fill(ax1,[0.5 12.5 12.5 0.5],[1/tJ 1/tJ 1/dt 1/dt],[0.90 0.93 0.97],'EdgeColor','none')
hold(ax1,'on')
h1 = plot(ax1,kk,max(gNom.eigVal(kk+1),1e-3),'o','Color',[0.45 0.45 0.45],'MarkerSize',3.5,'LineWidth',0.8);
h2 = plot(ax1,kk,max(gTrue.eigVal(kk+1),1e-3),'o','Color',msipOrange,'MarkerSize',3.5,'MarkerFaceColor',msipOrange);
hold(ax1,'off')
set(ax1,'YScale','log','Box','on','XLim',[0.5 12.5],'YLim',[1e-2 2e2], ...
    'XTick',[1 4 8 12],'YTick',[1e-2 1 1e2],'XTickLabelRotation',0)
ylabel(ax1,'$\lambda_k$','Interpreter','latex')
text(ax1,0.05,0.95,'resolved','Units','normalized','FontSize',fontPt,'Interpreter','latex','VerticalAlignment','top')
% 凡例は置かない（○ = 公称，● = 真：キャプションで説明．凡例は点に重なる）
pan(ax1,'(a) spectrum')

%% (b) 場から定めた分割 R_1..R_P と，辺が担うパラメータ（右の図にラベルを直付け）
%   辺そのものは描かない（k = 10 では河岸だけで 103 本あり，2 cm 角では塊になって境界が読めない）．
%   河岸＝河床領域 R_1 の境界なので，その等高線を太い実線にして「堤防の位置」を線として示す．
parCol = [0.10 0.10 0.10; 0.45 0.45 0.45; 0.180 0.459 0.714; 0.773 0.353 0.067; 0.329 0.510 0.208];
rg = S.regionInfo.regionGrid; rgb = ones([size(rg) 3]);
gLev = [0.97 0.90 0.83 0.76 0.69];                          % 明度を段階的に変える（白黒でも区別できる）
for r = 1:P
    m = rg == r; hue = parCol(r,:) - mean(parCol(r,:));
    lightC = min(max(gLev(r) + 0.10*hue,0),1);
    for c = 1:3, ch = rgb(:,:,c); ch(m) = lightC(c); rgb(:,:,c) = ch; end
end
riverFill = [0.68 0.82 0.95];                               % 河床（R_1）は寒色系で塗る（白黒では明度 0.80）
m = rg == 1; for c = 1:3, ch = rgb(:,:,c); ch(m) = riverFill(c); rgb(:,:,c) = ch; end
if printFig                                                 % 塗りをベクターのパッチで描く（画像だと縁がギザギザになる）
    fillC = zeros(P,3);
    for r = 1:P, m = rg == r; q = find(m,1); fillC(r,:) = [rgb(q) rgb(q+numel(rg)) rgb(q+2*numel(rg))]; end
    contourf(ax2,basinInfo.gridX,basinInfo.gridY,double(rg),0.5:1:(P+0.5),'LineStyle','none')
    colormap(ax2,fillC); clim(ax2,[0.5 P+0.5])
else
    image(ax2,'XData',[-1 1],'YData',[-1 1],'CData',rgb)
end
hold(ax2,'on')
contour(ax2,basinInfo.gridX,basinInfo.gridY,double(rg),0.5:1:(P-0.5),'LineColor',[0.35 0.35 0.35],'LineWidth',0.5)
contour(ax2,basinInfo.gridX,basinInfo.gridY,double(rg==1),[0.5 0.5],'LineColor','k','LineWidth',1.2)   % 河岸（堤防）．帯の塗りが見えるよう細めに

% 代表的な辺を 3 本だけ描く（全 594 本は塊になる）：右の凡例と同じ線種で，端点も打つ．
%   これがないと凡例の破線や●が図中のどこにも現れない．
mi = S.mi; mj = S.mj; up = mi < mj; ei = mi(up); ej = mj(up);
li = lab(ei); lj = lab(ej);
isBank = xor(li==1,lj==1); isIn = (li == lj); isBtw = ~isBank & ~isIn;
mid = [(pts(ei,1)+pts(ej,1))/2 (pts(ei,2)+pts(ej,2))/2];
len = hypot(pts(ei,1)-pts(ej,1),pts(ei,2)-pts(ej,2));
% 中点も同じ領域にある辺だけを「領域内」の例に使う（境界をまたいで見えるのを避ける）
gxv = basinInfo.gridX(1,:); gyv = basinInfo.gridY(:,1);
labAt = @(x,y) rg(sub2ind(size(rg), ...
    min(max(round(interp1(gyv,1:numel(gyv),y,'nearest','extrap')),1),size(rg,1)), ...
    min(max(round(interp1(gxv,1:numel(gxv),x,'nearest','extrap')),1),size(rg,2))));
midLab = arrayfun(@(q) labAt(mid(q,1),mid(q,2)),(1:numel(ei)).');
pick = @(m,tgt) pickEdge(m & len > 0.10 & len < 0.40,mid,tgt);
eSel = [pick(isIn & midLab == li,[-0.20 -0.32]) pick(isBtw,[0.05 0.30]) pick(isBank,[0.55 -0.55])];
% 3 種を色で分ける（図 3(b) と同じく赤＝堤防）．白黒では線種と太さで判別する
colE = {[0.10 0.30 0.60],[0.20 0.55 0.28],[0.78 0.20 0.08]};   % 青＝領域内，緑＝領域間，赤＝河岸
styE = {{'-',colE{1},1.0},{'--',colE{2},1.2},{'-',colE{3},1.8}};
if printFig   % 白黒でも線幅と濃さで判別：kappa_rr は中間の濃さの細線，kappa_b は黒の太線
    colE = {[0.42 0.52 0.66],[0.20 0.55 0.28],[0 0 0]};
    styE = {{'-',colE{1},0.9},{'--',colE{2},1.2},{'-',colE{3},1.8}};
end
for q = 1:3
    e = eSel(q); st = styE{q};
    if q == 2                                               % 領域間は途切れた辺（凡例と同じ）
        pA = pts(ei(e),:); pB = pts(ej(e),:); d = pB - pA;
        plot(ax2,pA(1)+[0 0.35]*d(1),pA(2)+[0 0.35]*d(2),'-','Color',st{2},'LineWidth',st{3})
        plot(ax2,pA(1)+[0.65 1]*d(1),pA(2)+[0.65 1]*d(2),'-','Color',st{2},'LineWidth',st{3})
    else
        plot(ax2,[pts(ei(e),1) pts(ej(e),1)],[pts(ei(e),2) pts(ej(e),2)],st{1},'Color',st{2},'LineWidth',st{3})
    end
    plot(ax2,[pts(ei(e),1) pts(ej(e),1)],[pts(ei(e),2) pts(ej(e),2)],'o','MarkerSize',2.6, ...
        'MarkerFaceColor','k','MarkerEdgeColor','k','LineWidth',0.3)
end

regName = {'bed','slp','w2','w3','w4'};                    % 領域名は図 4(a) の行と同じ
for r = 1:P                                                 % 領域名 R_r（領域の重心付近）
    mR = rg == r; q = [mean(basinInfo.gridX(mR)) mean(basinInfo.gridY(mR))];
    if r == 1, q = [-0.60 -0.82]; elseif r == 2, q = [-0.55 -0.30]; end   % R_1 は河床の帯の左端（太い境界線を隠さない）
    if printFig && r == 1, q = [-0.60 -0.74]; end                           % ラベル枠を軸の枠内に収める
    q = [min(max(q(1),-0.78),0.78) min(max(q(2),-0.84),0.84)];
    text(ax2,q(1),q(2),sprintf('$\\mathcal{R}_{\\mathrm{%s}}$',regName{r}),'Interpreter','latex','FontSize',fontPt, ...
        'HorizontalAlignment','center','BackgroundColor','w','Margin',0.3,'EdgeColor',[0.55 0.55 0.55],'LineWidth',0.3)
end
hold(ax2,'off')
set(ax2,'YDir','normal')
axis(ax2,'image'); xlim(ax2,[-1 1]); ylim(ax2,[-1 1])
set(ax2,'XTick',[-1 0 1],'YTick',[-1 0 1],'Box','on','Layer','top')
text(ax2,0.74,-0.26,'(b) partition','Units','normalized','HorizontalAlignment','center', ...
    'VerticalAlignment','top','Interpreter','latex')

% 辺の種類とパラメータ：頂点 2 個と辺 1 本を種類ごとに描き，記号を直接そえる
rowY = [0.70 0.43 0.16]; xa = 0.04; xb = 0.44;                % 頂点 2 個と辺 1 本
text(ax2s,0.02,0.93,'edges','FontSize',fontPt,'VerticalAlignment','middle')   % 三行が辺であることを示す
lw = [1.0 1.2 1.8]; col = colE;                                % 地図の例示と同じ色・線種
if printFig, lw = [0.9 1.2 1.8]; end
lbl = {'$\kappa_{rr}$','$\kappa_{rr''}$','$\kappa_b$'};
hold(ax2s,'on')
for q = 1:3
    if q == 2                                                 % 領域間は途切れた辺（直列の伝導）
        g = 0.07; xm = (xa+xb)/2;
        plot(ax2s,[xa xm-g],rowY(q)*[1 1],'-','Color',col{q},'LineWidth',lw(q))
        plot(ax2s,[xm+g xb],rowY(q)*[1 1],'-','Color',col{q},'LineWidth',lw(q))
    else
        plot(ax2s,[xa xb],rowY(q)*[1 1],'-','Color',col{q},'LineWidth',lw(q))
    end
    plot(ax2s,[xa xb],rowY(q)*[1 1],'o','MarkerSize',2.6,'MarkerFaceColor','k','MarkerEdgeColor','k','LineWidth',0.3)
    text(ax2s,xb+0.09,rowY(q),lbl{q},'Interpreter','latex','FontSize',fontPt,'VerticalAlignment','middle')
end
hold(ax2s,'off')
axis(ax2s,[0 1 0 1]); axis(ax2s,'off')

set([ax1 ax2 ax3],'XTickLabelRotation',0)
%% (c) 命題 2 の読み：深さの差が Gibbs 比を決める（河道を通る縦断面）
xCut = -0.44; yy = linspace(-1,1,400).';
uCut = fcn_terrainpotential(xCut*ones(size(yy)),yy,S.chanSlope);
[uRiv,iRiv] = min(uCut);                                   % 河床（深い）
mWell = yy > 0.0 & yy < 0.6; uw = uCut; uw(~mWell) = inf; [uWell,iWell] = min(uw);   % 窪地（浅い）
plot(ax3,yy,uCut,'-','Color',[0.25 0.25 0.25],'LineWidth',1)
hold(ax3,'on')
plot(ax3,yy(iRiv),uRiv,'o','MarkerSize',4.5,'MarkerFaceColor','k','MarkerEdgeColor','k','LineWidth',0.4)
plot(ax3,yy(iWell),uWell,'s','MarkerSize',5,'MarkerFaceColor',[0.95 0.95 0.95],'MarkerEdgeColor','k','LineWidth',0.7)   % 形でも区別
plot(ax3,[yy(iWell) yy(iWell)],[uRiv uWell],'-','Color',[0.55 0.55 0.55],'LineWidth',0.6)
plot(ax3,[yy(iRiv) yy(iWell)],[uRiv uRiv],':','Color',[0.55 0.55 0.55],'LineWidth',0.6)
% ラベルは曲線の下の空き帯（河川と窪地の間，点線より上）に置く：白地で曲線を消さない
lab3 = @(x,y,str,al) text(ax3,x,y,str,'Interpreter','latex','FontSize',fontPt, ...
    'HorizontalAlignment',al,'VerticalAlignment','middle');
lab3(yy(iWell)+0.10,(uRiv+uWell)/2,'$\Delta U$','left')
lab3(yy(iRiv)+0.10,uRiv+0.22,'$n$','left')
lab3(yy(iWell)-0.11,uWell-0.19,'$\mathcal{N}_r$','right')
hold(ax3,'off')
set(ax3,'Box','on','XLim',[-1 1],'YLim',[min(uCut)-0.2 max(uCut)+0.3],'XTick',[-1 0 1],'YTick',[])
ylabel(ax3,'$U$','Interpreter','latex')
pan(ax3,'(c) Gibbs ratio')

set(findall(fig,'-property','FontSize'),'FontSize',fontPt)
set(findall(fig,'Type','text'),'FontSize',fontPt+1)
exportgraphics(fig,fullfile(resultDir,['fig_field_gft' sfx '.pdf']),'ContentType','vector','BackgroundColor','white')
exportgraphics(fig,fullfile(resultDir,['fig_field_gft' sfx '.png']),'Resolution',300,'BackgroundColor','white')
fprintf('図を保存: %s\n',fullfile(resultDir,['fig_field_gft' sfx '.pdf']));

function e = pickEdge(mask,mid,tgt)
%PICKEDGE mask を満たす辺のうち，中点が tgt に最も近いものを返す
idx = find(mask);
[~,q] = min(hypot(mid(idx,1)-tgt(1),mid(idx,2)-tgt(2)));
e = idx(q);
end
