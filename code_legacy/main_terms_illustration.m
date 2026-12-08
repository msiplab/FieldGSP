%MAIN_TERMS_ILLUSTRATION 補足資料の用語の図：河道・河床・斜面・河川・河岸と，二つの「傾き」（2026-11-08）
%
%   results/mobility_estimation.mat を読み，補足資料 1 節「用語」の図 illus_terms.{png,pdf} を出す．
%     (a) 平面図：河道の集水域（太い実線）＝ 河床 bed（青）＋ 斜面 slp（緑），河川 ＝ 河床，
%         河岸（河床と他領域を結ぶ辺，赤破線），旧版の河川 |x2 - yc| < 0.09（灰色の一点鎖線），断面 A・B の位置
%     (b) 断面 A（上流 x1 = -0.6）と B（下流 x1 = 0.6）の U：太線が河床（底から 0.75 以内），細い破線が斜面
%     (c) 河道に沿った縦断：河道底の U は x1 とともに下がる（河道の傾斜 0.3，U だけに入る）が，
%         真の移動度は河川内 4・河川外 0.8 で一様（移動度の一次の偏りは使っていない）
%   ラベルは英語（main_sipsymp_illustrations と同じ方針）．色は main_sipsymp_illustrations の領域色に合わせる．
%
%   参考: main_sipsymp_illustrations, fcn_terrainpotential, fcn_regionlabels, fcn_mobilityedges_true

clear
close all
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'mobility_estimation.mat'));
pts = S.pts; lab = S.lab; mi = S.mi; mj = S.mj; bI = S.basinInfo; rI = S.regionInfo; P = S.P;
chebCoef = fcn_chebcoef2d(@(x,y) fcn_terrainpotential(x,y,S.chanSlope),64);
gX = bI.gridX; gY = bI.gridY; gU = fcn_chebval2d(chebCoef,gX,gY);
fontPt = 9;
regCol = [0.12 0.47 0.71; 0.17 0.63 0.17; 0.84 0.15 0.16; 0.58 0.40 0.74; 1.00 0.50 0.05];   % bed 青，slp 緑，w2 赤，w3 紫，w4 橙
regLight = 0.45*regCol + 0.55;
regLight(3:end,:) = 0.25*regCol(3:end,:) + 0.75;  % 窪地は河道と関係しないので淡くする
red = [0.85 0.10 0.10]; gray = [0.45 0.45 0.45];
saveFig = @(fig,name) cellfun(@(ext,opt) exportgraphics(fig,fullfile(resultDir,['illus_' name ext]),opt{:}), ...
    {'.png','.pdf'},{{'Resolution',200,'BackgroundColor','white'},{'ContentType','vector','BackgroundColor','white'}});
chanGrid = bI.label == rI.chanBasin;              % 河道の集水域（= bed ∪ slp）
bedGrid = rI.bedGrid;                             % 河床（列 x1 ごとの河道底から depthDelta 以内）＝ 河川
xAxis = gX(1,:); yAxis = gY(:,1);
ycFun = @(x) -0.64 + 0.12*sin(3*x);               % 河道中心線（fcn_terrainpotential）
cutX = [-0.6 0.6]; cutName = {'A','B'};

set(groot,'defaultAxesFontName','Arial','defaultTextFontName','Arial','defaultLegendFontName','Arial');   % Windows の既定（日本語ゴシック）を避ける
fig = figure('Color','w','Units','centimeters','Position',[1 1 17 6.6]); theme(fig,'light');   % 濃色テーマでも白地で出す
tl = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');

%% (a) 平面図
ax = nexttile(tl); hold(ax,'on')
imagesc(ax,xAxis,yAxis,rI.regionGrid); colormap(ax,regLight); clim(ax,[1 P]);
contour(ax,gX,gY,double(chanGrid),'LevelList',0.5,'LineColor','k','LineWidth',1.4);
river = lab(mi) == 1 & lab(mj) == 1 & mi < mj;
banks = xor(lab(mi) == 1,lab(mj) == 1) & mi < mj;
plot(ax,[pts(mi(banks),1) pts(mj(banks),1)].',[pts(mi(banks),2) pts(mj(banks),2)].','--','Color',red,'LineWidth',0.5);
plot(ax,[pts(mi(river),1) pts(mj(river),1)].',[pts(mi(river),2) pts(mj(river),2)].','-','Color',regCol(1,:)*0.7,'LineWidth',1.2);
xs = linspace(-1,1,200);
plot(ax,xs,ycFun(xs)+0.09,'-.','Color',gray,'LineWidth',0.8); plot(ax,xs,ycFun(xs)-0.09,'-.','Color',gray,'LineWidth',0.8);
for c = 1:2
    plot(ax,cutX(c)*[1 1],[-1 1],':','Color','k','LineWidth',0.8);
    text(ax,cutX(c),0.92,cutName{c},'HorizontalAlignment','center','FontSize',fontPt,'FontWeight','bold','BackgroundColor','w','Margin',1);
end
text(ax,0.05,-0.88,'bed = river','HorizontalAlignment','center','FontSize',fontPt,'BackgroundColor','w','Margin',1);
text(ax,0.05,-0.22,'slp','HorizontalAlignment','center','FontSize',fontPt,'BackgroundColor','w','Margin',1);
text(ax,-0.45,0.55,'wells','HorizontalAlignment','center','FontSize',fontPt,'Color',gray,'BackgroundColor','w','Margin',1);
axis(ax,'image'); axis(ax,[-1 1 -1 1]); set(ax,'YDir','normal','FontSize',fontPt,'XTick',-1:1,'YTick',-1:1,'Layer','top','Box','on');
xlabel(ax,'x_1 (downstream \rightarrow)'); ylabel(ax,'x_2'); hold(ax,'off')
title(ax,{'(a) channel basin (solid) = bed + slp;','banks (red dashed); old river (dash-dot)'},'FontWeight','normal','FontSize',fontPt);

%% (b) 断面 A，B
ax = nexttile(tl); hold(ax,'on')
cutCol = [0.55 0.55 0.55; 0 0 0];
for c = 1:2
    [~,ix] = min(abs(xAxis - cutX(c)));
    u = gU(:,ix); inChan = chanGrid(:,ix); inBed = bedGrid(:,ix); fl = rI.floorU(ix);
    uSlp = u; uSlp(~(inChan & ~inBed)) = NaN; uBed = u; uBed(~inBed) = NaN; uOut = u; uOut(inChan) = NaN;
    plot(ax,yAxis,uOut,'-','Color',cutCol(c,:),'LineWidth',0.6);
    plot(ax,yAxis,uSlp,'--','Color',regCol(2,:),'LineWidth',1.4);
    plot(ax,yAxis,uBed,'-','Color',regCol(1,:),'LineWidth',2.4);
    yBed = yAxis(inBed);
    plot(ax,[min(yBed) max(yBed)],(fl+S.depthDelta)*[1 1],':','Color',cutCol(c,:),'LineWidth',0.8);
    [~,iFl] = min(u + 1e3*~inChan);
    plot(ax,yAxis(iFl),fl,'o','MarkerSize',4,'MarkerEdgeColor','k','MarkerFaceColor',cutCol(c,:));
    if c == 1, hAl = 'right'; dx = 0.03; else, hAl = 'center'; dx = 0; end   % A のラベルは B の点に重ならないよう左へ寄せる
    text(ax,yAxis(iFl)+dx,fl-0.1,sprintf('%s: floor %.2f',cutName{c},fl),'FontSize',fontPt,'VerticalAlignment','top','HorizontalAlignment',hAl);
end
text(ax,-0.3,-1.35,{'dotted:','floor + 0.75'},'FontSize',fontPt-1,'Color',gray);
set(ax,'FontSize',fontPt); xlim(ax,[-1 0.1]); ylim(ax,[-2.0 0.4]); box(ax,'on');
xlabel(ax,'x_2   (A: x_1 = -0.6, B: x_1 = 0.6)'); ylabel(ax,'U'); hold(ax,'off')
title(ax,{'(b) cross sections: bed (thick) = within','0.75 of the local floor, slp (dashed)'},'FontWeight','normal','FontSize',fontPt);

%% (c) 河道に沿った縦断
ax = nexttile(tl); hold(ax,'on')
yyaxis(ax,'left');
plot(ax,xAxis,rI.floorU,'-','Color',regCol(1,:),'LineWidth',1.6);
ylabel(ax,'U at the channel floor'); ax.YColor = regCol(1,:); ylim(ax,[-2.1 -0.6]);
for c = 1:2
    [~,ix] = min(abs(xAxis - cutX(c)));
    plot(ax,cutX(c),rI.floorU(ix),'o','MarkerSize',4,'MarkerEdgeColor','k','MarkerFaceColor',cutCol(c,:));
    text(ax,cutX(c),rI.floorU(ix)+0.12,cutName{c},'HorizontalAlignment','center','FontSize',fontPt,'FontWeight','bold','Color','k');
end
text(ax,0.0,-1.15,{'channel slope 0.3:','in U only'},'HorizontalAlignment','center','FontSize',fontPt-1,'Color',regCol(1,:));
yyaxis(ax,'right');
plot(ax,[-1 1],[4 4],'-','Color','k','LineWidth',1.2);
plot(ax,[-1 1],[0.8 0.8],'--','Color','k','LineWidth',1.0);
text(ax,0.95,4,'true \kappa in river: 4','HorizontalAlignment','right','VerticalAlignment','bottom','FontSize',fontPt-1);
text(ax,-0.95,0.8,'outside: 0.8','HorizontalAlignment','left','VerticalAlignment','bottom','FontSize',fontPt-1);
ylabel(ax,'true mobility \kappa'); ax.YColor = 'k'; ylim(ax,[0 5]);
set(ax,'FontSize',fontPt); xlim(ax,[-1 1]); box(ax,'on'); xlabel(ax,'x_1 (downstream \rightarrow)'); hold(ax,'off')
title(ax,{'(c) along the channel: U descends,','the true mobility does not'},'FontWeight','normal','FontSize',fontPt);

saveFig(fig,'terms');
fprintf('illus_terms：河川の辺 %d 本，河岸の辺 %d 本，断面 A/B の河道底 %s\n',nnz(river),nnz(banks), ...
    mat2str(round(interp1(xAxis,rI.floorU,cutX),2)));
