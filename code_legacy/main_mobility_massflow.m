%MAIN_MOBILITY_MASSFLOW 水量（質量）の時間発展と流域ごとの水量の時系列を可視化する（補助図）
%
%   信号 f の発展 f(t) = e^{-tL} f0 に対し，水量 p = Pi f はマスター方程式 dp/dt = -L^T p に従う
%   （L^T = Pi L Pi^{-1}，原稿 3.3 節）．降雨 p0 を与えて p(t) = Pi e^{-tL} Pi^{-1} p0 を描くと，
%   水が窪地に集まり，河道を流下（右へ）して最深部に溜まる様子が見える．
%     上段：一様な降雨（全点に等量），下段：河道上流の局所的な降雨（Gauss 山）
%     各列：t = 0, 1, 5, 20, 36 の水量（点の大きさ ∝ sqrt(p)，色 = log10 p）
%     右端：流域ごとの水量 P_b(t) = sum_{x in A_b} p(t)(x) と，河道の上流側（x < 0）／下流側（x >= 0）の水量．
%           実線：真の kappa，破線：kappa = 1
%
%   参考: main_mobility_estimation, main_mobility_evolution

clear
close all
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'mobility_estimation.mat'));
pts = S.pts; uval = S.uval; lab = S.lab; T = S.T; k = S.numNeighbors;
basinInfo = S.basinInfo; B = basinInfo.numBasin; N = size(pts,1);
[gridX,gridY] = meshgrid(linspace(-1,1,200),linspace(-1,1,200));
gridU = fcn_terrainpotential(gridX,gridY,S.chanSlope);

gTrue = fcn_fieldgft(pts,uval,T,k,[],S.MedgeTrue);
gNom  = fcn_fieldgft(pts,uval,T,k,[]);
% p(t) = Pi V e^{-Lambda t} V^T p0  （f0 = Pi^{-1} p0，f(t) = V e^{-Lambda t} V^T Pi f0）
massT = @(g,p0,t) g.gibbsPi(:).*(g.basis*(exp(-g.eigVal(:)*t).*(g.basis.'*p0)));
yc = -0.64 + 0.12*sin(3.0*(-0.6));
p0List = {ones(N,1)/N, exp(-((pts(:,1)+0.6).^2 + (pts(:,2)-yc).^2)/(2*0.15^2))};
p0List{2} = p0List{2}/sum(p0List{2});
rowName = {'uniform rain','rain upstream'};
tShow = [0 1 5 20 36]; tLine = [0 logspace(-1,log10(120),120)];
basinOf = S.regionInfo.basinOf(lab).';                       % 領域 → 流域
chanUp = (basinOf==S.chanBasin) & pts(:,1)<0; chanDn = (basinOf==S.chanBasin) & pts(:,1)>=0;
wells = setdiff(1:B,S.chanBasin);
groups = [{chanUp,chanDn}, arrayfun(@(b) basinOf==b,wells,'UniformOutput',false)];
groupName = [{'channel $x<0$','channel $x\ge0$'}, arrayfun(@(b) sprintf('well %d',b),wells,'UniformOutput',false)];
groupCol = [0.1 0.1 0.1; 0.5 0.5 0.5; 0.180 0.459 0.714; 0.773 0.353 0.067; 0.329 0.510 0.208];
groupLS  = {'-','--',':','-.','-'};   % 白黒でも区別できるよう線種も変える

fontPt = 9; sq = 2.4; gap = 0.15; xL = 1.5; yB = 0.6; nC = numel(tShow); wTS = 5.0; gTS = 2.3;   % gTS：地図と時系列の間（色見本と目盛の分）
fig = figure('Color','w','Units','centimeters','Position',[1 1 xL+nC*(sq+gap)+gTS+wTS+0.3 yB+2*(sq+gap)+0.3]);
cmap = interp1(linspace(0,1,4),[0.10 0.25 0.50; 0.329 0.510 0.208; 0.90 0.62 0.25; 1 1 1],linspace(0,1,256));
for r = 1:2
    p0 = p0List{r};
    for c = 1:nC
        ax = axes(fig,'Units','centimeters','Position',[xL+(c-1)*(sq+gap) yB+(2-r)*(sq+gap) sq sq]);
        p = massT(gTrue,p0,tShow(c)); p = max(p,1e-12);
        contour(ax,gridX,gridY,gridU,12,'LineColor',[0.75 0.75 0.75],'LineWidth',0.25)
        hold(ax,'on')
        contour(ax,basinInfo.gridX,basinInfo.gridY,basinInfo.label,0.5:1:(B-0.5),'LineColor','k','LineWidth',0.6)
        scatter(ax,pts(:,1),pts(:,2),4+400*sqrt(p),log10(p),'filled','MarkerEdgeColor',[0.3 0.3 0.3],'LineWidth',0.2)
        hold(ax,'off')
        colormap(ax,cmap); caxis(ax,[-6 0])
        axis(ax,'image'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); set(ax,'XTick',[],'YTick',[],'Box','on','Layer','top')
        if r == 1, title(ax,sprintf('$t=%g$',tShow(c)),'Interpreter','latex','FontWeight','normal'); end
        if c == 1, ylabel(ax,rowName{r},'Interpreter','latex'); end
        axMapLast = ax;
    end
    % 流域ごとの水量の時系列
    ax = axes(fig,'Units','centimeters','Position',[xL+nC*(sq+gap)+gTS yB+(2-r)*(sq+gap) wTS sq]);
    hold(ax,'on')
    for ig = 1:numel(groups)
        Pt = zeros(size(tLine)); Pn = Pt;
        for j = 1:numel(tLine), p = massT(gTrue,p0,tLine(j)); Pt(j) = sum(p(groups{ig})); p = massT(gNom,p0,tLine(j)); Pn(j) = sum(p(groups{ig})); end
        hl(ig) = plot(ax,tLine,Pt,groupLS{ig},'Color',groupCol(ig,:),'LineWidth',1.2);
        plot(ax,tLine,Pn,groupLS{ig},'Color',0.45*groupCol(ig,:)+0.55,'LineWidth',0.8)
    end
    hold(ax,'off')
    set(ax,'XScale','log','YScale','log','Box','on'); xlim(ax,[0.1 120]); ylim(ax,[1e-4 1.1]); grid(ax,'on')
    set(ax,'XTick',[0.1 1 10 100],'YTick',[1e-4 1e-2 1])
    if r == 2, xlabel(ax,'$t$','Interpreter','latex'); else, set(ax,'XTickLabel',[]); end
    ylabel(ax,'water','Interpreter','latex')
    if r == 2   % 下段（上流の降雨）は窪地の曲線が範囲外なので下半分が空く
        lg = legend(ax,hl,groupName,'Interpreter','latex','Location','southwest','NumColumns',2);
        lg.Box = 'on'; lg.EdgeColor = [0.85 0.85 0.85]; lg.ItemTokenSize = [8 6];
    end
end
% 色見本は最後の地図パネル（ax は時系列の軸なので，地図軸を保持しておく）
cb = colorbar(axMapLast,'Units','centimeters','Position',[xL+nC*(sq+gap)+0.05 yB 0.2 2*(sq+gap)-gap]);
cb.Label.String = ''; title(cb,'$\log_{10}p$','Interpreter','latex');
set(findall(fig,'-property','FontSize'),'FontSize',fontPt)
exportgraphics(fig,fullfile(resultDir,'fig_mobility_massflow.png'),'Resolution',200,'BackgroundColor','white')
exportgraphics(fig,fullfile(resultDir,'fig_mobility_massflow.pdf'),'ContentType','vector','BackgroundColor','white')
fprintf('図を保存: %s\n',fullfile(resultDir,'fig_mobility_massflow.png'));
