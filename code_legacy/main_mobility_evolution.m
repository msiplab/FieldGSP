%MAIN_MOBILITY_EVOLUTION 励振 f0 の時間発展 f(t) = e^{-tL(kappa)} f0 を地形上に可視化する（補助図）
%
%   main_mobility_estimation の設定（傾斜河道，N = 100，真の kappa = (4, 1, 0.5, 0.7)，T = 0.07）で，
%   二つの励振（一様乱数，河道上流の Gauss 山）の時間発展を，真の移動度と公称 kappa = 1 で並べる．
%   各点の値を色で示し（共通の色範囲 [0, 1]），U の等高線と流域境界を重ねる．
%   行：真 kappa／一様，公称 kappa = 1／一様，真 kappa／Gauss，公称／Gauss．列：t = 0, 1, 5, 20, 36（dt = 0.5 の記録内）
%
%   参考: main_mobility_estimation, main_mobility_figure

clear
close all
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'mobility_estimation.mat'));
pts = S.pts; uval = S.uval; lab = S.lab; T = S.T; k = S.numNeighbors;
basinInfo = S.basinInfo; B = basinInfo.numBasin;
[gridX,gridY] = meshgrid(linspace(-1,1,200),linspace(-1,1,200));
gridU = fcn_terrainpotential(gridX,gridY,S.chanSlope);

gTrue = fcn_fieldgft(pts,uval,T,k,[],S.MedgeTrue);
gNom  = fcn_fieldgft(pts,uval,T,k,[]);
traj = @(g,f0,t) g.basis*(exp(-g.eigVal(:)*t).*(g.basis.'*(g.gibbsPi(:).*f0)));
tShow = [0 1 5 20 36];
rows = {gTrue,S.f0{1},'true $\kappa$, uniform'; gNom,S.f0{1},'$\kappa=1$, uniform'; ...
        gTrue,S.f0{2},'true $\kappa$, Gaussian'; gNom,S.f0{2},'$\kappa=1$, Gaussian'};
setName = string({S.sets.name}); idxField = S.sets(startsWith(setName,"field")).idx;

fontPt = 9;
nR = size(rows,1); nC = numel(tShow); sq = 2.4; gap = 0.15; xL = 1.6; yB = 0.55;
fig = figure('Color','w','Units','centimeters','Position',[1 1 xL+nC*(sq+gap)+1.0 yB+nR*(sq+gap)+0.2]);
cmap = interp1(linspace(0,1,4),[0.10 0.25 0.50; 0.329 0.510 0.208; 0.90 0.62 0.25; 1 1 1],linspace(0,1,256));
for r = 1:nR
    g = rows{r,1}; f0 = rows{r,2};
    for c = 1:nC
        ax = axes(fig,'Units','centimeters','Position',[xL+(c-1)*(sq+gap) yB+(nR-r)*(sq+gap) sq sq]);
        f = traj(g,f0,tShow(c));
        contour(ax,gridX,gridY,gridU,12,'LineColor',[0.75 0.75 0.75],'LineWidth',0.25)
        hold(ax,'on')
        contour(ax,basinInfo.gridX,basinInfo.gridY,basinInfo.label,0.5:1:(B-0.5),'LineColor','k','LineWidth',0.6)
        scatter(ax,pts(:,1),pts(:,2),22,f,'filled','MarkerEdgeColor',[0.3 0.3 0.3],'LineWidth',0.2)
        plot(ax,pts(idxField,1),pts(idxField,2),'o','MarkerSize',7,'Color','k','LineWidth',0.8)
        hold(ax,'off')
        colormap(ax,cmap); caxis(ax,[0 1])
        axis(ax,'image'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); set(ax,'XTick',[],'YTick',[],'Box','on','Layer','top')
        if r == 1, title(ax,sprintf('$t=%g$',tShow(c)),'Interpreter','latex','FontWeight','normal'); end
        if c == 1, ylabel(ax,rows{r,3},'Interpreter','latex'); end
        text(ax,0.97,0.05,sprintf('$\\langle f\\rangle_\\pi$=%.2f',sum(g.gibbsPi(:).*f)),'Units','normalized', ...
            'HorizontalAlignment','right','Interpreter','latex','FontSize',fontPt,'BackgroundColor','w','Margin',0.5)
    end
end
cb = colorbar(ax,'Units','centimeters','Position',[xL+nC*(sq+gap)+0.1 yB 0.25 nR*(sq+gap)-gap]);
cb.Label.String = '$f(t)(\mathbf{x})$'; cb.Label.Interpreter = 'latex';
set(findall(fig,'-property','FontSize'),'FontSize',fontPt)
exportgraphics(fig,fullfile(resultDir,'fig_mobility_evolution.png'),'Resolution',200,'BackgroundColor','white')
exportgraphics(fig,fullfile(resultDir,'fig_mobility_evolution.pdf'),'ContentType','vector','BackgroundColor','white')
fprintf('図を保存: %s\n',fullfile(resultDir,'fig_mobility_evolution.png'));
