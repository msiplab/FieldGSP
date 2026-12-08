function outFile = mobilityFigure(c,estOut,predOut,outDir,opts)
%MOBILITYFIGURE Fig. 3 of the paper: (a) field, points and observation set, (b) true edge mobility, (c) error at each time for a new excitation, (d) time evolution of the water mass (legacy main_mobility_figure)
%   outFile = mobilityFigure(c,estOut,predOut,outDir,opts)
%     c        MobilityCase; estOut  output of EstimationExperiment.run (from results, the κ̂ for greedy, uniform excitation, Δt = dtList(1))
%     predOut  output of PredictionExperiment.run (noise 1%; uses tNew, Fnew, piN, f0New, Qall, useSets, methods)
%     opts.print print-friendly (river in black, levee as hand-drawn 3-segment dashes, legend line samples at 9 pt); opts.name output name (default 'fig_mobility_estimation')
arguments
    c
    estOut struct
    predOut struct
    outDir (1,1) string
    opts.print (1,1) logical = false
    opts.name (1,1) string = "fig_mobility_estimation"
end
printFig = opts.print; if printFig, sfx = '_print'; else, sfx = ''; end
pts = c.pts; uval = c.uval; lab = c.lab; T = c.setup.temperature; B = c.numRegion(); K = B;
basinInfo = c.partition.toStruct(); numNodes = size(pts,1); numTime = c.setup.numTime; dt = c.setup.dtList(1);
[gridX,gridY] = meshgrid(linspace(-1,1,300),linspace(-1,1,300));
gridU = c.field.value(gridX,gridY);

msipBlue   = [0.180 0.459 0.714];
msipGreen  = [0.329 0.510 0.208];
msipOrange = [0.773 0.353 0.067];
cmapTerrain = interp1(linspace(0,1,4),[0.10 0.25 0.50; msipGreen; 0.90 0.62 0.25; 1 1 1],linspace(0,1,256));
cmapTerrainLight = 0.55*cmapTerrain + 0.45;
cmapWater = interp1(linspace(0,1,4),[0.93 0.96 1.0; 0.62 0.79 0.93; 0.18 0.46 0.71; 0.03 0.13 0.35],linspace(0,1,256));

idxGreedy = c.observationSet("greedy");
R = estOut.results; resName = string({R.set}); resF0 = string({R.f0}); resDt = [R.dt];
rG = R(startsWith(resName,"greedy") & resF0=="uniform random" & resDt==dt);
kappaHat = rG.kappaHat;

gTrue = c.gftTrue;
Pr = predOut;
tNew = Pr.tNew; Fnew = Pr.Fnew; fluct = Fnew - sum(Pr.piN.*Pr.f0New);
mName = string(Pr.methods);
pick = ["field+kappa_b","field+kappa","field kappa=1",sprintf("field modes K=%d",2*K)];
errT = zeros(numel(pick),numel(tNew));
for im = 1:numel(pick)
    Pm = Pr.Qall{startsWith(Pr.useSets,"greedy")}{mName==pick(im)};
    errT(im,:) = vecnorm(Pm-Fnew,2,1)./vecnorm(fluct,2,1);
end

%% Figure
fontPt = 9;
tSnap = [0 0.5 2 10]; snapSide = 1.5; snapGap = 0.16; ySnap = 0.5;
fig = figure('Color','w','Units','centimeters','Position',[2 2 8.45 3.9+snapSide+ySnap+0.5],'Visible','off');
yB = ySnap+snapSide+1.0;
axPos = [0.5 yB 2.35 2.35; 3.0 yB 2.35 2.35; 6.15 yB 2.2 2.35];
newAx = @(kk) axes(fig,'Units','centimeters','Position',axPos(kk,:));
subcap = @(ax,str) text(ax,0.5,-0.17,str,'Units','normalized','HorizontalAlignment','center', ...
    'VerticalAlignment','top','Interpreter','latex');

% (a) field, points, observation set
ax1 = newAx(1);
contourf(ax1,gridX,gridY,gridU,16,'LineColor',[0.25 0.25 0.25],'LineWidth',0.2)
colormap(ax1,cmapTerrainLight)
hold(ax1,'on')
contour(ax1,basinInfo.gridX,basinInfo.gridY,basinInfo.label,0.5:1:(basinInfo.numBasin-0.5),'LineColor','k','LineWidth',0.8)
contour(ax1,basinInfo.gridX,basinInfo.gridY,double(c.regions.bedGrid),[0.5 0.5],'LineColor','k','LineWidth',0.5,'LineStyle','--')
plot(ax1,pts(:,1),pts(:,2),'.','MarkerSize',3,'Color',[0.1 0.1 0.1])
plot(ax1,pts(idxGreedy,1),pts(idxGreedy,2),'o','MarkerSize',6,'MarkerFaceColor',msipOrange,'MarkerEdgeColor','w','LineWidth',1.1)
plot(ax1,pts(idxGreedy,1),pts(idxGreedy,2),'o','MarkerSize',6,'MarkerFaceColor','none','MarkerEdgeColor','k','LineWidth',0.5)
regName = {'bed','slp','w2','w3','w4'};
gxv = basinInfo.gridX(1,:); gyv = basinInfo.gridY(:,1);
for b = 1:B
    if b == 1
        [~,ic] = min(abs(gxv-0.14)); p = [0.14 mean(gyv(logical(c.regions.bedGrid(:,ic))))+0.02];
    elseif b == 2
        p = [-0.55 -0.30];
    else
        p = c.regions.minPos(b,:) + [0 0.2];
    end
    p = [min(max(p(1),-0.72),0.70) min(max(p(2),-0.82),0.85)];
    text(ax1,p(1),p(2),regName{b},'FontSize',fontPt,'HorizontalAlignment','center', ...
        'BackgroundColor',[1 1 1],'Margin',0.1,'EdgeColor',[0.4 0.4 0.4],'LineWidth',0.3)
end
hold(ax1,'off')
axis(ax1,'image'); xlim(ax1,[-1 1]); ylim(ax1,[-1 1])
set(ax1,'XTick',[-1 0 1],'YTick',[-1 0 1],'Box','on','Layer','top')
subcap(ax1,'(a) $U$, $\mu_N$, $\mathcal{S}$')

% (b) true edge mobility
ax2 = newAx(2);
miE = c.mi; mjE = c.mj; upE = miE < mjE; ei = miE(upE); ej = mjE(upE);
vTrue = full(c.MedgeTrue(sub2ind([numNodes numNodes],ei,ej)));
contour(ax2,gridX,gridY,gridU,12,'LineColor',[0.86 0.86 0.86],'LineWidth',0.25)
hold(ax2,'on')
ordE = [find(vTrue >= 0.5 & vTrue <= 2); find(vTrue < 0.5); find(vTrue > 2)];
styOf = @(v) styleFor(v,printFig);
for e = ordE.'
    [cE,lwE,lsE] = styOf(vTrue(e));
    if printFig && vTrue(e) < 0.5
        plotDashed(ax2,pts(ei(e),:),pts(ej(e),:),cE,lwE)
    else
        plot(ax2,[pts(ei(e),1) pts(ej(e),1)],[pts(ei(e),2) pts(ej(e),2)],lsE,'Color',cE,'LineWidth',lwE)
    end
end
contour(ax2,basinInfo.gridX,basinInfo.gridY,basinInfo.label,0.5:1:(basinInfo.numBasin-0.5),'LineColor','k','LineWidth',0.6)
contour(ax2,basinInfo.gridX,basinInfo.gridY,double(c.regions.bedGrid),[0.5 0.5],'LineColor','w','LineWidth',2.2)
contour(ax2,basinInfo.gridX,basinInfo.gridY,double(c.regions.bedGrid),[0.5 0.5],'LineColor','k','LineWidth',1.1)
patch(ax2,[-1 -0.2 -0.2 -1],[0.34 0.34 1 1],'w','EdgeColor',[0.75 0.75 0.75],'LineWidth',0.3)
ysL = [0.86 0.64 0.42]; vsL = [4 0.8 0.2]; nmL = {'4','0.8','0.2'};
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
set(ax2,'XTick',[-1 0 1],'YTick',[-1 0 1],'XTickLabel',[],'YTickLabel',[],'Box','on','Layer','top')
subcap(ax2,'(b) true $\kappa_{e(m,n)}$')

% (c) prediction error for a new excitation
ax3 = newAx(3);
hold(ax3,'on')
hl(4) = plot(ax3,tNew,errT(4,:),'-.','Color',msipGreen,'LineWidth',1.0);
hl(3) = plot(ax3,tNew,errT(3,:),':','Color',[0.4 0.4 0.4],'LineWidth',1.2);
hl(2) = plot(ax3,tNew,errT(2,:),'--','Color',msipBlue,'LineWidth',1.0);
hl(1) = plot(ax3,tNew,errT(1,:),'-','Color',msipOrange,'LineWidth',1.4);
hold(ax3,'off')
set(ax3,'YScale','log','Box','on'); xlim(ax3,[0 tNew(end)]); set(ax3,'XTick',[0 5 10])
ylim(ax3,[3e-6 10]); set(ax3,'YTick',[1e-4 1e-2 1]); grid(ax3,'on')
lg = legend(ax3,hl,{'$\kappa_{rr}$','$\kappa$','$\kappa=1$','DMD'},'Interpreter','latex','NumColumns',2);
lg.Box = 'on'; lg.EdgeColor = [0.85 0.85 0.85]; lg.ItemTokenSize = [6 6];
if printFig, lg.ItemTokenSize = [14 6]; end
lg.Units = 'centimeters';
subcap(ax3,'(c) error vs.\ $t$')

% (d) time evolution of the water mass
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
if printFig, lg.FontSize = fontPt; lg.ItemTokenSize = [9 6]; end
cbS.Ticks = [-5 -3 -1]; cbS.TickLabels = {'10^{-5}','10^{-3}','10^{-1}'}; cbS.TickLabelInterpreter = 'tex'; cbS.FontSize = fontPt;
lg.Units = 'centimeters'; lg.Position = [axPos(3,1)+0.08 axPos(3,2)+0.05 axPos(3,3)-0.16 0.78];
drawnow
if ~isfolder(outDir), mkdir(outDir), end
outFile = fullfile(outDir,[char(opts.name) sfx '.pdf']);
exportgraphics(fig,outFile,'ContentType','vector','BackgroundColor','white')
exportgraphics(fig,fullfile(outDir,[char(opts.name) sfx '.png']),'Resolution',300,'BackgroundColor','white')
close(fig)
end

function [c,lw,ls] = styleFor(v,printFig)
%STYLEFOR Show the 3 kinds of true edge mobility (river 4 / levee 0.2 / outside the channel 0.8) by line style, width and darkness
if nargin < 2, printFig = 0; end
if v > 2
    c = [0.06 0.24 0.55]; lw = 1.0; ls = '-';
    if printFig, c = [0 0 0]; end
elseif v < 0.5
    c = [0.78 0.25 0.12]; lw = 0.9; ls = '--';
    if printFig, c = [0.45 0.45 0.45]; lw = 1.0; end
else
    c = [0.80 0.84 0.88]; lw = 0.5; ls = '-';
end
end

function plotDashed(ax,pA,pB,c,lw)
%PLOTDASHED Draw the segment pA–pB as a 3-segment dashed line (MATLAB's '--' looks solid on short segments)
seg = [0 0.24; 0.38 0.62; 0.76 1];
for q = 1:size(seg,1)
    plot(ax,pA(1)+seg(q,:)*(pB(1)-pA(1)),pA(2)+seg(q,:)*(pB(2)-pA(2)),'-','Color',c,'LineWidth',lw)
end
end
