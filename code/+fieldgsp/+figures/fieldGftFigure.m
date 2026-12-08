function outFile = fieldGftFigure(c,outDir,opts)
%FIELDGFTFIGURE Fig. 2 of the paper: (a) spectrum given by the field and the band the observations can resolve, (b) partition determined from the field and the edge parameters, (c) cross-section of the Gibbs ratio (legacy main_field_gft_figure)
%   outFile = fieldGftFigure(c,outDir,opts). c is a MobilityCase. opts.print = true gives the print-friendly version (fills as vector patches,
%   κ_rr as thin mid-tone lines and κ_b as thick black lines, (b) shifted 0.12 cm to the right, the R_bed label inside the frame). opts.name is the output name (default 'fig_field_gft').
arguments
    c
    outDir (1,1) string
    opts.print (1,1) logical = false
    opts.name (1,1) string = "fig_field_gft"
end
printFig = opts.print; if printFig, sfx = '_print'; else, sfx = ''; end
pts = c.pts; lab = c.lab; P = c.numRegion(); basinInfo = c.partition.toStruct();
[gridX,gridY] = meshgrid(linspace(-1,1,300),linspace(-1,1,300));
gNom = c.gftNom; gTrue = c.gftTrue;
dt = c.setup.dtList(1); tJ = dt*c.setup.numTime; kk = 1:12;
msipOrange = [0.773 0.353 0.067];

fontPt = 9;
fig = figure('Color','w','Units','centimeters','Position',[2 2 8.25 3.7],'Visible','off');
yB = 1.2; sq = 2.0;
ax1 = axes(fig,'Units','centimeters','Position',[1.05 yB 1.40 sq]);
ax2 = axes(fig,'Units','centimeters','Position',[2.85 yB sq sq]);
ax2s = axes(fig,'Units','centimeters','Position',[4.92 yB 0.85 sq]);
if printFig, set(ax2,'Position',[2.97 yB sq sq]); set(ax2s,'Position',[5.04 yB 0.85 sq]); end
ax3 = axes(fig,'Units','centimeters','Position',[6.52 yB 1.46 sq]);
pan = @(ax,str) text(ax,0.5,-0.26,str,'Units','normalized','HorizontalAlignment','center', ...
    'VerticalAlignment','top','Interpreter','latex');

%% (a) Spectrum and the observation window
fill(ax1,[0.5 12.5 12.5 0.5],[1/tJ 1/tJ 1/dt 1/dt],[0.90 0.93 0.97],'EdgeColor','none')
hold(ax1,'on')
plot(ax1,kk,max(gNom.eigVal(kk+1),1e-3),'o','Color',[0.45 0.45 0.45],'MarkerSize',3.5,'LineWidth',0.8);
plot(ax1,kk,max(gTrue.eigVal(kk+1),1e-3),'o','Color',msipOrange,'MarkerSize',3.5,'MarkerFaceColor',msipOrange);
hold(ax1,'off')
set(ax1,'YScale','log','Box','on','XLim',[0.5 12.5],'YLim',[1e-2 2e2], ...
    'XTick',[1 4 8 12],'YTick',[1e-2 1 1e2],'XTickLabelRotation',0)
ylabel(ax1,'$\lambda_k$','Interpreter','latex')
text(ax1,0.05,0.95,'resolved','Units','normalized','FontSize',fontPt,'Interpreter','latex','VerticalAlignment','top')
pan(ax1,'(a) spectrum')

%% (b) Partition and edge parameters
parCol = [0.10 0.10 0.10; 0.45 0.45 0.45; 0.180 0.459 0.714; 0.773 0.353 0.067; 0.329 0.510 0.208];
rg = c.regions.regionGrid; rgb = ones([size(rg) 3]);
gLev = [0.97 0.90 0.83 0.76 0.69];
for r = 1:P
    m = rg == r; hue = parCol(r,:) - mean(parCol(r,:));
    lightC = min(max(gLev(r) + 0.10*hue,0),1);
    for ch = 1:3, cc = rgb(:,:,ch); cc(m) = lightC(ch); rgb(:,:,ch) = cc; end
end
riverFill = [0.68 0.82 0.95];
m = rg == 1; for ch = 1:3, cc = rgb(:,:,ch); cc(m) = riverFill(ch); rgb(:,:,ch) = cc; end
if printFig
    fillC = zeros(P,3);
    for r = 1:P, m = rg == r; q = find(m,1); fillC(r,:) = [rgb(q) rgb(q+numel(rg)) rgb(q+2*numel(rg))]; end
    contourf(ax2,basinInfo.gridX,basinInfo.gridY,double(rg),0.5:1:(P+0.5),'LineStyle','none')
    colormap(ax2,fillC); clim(ax2,[0.5 P+0.5])
else
    image(ax2,'XData',[-1 1],'YData',[-1 1],'CData',rgb)
end
hold(ax2,'on')
contour(ax2,basinInfo.gridX,basinInfo.gridY,double(rg),0.5:1:(P-0.5),'LineColor',[0.35 0.35 0.35],'LineWidth',0.5)
contour(ax2,basinInfo.gridX,basinInfo.gridY,double(rg==1),[0.5 0.5],'LineColor','k','LineWidth',1.2)

mi = c.mi; mj = c.mj; up = mi < mj; ei = mi(up); ej = mj(up);
li = lab(ei); lj = lab(ej);
isBank = xor(li==1,lj==1); isIn = (li == lj); isBtw = ~isBank & ~isIn;
mid = [(pts(ei,1)+pts(ej,1))/2 (pts(ei,2)+pts(ej,2))/2];
len = hypot(pts(ei,1)-pts(ej,1),pts(ei,2)-pts(ej,2));
gxv = basinInfo.gridX(1,:); gyv = basinInfo.gridY(:,1);
labAt = @(x,y) rg(sub2ind(size(rg), ...
    min(max(round(interp1(gyv,1:numel(gyv),y,'nearest','extrap')),1),size(rg,1)), ...
    min(max(round(interp1(gxv,1:numel(gxv),x,'nearest','extrap')),1),size(rg,2))));
midLab = arrayfun(@(q) labAt(mid(q,1),mid(q,2)),(1:numel(ei)).');
pick = @(m,tgt) pickEdge(m & len > 0.10 & len < 0.40,mid,tgt);
eSel = [pick(isIn & midLab == li,[-0.20 -0.32]) pick(isBtw,[0.05 0.30]) pick(isBank,[0.55 -0.55])];
colE = {[0.10 0.30 0.60],[0.20 0.55 0.28],[0.78 0.20 0.08]};
styE = {{'-',colE{1},1.0},{'--',colE{2},1.2},{'-',colE{3},1.8}};
if printFig
    colE = {[0.42 0.52 0.66],[0.20 0.55 0.28],[0 0 0]};
    styE = {{'-',colE{1},0.9},{'--',colE{2},1.2},{'-',colE{3},1.8}};
end
for q = 1:3
    e = eSel(q); st = styE{q};
    if q == 2
        pA = pts(ei(e),:); pB = pts(ej(e),:); d = pB - pA;
        plot(ax2,pA(1)+[0 0.35]*d(1),pA(2)+[0 0.35]*d(2),'-','Color',st{2},'LineWidth',st{3})
        plot(ax2,pA(1)+[0.65 1]*d(1),pA(2)+[0.65 1]*d(2),'-','Color',st{2},'LineWidth',st{3})
    else
        plot(ax2,[pts(ei(e),1) pts(ej(e),1)],[pts(ei(e),2) pts(ej(e),2)],st{1},'Color',st{2},'LineWidth',st{3})
    end
    plot(ax2,[pts(ei(e),1) pts(ej(e),1)],[pts(ei(e),2) pts(ej(e),2)],'o','MarkerSize',2.6, ...
        'MarkerFaceColor','k','MarkerEdgeColor','k','LineWidth',0.3)
end
regName = {'bed','slp','w2','w3','w4'};
for r = 1:P
    mR = rg == r; q = [mean(basinInfo.gridX(mR)) mean(basinInfo.gridY(mR))];
    if r == 1, q = [-0.60 -0.82]; elseif r == 2, q = [-0.55 -0.30]; end
    if printFig && r == 1, q = [-0.60 -0.74]; end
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

rowY = [0.70 0.43 0.16]; xa = 0.04; xb = 0.44;
text(ax2s,0.02,0.93,'edges','FontSize',fontPt,'VerticalAlignment','middle')
lw = [1.0 1.2 1.8]; col = colE;
if printFig, lw = [0.9 1.2 1.8]; end
lbl = {'$\kappa_{rr}$','$\kappa_{rr''}$','$\kappa_b$'};
hold(ax2s,'on')
for q = 1:3
    if q == 2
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
%% (c) Cross-section of the Gibbs ratio
xCut = -0.44; yy = linspace(-1,1,400).';
uCut = c.field.value(xCut*ones(size(yy)),yy);
[uRiv,iRiv] = min(uCut);
mWell = yy > 0.0 & yy < 0.6; uw = uCut; uw(~mWell) = inf; [uWell,iWell] = min(uw);
plot(ax3,yy,uCut,'-','Color',[0.25 0.25 0.25],'LineWidth',1)
hold(ax3,'on')
plot(ax3,yy(iRiv),uRiv,'o','MarkerSize',4.5,'MarkerFaceColor','k','MarkerEdgeColor','k','LineWidth',0.4)
plot(ax3,yy(iWell),uWell,'s','MarkerSize',5,'MarkerFaceColor',[0.95 0.95 0.95],'MarkerEdgeColor','k','LineWidth',0.7)
plot(ax3,[yy(iWell) yy(iWell)],[uRiv uWell],'-','Color',[0.55 0.55 0.55],'LineWidth',0.6)
plot(ax3,[yy(iRiv) yy(iWell)],[uRiv uRiv],':','Color',[0.55 0.55 0.55],'LineWidth',0.6)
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
if ~isfolder(outDir), mkdir(outDir), end
outFile = fullfile(outDir,[char(opts.name) sfx '.pdf']);
exportgraphics(fig,outFile,'ContentType','vector','BackgroundColor','white')
exportgraphics(fig,fullfile(outDir,[char(opts.name) sfx '.png']),'Resolution',300,'BackgroundColor','white')
close(fig)
end

function e = pickEdge(mask,mid,tgt)
%PICKEDGE Return the edge satisfying mask whose midpoint is nearest to tgt
idx = find(mask);
[~,q] = min(hypot(mid(idx,1)-tgt(1),mid(idx,2)-tgt(2)));
e = idx(q);
end
