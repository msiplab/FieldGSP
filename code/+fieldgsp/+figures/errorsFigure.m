function outFile = errorsFigure(c,estOut,predOut,outDir,opts)
%ERRORSFIGURE Fig. 4 of the paper: (a) heat map of the sensitivity, (b) dot plot of the error relative to the oracle (legacy main_mobility_figure2)
%   outFile = errorsFigure(c,estOut,predOut,outDir,opts)
%     c        MobilityCase; estOut  output of EstimationExperiment.run (sensByBasin, sensByBasinDt);
%     predOut  output of PredictionExperiment.run (E, methods, useSets, noiseRel)
%     opts.sensDt  Δt of the record for the sensitivity in (a) ([] gives estOut.sensByBasin = Δt 0.5; the final paper uses 0.05)
%     opts.lines   in (b), connect the series of the same observation set with faint lines (the SIP Symposium 2026 version)
%     opts.print   print-friendly: draws the heat map and the color bar as rectangular patches and moves the vertical-axis label to the right
%     opts.name    output name (default 'fig_mobility_errors'; the suffixes _noise/_sens/_lines/_print are appended as in the legacy script)
arguments
    c
    estOut struct
    predOut struct
    outDir (1,1) string
    opts.sensDt double = []
    opts.lines (1,1) logical = false
    opts.print (1,1) logical = false
    opts.name (1,1) string = "fig_mobility_errors"
end
noiseFig = predOut.noiseRel; Pr = predOut; linesFig = opts.lines; printFig = opts.print;
if noiseFig == 0, sfx = ''; else, sfx = sprintf('_noise%g',noiseFig); end
if isempty(opts.sensDt)
    sensBasin = estOut.sensByBasin;
else
    idt = find(abs(c.setup.dtList - opts.sensDt) < 1e-12,1);
    assert(~isempty(idt) && isfield(estOut,'sensByBasinDt'),'no sensitivity for sensDt = %g',opts.sensDt);
    sensBasin = estOut.sensByBasinDt(:,:,idt); sfx = sprintf('%s_sens%g',sfx,opts.sensDt);
end
if linesFig, sfx = [sfx '_lines']; end
if printFig, sfx = [sfx '_print']; end
P = c.numRegion(); numParam = c.numParam();

fontPt = 9;
fig = figure('Color','w','Units','centimeters','Position',[2 2 8.45 3.9],'Visible','off');
yB = 1.45; hA = 2.2;
ax1 = axes(fig,'Units','centimeters','Position',[1.15 yB 2.05 hA]);
ax2 = axes(fig,'Units','centimeters','Position',[5.2 yB 3.0 hA]);
if linesFig, set(ax2,'Position',[5.1 yB 3.0 hA]); end
xA = 1.15; if printFig, xA = 1.35; set(ax1,'Position',[xA yB 2.05 hA]); end
pan = @(ax,str) text(ax,0.5,-0.36,str,'Units','normalized','HorizontalAlignment','center', ...
    'VerticalAlignment','top','Interpreter','latex');

%% (a) Heat map of the sensitivity
Sens = max(sensBasin,1e-8);
cmapSens = interp1(linspace(0,1,4),[1 1 1; 0.78 0.86 0.93; 0.30 0.52 0.74; 0.06 0.17 0.36],linspace(0,1,256));
if printFig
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
    cb = axes(fig,'Units','centimeters','Position',[xA+2.05+0.06 yB 0.15 hA]);
    hold(cb,'on'); nb = 64; ed = linspace(-8,-1,nb+1);
    for q = 1:nb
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
    if linesFig
        cb.TickLabelInterpreter = 'latex'; cb.TickLabels = {'$10^{-8}$','$10^{-4}$','$10^{-1}$'};
    end
end
pan(ax1,'(a) sensitivity to $\kappa_i$')

%% (b) Dot plot of the prediction error
mName = string(Pr.methods);
rows = ["field+kappa_b","field+kappa","field kappa=1","dist.+kappa",sprintf("field modes K=%d",2*P)];
rowLab = {'prop.','unif.\ $\kappa$','$\kappa\equiv1$','dist.','modes'};
if linesFig, rowLab{1} = '\textbf{prop.}'; end
setsShow = ["greedy","random"]; setMk = {'o','s'};
setCol = [0.08 0.28 0.58; 0.90 0.60 0.30];
if noiseFig == 0
    xLim = [1e-12 60]; xTick = [1e-10 1e-5 1];
else
    xLim = [3e-5 6]; xTick = [1e-4 1e-2 1];
end
hold(ax2,'on')
xF = zeros(numel(rows),numel(setsShow)); xP = xF; yR = xF;
for ir = 1:numel(rows)
    y = numel(rows)-ir+1;
    for is = 1:numel(setsShow)
        k = find(startsWith(Pr.useSets,setsShow(is)),1);
        im = find(mName==rows(ir),1);
        ef = Pr.E(k,im,3); ep = Pr.E(k,im,5);
        xF(ir,is) = max(ef,2e-12); xP(ir,is) = max(ep,2e-12); yR(ir,is) = y+0.16*(2*is-3);
    end
end
if linesFig
    for is = 1:numel(setsShow)
        lc = 0.45*setCol(is,:) + 0.55;
        dotline(ax2,xF(:,is),yR(:,is),lc,xLim,[0.4 numel(rows)+0.6])
        plot(ax2,xP(:,is),yR(:,is),'-','Color',lc,'LineWidth',0.5)
    end
end
for ir = 1:numel(rows)
    for is = 1:numel(setsShow)
        plot(ax2,xF(ir,is),yR(ir,is),setMk{is},'MarkerSize',4,'Color',setCol(is,:),'LineWidth',0.9);
        plot(ax2,xP(ir,is),yR(ir,is),setMk{is},'MarkerSize',4,'MarkerFaceColor',setCol(is,:),'MarkerEdgeColor',setCol(is,:));
    end
end
hold(ax2,'off')
set(ax2,'XScale','log','XLim',xLim,'YLim',[0.4 numel(rows)+0.6], ...
    'YTick',1:numel(rows),'YTickLabel',fliplr(rowLab),'TickLabelInterpreter','latex', ...
    'XTick',xTick,'XTickLabelRotation',0,'XGrid','on','Box','on','FontSize',fontPt)
pan(ax2,'(b) error vs.\ oracle ($\leftarrow$)')

set(findall(fig,'-property','FontSize'),'FontSize',fontPt)
set(findall(fig,'Type','text'),'FontSize',fontPt+1)
cb.FontSize = fontPt;
set(ax2,'XTickLabelRotation',0)
if ~isfolder(outDir), mkdir(outDir), end
outFile = fullfile(outDir,[char(opts.name) sfx '.pdf']);
exportgraphics(fig,outFile,'ContentType','vector','BackgroundColor','white')
exportgraphics(fig,fullfile(outDir,[char(opts.name) sfx '.png']),'Resolution',300,'BackgroundColor','white')
close(fig)
end

function dotline(ax,x,y,col,xLim,yLim)
%DOTLINE Draw a polyline on a log x axis with small equally spaced dots (a coarse dotted line). x, y are the vertices of the polyline
u = (log10(x(:))-log10(xLim(1)))/(log10(xLim(2))-log10(xLim(1)));
v = (y(:)-yLim(1))/(yLim(2)-yLim(1));
dSpace = 0.04;
U = []; V = []; carry = 0;
for i = 1:numel(u)-1
    len = hypot(u(i+1)-u(i),v(i+1)-v(i)); if len == 0, continue, end
    t = (carry:dSpace:len)/len; carry = mod(len-carry,dSpace); carry = dSpace-carry; if carry >= dSpace, carry = 0; end
    U = [U; u(i)+t(:)*(u(i+1)-u(i))]; V = [V; v(i)+t(:)*(v(i+1)-v(i))]; %#ok<AGROW>
end
plot(ax,10.^(log10(xLim(1))+U*(log10(xLim(2))-log10(xLim(1)))),yLim(1)+V*(yLim(2)-yLim(1)), ...
    '.','Color',col,'MarkerSize',3)
end
