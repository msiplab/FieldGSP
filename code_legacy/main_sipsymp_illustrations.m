%MAIN_SIPSYMP_ILLUSTRATIONS 補足資料の挿絵：手順 (a)〜(e) を順に絵にする（信号処理シンポジウム 2026 予稿の補助資料用，2026-11-04）
%
%   results/mobility_estimation.mat と mobility_prediction_dt0.05_noise0.01.mat を読み，
%   手順 (a)〜(e) を順に絵にする．原稿の図は変えない（別名 illus_*.{png,pdf} で出す）．
%     illus_terrain      : (a) 場 U の鳥瞰，(b) 等高線と集水域・領域（bed, slp, w2--w4），(c) N 点と k 近傍グラフ
%     illus_crosssection : (a) x = 0.24 の断面の U（河道・斜面・窪地 w3，障壁 ΔU），(b) 同じ断面のギブス密度 e^{-U/T}
%     illus_mobility     : (a) 真の辺移動度（河川 4，堤防 0.2，河道外 0.8），(b) 推定モデルの各パラメータが担う辺（N_i）
%     illus_observation  : (a) 観測集合（貪欲法 ○，無作為 □），(b) 貪欲法の 5 点での観測 f(t_j)（一様な初期状態）
%     illus_objective    : 残差ノルムの地形（log κ_bed × log κ_b，他は真値）：κ_bed は鋭く，κ_b は平ら
%     illus_sensitivity  : (a) 感度の熱地図（図 4(a) と同じ量，数値つき），(b) 河床の最深頂点から見たギブス比 π(R)/π_n
%     illus_prediction   : 新しい初期状態（山状）の f(t) の時刻ごとの地図：オラクル／提案法／κ ≡ 1
%   ラベルは英語（MATLAB の日本語フォント埋め込みを避ける）．補助資料は画面で読むのでカラー（領域ごとに色相を変え，
%   値は parula／turbo）．線種・マーカーも併用し，白黒でも区別はつく．
%
%   参考: main_mobility_estimation, main_mobility_prediction, main_mobility_figure, main_mobility_figure2

clear
close all
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'mobility_estimation.mat'));
Pr = load(fullfile(resultDir,'mobility_prediction_dt0.05_noise0.01.mat'));
pts = S.pts; uval = S.uval; lab = S.lab; T = S.T; k = S.numNeighbors; P = S.P; N = S.numNodes;
mi = S.mi; mj = S.mj; bI = S.basinInfo; rI = S.regionInfo;
regName = {'bed','slp','w2','w3','w4'}; parName = {'\kappa_{bed}','\kappa_{slp}','\kappa_{w2}','\kappa_{w3}','\kappa_{w4}','\kappa_b'};
chebCoef = fcn_chebcoef2d(@(x,y) fcn_terrainpotential(x,y,S.chanSlope),64);
gX = bI.gridX; gY = bI.gridY; gU = fcn_chebval2d(chebCoef,gX,gY);
fontPt = 9;
regCol = [0.12 0.47 0.71; 0.17 0.63 0.17; 0.84 0.15 0.16; 0.58 0.40 0.74; 1.00 0.50 0.05];   % 領域の色（bed 青，slp 緑，w2 赤，w3 紫，w4 橙）
regLight = 0.45*regCol + 0.55;                   % 塗りつぶし用の淡い版
red = [0.85 0.10 0.10]; green = [0.20 0.65 0.30];
blue = [0.18 0.46 0.71]; orange = [0.77 0.35 0.07];
eOnce = mi < mj;                                  % 辺は片向きだけ描く
saveFig = @(fig,name) cellfun(@(ext,opt) exportgraphics(fig,fullfile(resultDir,['illus_' name ext]),opt{:}), ...
    {'.png','.pdf'},{{'Resolution',200,'BackgroundColor','white'},{'ContentType','vector','BackgroundColor','white'}});
regionGrid = rI.regionGrid;

%% 1. 場 → 集水域・領域 → 点とグラフ
fig = figure('Color','w','Units','centimeters','Position',[1 1 17 6]);
tl = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
ax = nexttile(tl); surf(ax,gX(1:2:end,1:2:end),gY(1:2:end,1:2:end),gU(1:2:end,1:2:end),'EdgeColor','none','FaceColor','interp'); colormap(ax,'turbo');
view(ax,-35,45); axis(ax,'tight'); set(ax,'FontSize',fontPt); xlabel(ax,'x_1'); ylabel(ax,'x_2'); zlabel(ax,'U');
title(ax,{'(a) potential U:','slope, channel, three wells'},'FontWeight','normal','FontSize',fontPt);
ax = nexttile(tl); hold(ax,'on')
imagesc(ax,gX(1,:),gY(:,1),regionGrid); colormap(ax,regLight); clim(ax,[1 P]);
contour(ax,gX,gY,gU,12,'LineColor',[0.3 0.3 0.3],'LineWidth',0.3);
contour(ax,gX,gY,double(bI.label),'LevelList',(1:bI.numBasin)+0.5,'LineColor','k','LineWidth',1.0);
contour(ax,gX,gY,double(regionGrid==1),'LevelList',0.5,'LineColor','k','LineWidth',1.0,'LineStyle','--');
labPos = [0.55 -0.86; 0.3 -0.3; rI.minPos(3,:)+[0 0.12]; rI.minPos(4,:)+[0 0.12]; rI.minPos(5,:)+[0 0.12]];   % bed は河道の下流側，slp は斜面の中ほどに置く
for r = 1:P, text(ax,labPos(r,1),labPos(r,2),regName{r},'HorizontalAlignment','center','FontSize',fontPt,'BackgroundColor','w','Margin',1); end
axis(ax,'image'); set(ax,'YDir','normal','FontSize',fontPt,'XTick',-1:1,'YTick',-1:1); hold(ax,'off')
title(ax,{'(b) basins (solid), regions (shade),','bed (dashed)'},'FontWeight','normal','FontSize',fontPt);
ax = nexttile(tl); hold(ax,'on')
contour(ax,gX,gY,gU,12,'LineColor',[0.75 0.75 0.75],'LineWidth',0.3);
plot(ax,[pts(mi(eOnce),1) pts(mj(eOnce),1)].',[pts(mi(eOnce),2) pts(mj(eOnce),2)].','-','Color',[0.55 0.55 0.55],'LineWidth',0.4);
scatter(ax,pts(:,1),pts(:,2),16,uval,'filled','MarkerEdgeColor','k','LineWidth',0.3); colormap(ax,'turbo');
axis(ax,'image'); set(ax,'FontSize',fontPt,'XTick',-1:1,'YTick',-1:1); hold(ax,'off')
title(ax,{sprintf('(c) N = %d points, k = %d neighbors',N,k),'(color = U, blue = low)'},'FontWeight','normal','FontSize',fontPt);
saveFig(fig,'terrain');

%% 2. 断面：U と e^{-U/T}
x1c = 0.24; y1 = linspace(-1,1,801).'; u1 = fcn_chebval2d(chebCoef,x1c*ones(size(y1)),y1);
fig = figure('Color','w','Units','centimeters','Position',[1 1 17 6]);
tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
ax = nexttile(tl); hold(ax,'on'); plot(ax,y1,u1,'-','Color',blue,'LineWidth',1.4);
[uCh,iCh] = min(u1(y1<0)); [uW3,iW3] = min(u1(y1>0)); yW3 = y1(y1>0); yW3 = yW3(iW3); yCh = y1(y1<0); yCh = yCh(iCh);
mask = y1>yCh & y1<yW3; [uSad,iSad] = max(u1(mask)); ySeg = y1(mask); ySad = ySeg(iSad);
plot(ax,yCh,uCh,'o','Color',regCol(1,:),'MarkerFaceColor',regCol(1,:)); plot(ax,yW3,uW3,'o','Color',regCol(4,:),'MarkerFaceColor',regCol(4,:)); plot(ax,ySad,uSad,'ks','MarkerFaceColor','w');
plot(ax,[yW3 yW3],[uW3 uSad],'k:','LineWidth',0.8); text(ax,yW3+0.03,(uW3+uSad)/2,sprintf('barrier %.2f',uSad-uW3),'FontSize',fontPt);
plot(ax,[yCh yCh]+0.05,[uCh uW3],'k--','LineWidth',0.8); text(ax,yCh+0.08,(uCh+uW3)/2,sprintf('\\DeltaU = %.2f (\\approx %.0fT)',uW3-uCh,(uW3-uCh)/T),'FontSize',fontPt);
text(ax,yCh+0.1,uCh,' channel bed','HorizontalAlignment','left','FontSize',fontPt); text(ax,yW3,uW3-0.14,'well w3','HorizontalAlignment','center','FontSize',fontPt);
text(ax,ySad,uSad+0.1,'saddle','HorizontalAlignment','center','FontSize',fontPt);
set(ax,'FontSize',fontPt); xlabel(ax,'x_2 (cut at x_1 = 0.24)'); ylabel(ax,'U'); ylim(ax,[min(u1)-0.3 max(u1)+0.25]); hold(ax,'off')
title(ax,'(a) profile of U: a well is "higher" than the channel','FontWeight','normal','FontSize',fontPt);
ax = nexttile(tl); semilogy(ax,y1,exp(-(u1-min(u1))/T),'-','Color',red,'LineWidth',1.4); set(ax,'FontSize',fontPt,'YTick',10.^(-15:5:0)); grid(ax,'on')
xlabel(ax,'x_2 (same cut)'); ylabel(ax,'\pi \propto e^{-U/T} (relative)'); ylim(ax,[1e-16 2]);
title(ax,{sprintf('(b) Gibbs density, T = %.2f:',T),sprintf('w3 / bed = e^{-\\DeltaU/T} \\approx %.0e',exp(-(uW3-uCh)/T))},'FontWeight','normal','FontSize',fontPt);
saveFig(fig,'crosssection');

%% 3. 真の移動度と，推定モデルのパラメータが担う辺
medTrue = full(S.MedgeTrue(sub2ind([N N],mi,mj)));
fig = figure('Color','w','Units','centimeters','Position',[1 1 18 7.5]);
tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
ax = nexttile(tl); hold(ax,'on'); contour(ax,gX,gY,gU,12,'LineColor',[0.85 0.85 0.85],'LineWidth',0.3);
cls = {abs(medTrue-0.8)<1e-9, abs(medTrue-0.2)<1e-9, abs(medTrue-4)<1e-9};
sty = {{'-','Color',0.5*green+0.5,'LineWidth',0.6},{'--','Color',red,'LineWidth',1.0},{'-','Color',blue,'LineWidth',1.8}};
lbl = {'land 0.8','banks (levee) 0.2','river 4'};
h = gobjects(1,3);
for c = 1:3
    m = cls{c} & eOnce; hh = plot(ax,[pts(mi(m),1) pts(mj(m),1)].',[pts(mi(m),2) pts(mj(m),2)].',sty{c}{:}); h(c) = hh(1);
end
plot(ax,pts(:,1),pts(:,2),'k.','MarkerSize',5); axis(ax,'image'); set(ax,'FontSize',fontPt,'XTick',-1:1,'YTick',-1:1);
legend(ax,h,lbl,'Location','northwest','FontSize',fontPt-1); hold(ax,'off')
title(ax,{'(a) true edge mobility \kappa_{e(m,n)}','(set by hand, not by U)'},'FontWeight','normal','FontSize',fontPt);
ax = nexttile(tl); hold(ax,'on'); contour(ax,gX,gY,gU,12,'LineColor',[0.85 0.85 0.85],'LineWidth',0.3);
li = lab(mi); lj = lab(mj); isBank = xor(li==1,lj==1); isSame = li==lj; isHarm = ~isBank & ~isSame;
pCol = regCol;
h = gobjects(1,P+2);
for r = 1:P
    m = isSame & li==r & eOnce; hh = plot(ax,[pts(mi(m),1) pts(mj(m),1)].',[pts(mi(m),2) pts(mj(m),2)].','-','Color',pCol(r,:),'LineWidth',0.9); h(r) = hh(1);
end
m = isBank & eOnce; hh = plot(ax,[pts(mi(m),1) pts(mj(m),1)].',[pts(mi(m),2) pts(mj(m),2)].','--','Color',red,'LineWidth',1.2); h(P+1) = hh(1);
m = isHarm & eOnce; hh = plot(ax,[pts(mi(m),1) pts(mj(m),1)].',[pts(mi(m),2) pts(mj(m),2)].',':','Color',[0.4 0.4 0.4],'LineWidth',1.2); h(P+2) = hh(1);
plot(ax,pts(:,1),pts(:,2),'k.','MarkerSize',5); axis(ax,'image'); set(ax,'FontSize',fontPt,'XTick',-1:1,'YTick',-1:1);
lg = legend(ax,h,[strcat(regName,': \kappa_{rr}') {'banks: \kappa_b','harmonic mean'}],'FontSize',fontPt-1); lg.Layout.Tile = 'east'; hold(ax,'off')
title(ax,{'(b) edges touched by each parameter','(the sets N_i of Proposition 2)'},'FontWeight','normal','FontSize',fontPt);
saveFig(fig,'mobility');

%% 4. 観測集合と観測データ
setName = string({S.sets.name}); idxG = S.sets(startsWith(setName,"greedy")).idx; idxR = S.sets(startsWith(setName,"random")).idx;
dt = S.dtList(1); tList = dt*(1:S.numTime);
gTrue = fcn_fieldgft(pts,uval,T,k,[],S.MedgeTrue);
traj = @(g,f0,tL,idx) g.basis(idx,:)*(exp(-g.eigVal(:)*tL).*(g.basis.'*(g.gibbsPi(:).*f0)));
Yg = traj(gTrue,S.f0{1},tList,idxG);
fig = figure('Color','w','Units','centimeters','Position',[1 1 17 8]);
tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
ax = nexttile(tl); hold(ax,'on'); imagesc(ax,gX(1,:),gY(:,1),regionGrid); colormap(ax,0.3*regCol+0.7); clim(ax,[1 P]);
contour(ax,gX,gY,double(bI.label),'LevelList',(1:bI.numBasin)+0.5,'LineColor','k','LineWidth',0.8);
contour(ax,gX,gY,double(regionGrid==1),'LevelList',0.5,'LineColor','k','LineWidth',0.8,'LineStyle','--');
plot(ax,pts(:,1),pts(:,2),'.','Color',[0.4 0.4 0.4],'MarkerSize',5);
hG = plot(ax,pts(idxG,1),pts(idxG,2),'o','Color','k','MarkerSize',7,'LineWidth',1.6);
hR = plot(ax,pts(idxR,1),pts(idxR,2),'s','Color',red,'MarkerSize',7,'LineWidth',1.6);
for ii = 1:numel(idxG), text(ax,pts(idxG(ii),1)+0.05,pts(idxG(ii),2),sprintf('%d',ii),'Color','k','FontSize',fontPt,'FontWeight','bold'); end
for r = 1:P, text(ax,labPos(r,1),labPos(r,2),regName{r},'HorizontalAlignment','center','FontSize',fontPt-1,'BackgroundColor','w','Margin',1); end
axis(ax,'image'); set(ax,'YDir','normal','FontSize',fontPt,'XTick',-1:1,'YTick',-1:1); hold(ax,'off')
legend(ax,[hG hR],{sprintf('greedy (M = %d): %s',numel(idxG),strjoin(regName(lab(idxG)),', ')),sprintf('random: %s',strjoin(regName(lab(idxR)),', '))},'Location','southoutside','FontSize',fontPt-1);
title(ax,'(a) observation sets S','FontWeight','normal','FontSize',fontPt);
ax = nexttile(tl); hold(ax,'on'); ls = {'-','--',':','-.','-'}; lw = [1.4 1.2 1.4 1.2 1.0]; cols5 = lines(5);
for ii = 1:numel(idxG), plot(ax,[0 tList],[S.f0{1}(idxG(ii)) Yg(ii,:)],ls{ii},'Color',cols5(ii,:),'LineWidth',lw(ii)); end
set(ax,'FontSize',fontPt); xlabel(ax,'t'); ylabel(ax,'f(t) at the observed points'); grid(ax,'on')
legend(ax,arrayfun(@(ii) sprintf('point %d (%s)',ii,regName{lab(idxG(ii))}),1:numel(idxG),'UniformOutput',false),'FontSize',fontPt-2,'Location','southeast');
title(ax,sprintf('(b) data Y: J = %d samples, \\Deltat = %.2f, uniform random f_0',S.numTime,dt),'FontWeight','normal','FontSize',fontPt); hold(ax,'off')
saveFig(fig,'observation');

%% 5. 残差ノルムの地形（log kappa_bed × log kappa_b，他は真値，貪欲法，雑音なし）
gftModel = @(theta) fcn_fieldgft(pts,uval,T,k,[],fcn_mobilityedges_model(theta,lab,mi,mj,S.ifacePairs,pts));
lg = linspace(-2.5,2.5,41); R = zeros(numel(lg)); kT = S.kappaTrue;
for a = 1:numel(lg)
    for b = 1:numel(lg)
        th = kT; th(1) = kT(1)*exp(lg(a)); th(P+1) = kT(P+1)*exp(lg(b));
        R(b,a) = norm(Yg - traj(gftModel(th),S.f0{1},tList,idxG),'fro')/norm(Yg,'fro');
    end
end
fig = figure('Color','w','Units','centimeters','Position',[1 1 9 7.5]);
ax = axes(fig); contourf(ax,lg,lg,log10(max(R,1e-9)),-9:0.5:0.5,'LineColor',[0.3 0.3 0.3]); colormap(ax,'turbo');
cb = colorbar(ax); cb.Label.String = 'log_{10} relative residual ||r||/||Y||'; cb.FontSize = fontPt;
hold(ax,'on'); plot(ax,0,0,'wo','MarkerFaceColor','k','MarkerSize',6); text(ax,0.15,0.15,'truth','Color','k','FontSize',fontPt,'BackgroundColor','w','Margin',1); hold(ax,'off')
set(ax,'FontSize',fontPt); xlabel(ax,'log(\kappa_{bed} / true)'); ylabel(ax,'log(\kappa_b / true)'); axis(ax,'square')
title(ax,{'objective of (6) on a 2-D slice (greedy S, no noise):','steep in \kappa_{bed}, flat in \kappa_b'},'FontWeight','normal','FontSize',fontPt);
saveFig(fig,'objective');

%% 6. 感度と，河床から見たギブス比
sens = S.sensByBasinDt(:,:,1);
fig = figure('Color','w','Units','centimeters','Position',[1 1 17 6.5]);
tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
ax = nexttile(tl); imagesc(ax,log10(max(sens,1e-11))); colormap(ax,'parula'); clim(ax,[-11 -1]);
for r = 1:P, for c = 1:P+1, v = sens(r,c); if v > 1e-4, col = 'k'; else, col = 'w'; end
        text(ax,c,r,sprintf('%.0e',v),'HorizontalAlignment','center','FontSize',fontPt-2,'Color',col); end, end
set(ax,'XTick',1:P+1,'XTickLabel',parName,'YTick',1:P,'YTickLabel',regName,'FontSize',fontPt,'TickLength',[0 0]);
xlabel(ax,'parameter \kappa_i'); ylabel(ax,'x in region'); cb = colorbar(ax); cb.Label.String = 'log_{10} sensitivity'; cb.FontSize = fontPt;
title(ax,{'(a) max_t |\partial f(t)(x) / \partial log \kappa_i|, median over x','(the deep bed row is blind to the wells)'},'FontWeight','normal','FontSize',fontPt);
ax = nexttile(tl); piN = gTrue.gibbsPi(:); [~,nDeep] = min(uval); ratio = accumarray(lab,piN,[P 1])/piN(nDeep);
bar(ax,1:P,max(ratio,1e-12),'FaceColor','flat','CData',regCol); set(ax,'YScale','log','XTick',1:P,'XTickLabel',regName,'YTick',10.^(-10:2:2),'FontSize',fontPt); grid(ax,'on')
ylabel(ax,'\pi(R) / \pi_n'); ylim(ax,[1e-11 1e2]); hold(ax,'on'); yline(ax,1,'k--'); hold(ax,'off')
title(ax,{'(b) Gibbs ratio seen from the deepest bed vertex n:','water from n reaches a well with chance \leq \pi(R)/\pi_n'},'FontWeight','normal','FontSize',fontPt);
saveFig(fig,'sensitivity');

%% 7. 予測：新しい初期状態（山状）の時刻ごとの地図
kG = find(startsWith(Pr.useSets,"greedy"),1); Q = Pr.Qall{kG};
tShow = [0 1.0 3.6]; rows = {Pr.Fnew,'oracle (true \kappa)'; Q{1},'proposed (\kappa from data)'; Q{3},'nominal \kappa \equiv 1'};
fig = figure('Color','w','Units','centimeters','Position',[1 1 17 15]);
tl = tiledlayout(fig,3,3,'TileSpacing','compact','Padding','compact');
cmax = max(Pr.f0New); cmaxCol = zeros(1,3);   % 列（時刻）ごとに 3 行共通の尺度
for it = 1:3, if tShow(it) == 0, cmaxCol(it) = cmax; else, [~,j] = min(abs(Pr.tNew-tShow(it))); cmaxCol(it) = max(cellfun(@(F) max(F(:,j)),rows(:,1))); end, end
for ir = 1:3
    for it = 1:3
        ax = nexttile(tl); hold(ax,'on');
        if tShow(it) == 0, f = Pr.f0New; else, [~,j] = min(abs(Pr.tNew-tShow(it))); f = rows{ir,1}(:,j); end
        contour(ax,gX,gY,gU,10,'LineColor',[0.85 0.85 0.85],'LineWidth',0.3);
        contour(ax,gX,gY,double(regionGrid==1),'LevelList',0.5,'LineColor',[0.5 0.5 0.5],'LineWidth',0.6,'LineStyle','--');
        scatter(ax,pts(:,1),pts(:,2),10+120*max(f,0)/cmaxCol(it),f,'filled','MarkerEdgeColor','k','LineWidth',0.3); colormap(ax,'turbo'); clim(ax,[0 cmaxCol(it)]);
        axis(ax,'image'); set(ax,'FontSize',fontPt-1,'XTick',[],'YTick',[]); hold(ax,'off')
        if ir == 1, title(ax,sprintf('t = %.1f',tShow(it)),'FontWeight','normal','FontSize',fontPt); end
        if it == 1, ylabel(ax,rows{ir,2},'FontSize',fontPt); end
    end
end
title(tl,'signal f(t) for a new initial state (bump upstream); marker area and color = f (scale per column)','FontWeight','normal','FontSize',fontPt);
saveFig(fig,'prediction');
fprintf('挿絵を保存: %s/illus_*.{png,pdf}\n',resultDir);
