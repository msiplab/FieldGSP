function ts = fcn_fieldtimescales(chebCoef,temperature,basinInfo,gridSize)
%FCN_FIELDTIMESCALES 場だけから各流域の時間スケールと帯域を予測する（点過程・グラフ不要）
%
%   ts = FCN_FIELDTIMESCALES(chebCoef,temperature,basinInfo,gridSize)
%
%   連続の生成作用素 T Laplace - grad U . grad を gridSize^2 の格子で離散化し（詳細釣り合いを
%   満たす対称形），流域ごとに
%     lamRel(b)  : 反射境界（Neumann）の第 2 固有値 = 流域内の緩和率
%     lamEscD(b) : 吸収境界（Dirichlet）の第 1 固有値（流域境界全体で吸収．上からの粗い見積り）
%     lamEscC(b) : 容量による脱出率 cap(A_b, ∪_{c≠b} A_c) / pi(b)（Bovier ら 2004 の
%                  平均脱出時間 pi(b)/cap の逆数）．A_b は井戸底 {U <= U_min(b) + T}．
%                  境界上に極小をもつ流域や，低い境界を長く共有する流域でも使える
%   を求め，帯域を
%     K = 1 + #{b ≠ 最深 : lamEscC(b) < min_b lamRel(b)}
%   と数える（最も遅い流域内緩和より遅い脱出だけが，指示関数型の低次モードを作る）．
%   予測ギャップは min_b lamRel / max（帯域に入った lamEscC）．帯域に脱出モードが入らない
%   （K = 1）ときは NaN．
%
%   出力 ts（struct）
%     lamRel, lamEscD, lamEscC : B×1
%     ratioR                    : lamRel ./ lamEscC（流域ごとの時間スケール分離）
%     deepest, inBand           : 最深流域の番号，帯域に入る流域（最深を含む）
%     K, gapPred                : 予測帯域幅，予測ギャップ
%
%   参考: main_kramers_check, main_terrain_ensemble, fcn_fieldbasins

arguments
    chebCoef double
    temperature (1,1) double {mustBePositive}
    basinInfo struct
    gridSize (1,1) double {mustBePositive,mustBeInteger} = 120
end
T = temperature; n = gridSize;
[gx,gy] = meshgrid(linspace(-1,1,n)); U = fcn_chebval2d(chebCoef,gx,gy); U = U(:); h = gx(1,2)-gx(1,1);
m = size(basinInfo.gridX,1);
ix = min(max(round((gx(:)+1)/2*(m-1))+1,1),m); iy = min(max(round((gy(:)+1)/2*(m-1))+1,1),m);
label = basinInfo.label(sub2ind([m m],iy,ix)); label = label(:); B = basinInfo.numBasin;
N = n*n; idx = reshape(1:N,n,n);
I = [reshape(idx(1:end-1,:),[],1); reshape(idx(:,1:end-1),[],1)]; J = [reshape(idx(2:end,:),[],1); reshape(idx(:,2:end),[],1)];
logPi = -U/T; logPi = logPi - max(logPi); piC = exp(logPi); piC = piC/sum(piC); sq = sqrt(piC);
% 対称な伝導度 c_ij = pi_i q_ij = (T/h^2) sqrt(pi_i pi_j)（詳細釣り合い），生成作用素 q_ij = c_ij/pi_i
cond = (T/h^2)*sq(I).*sq(J);
Cmat = sparse([I;J],[J;I],[cond;cond],N,N);
rate = @(i,j) (T/h^2)*exp(-(U(j)-U(i))/(2*T));
Q = sparse([I;J],[J;I],[rate(I,J);rate(J,I)],N,N); rowOut = full(sum(Q,2));
opts.tol = 1e-8; opts.maxit = 500;
lamRel = nan(B,1); lamEscD = nan(B,1); lamEscC = nan(B,1);
Gall = graph(Cmat);
for b = 1:B
    cells = find(label==b); if numel(cells) < 10, continue, end
    % 最大連結成分に制限（粗い格子で流域が割れる場合に備える）
    comp = conncomp(subgraph(Gall,cells)); [~,cmax] = max(accumarray(comp(:),1)); cells = cells(comp==cmax); nc = numel(cells);
    keep = label(I)==b & label(J)==b & ismember(I,cells) & ismember(J,cells); Ib = I(keep); Jb = J(keep);
    map = zeros(N,1); map(cells) = 1:nc;
    Qb = sparse([map(Ib);map(Jb)],[map(Jb);map(Ib)],[rate(Ib,Jb);rate(Jb,Ib)],nc,nc);
    Db = spdiags(sq(cells),0,nc,nc); Dbi = spdiags(1./sq(cells),0,nc,nc);
    SN = Db*(Qb - spdiags(full(sum(Qb,2)),0,nc,nc))*Dbi; SN = (SN+SN.')/2;
    SD = Db*(Qb - spdiags(rowOut(cells),0,nc,nc))*Dbi; SD = (SD+SD.')/2;
    ev = sort(abs(eigs(-SN,2,1e-9,opts))); lamRel(b) = ev(2);
    lamEscD(b) = min(abs(eigs(-SD,1,1e-9,opts)));
end
% 容量による脱出率：A_b = 井戸底，B_b = 他の流域の井戸底の合併．h = 1 on A_b, 0 on B_b で調和．
%   Gibbs 密度が最大値の 1e-30 未満の格子点（高い台地）は伝導度が実質 0 で連立方程式の条件数を
%   悪くするだけなので除く（容量への寄与は無視できる）
Lc = spdiags(full(sum(Cmat,2)),0,N,N) - Cmat;
live = find(piC > 1e-30*max(piC));
bottom = cell(B,1);
for b = 1:B, bottom{b} = find(label==b & U <= basinInfo.minVal(b) + T); end
for b = 1:B
    A = bottom{b}; Bset = vertcat(bottom{setdiff(1:B,b)});
    if isempty(A) || isempty(Bset), continue, end
    bnd = [A; Bset]; int = setdiff(live,bnd);
    hh = zeros(N,1); hh(A) = 1;
    hh(int) = -Lc(int,int)\(Lc(int,bnd)*hh(bnd));
    cap = hh.'*Lc*hh;
    lamEscC(b) = cap/sum(piC(label==b));
end
[~,deepest] = min(basinInfo.minVal); others = setdiff(1:B,deepest);
minRel = min(lamRel); sel = others(lamEscC(others) < minRel);
if isempty(sel), gapPred = NaN; else, gapPred = minRel/max(lamEscC(sel)); end
ts = struct('lamRel',lamRel,'lamEscD',lamEscD,'lamEscC',lamEscC,'ratioR',lamRel./lamEscC, ...
    'deepest',deepest,'inBand',[deepest sel],'K',1+numel(sel),'gapPred',gapPred,'gridSize',n);
end
