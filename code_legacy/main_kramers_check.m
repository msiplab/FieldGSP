%MAIN_KRAMERS_CHECK 仮定 1 の破れを場から予測し，場だけで補償する（案 1・案 2 の検証）
%
%   仮定 1（低次モードが流域上で定数）は Bovier の定理の前提
%     (a) 障壁 >> T（脱出時間 tau_esc が長い），(b) 流域内の緩和 tau_rel が脱出より速い
%   の下で成り立つ．どちらも場 U だけから計算できるので，破れを事前に予告できる．
%
%   (1) Kramers 則（過減衰 Langevin dx = -grad U dt + sqrt(2T) dB）による脱出率
%         k_b = |lambda^-_s|/(2 pi) * sqrt(det H_min / |det H_sad|) * exp(-(U_s - U_min)/T)
%       極小点・鞍点の位置は流域分割から取り，Newton 法で grad U = 0 に精密化，
%       Hesse 行列は Chebyshev 級数の中心差分で求める．
%   (2) 連続の生成作用素 T Laplace - grad U . grad を格子上で離散化し（点過程もグラフも不要），
%       全領域の低次固有値（連続極限の参照スペクトル）と，各流域に制限した（反射境界）
%       生成作用素の第 2 固有値 lambda_rel(b) = 1/tau_rel(b) を求める．
%   (3) 基準 R_b = lambda_rel(b)/k_b = tau_esc/tau_rel．R_b が小さい流域は準安定でなく，
%       仮定 1 の破れを予告する（例では流域 2 が該当するはず）．
%   (4) 併合木から限界流域の副流域（最大 persistence の被併合流域）を取り出し，
%       「1 流域 1 点」を「時間スケールで分離した単位ごとに 1 点」に拡張した標本集合の
%       誤差増幅 gamma と，流域内の位置に対する頑健性（覆う random 集合の gamma/閉形式）を，
%       拡張なしと比べる．
%
%   結果は results/kramers_check.mat に保存する．
%
%   参考: main_metastable_check, fcn_fieldbasins, fcn_chebval2d

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'sampling_study.mat'),'chebCoef','temperature','basinInfo', ...
    'pts','uval','gft','basisK','labelPts','setStore','ruleList','sampleList','numBand','ampErr');
C = load(fullfile(resultDir,'metastable_check.mat'),'piBasin');
T = S.temperature; bi = S.basinInfo; B = bi.numBasin; K = S.numBand;
pts = S.pts; lab = S.labelPts(:); V = S.basisK; piB = C.piBasin;
gridX = bi.gridX; gridY = bi.gridY; n = size(gridX,1); h = gridX(1,2)-gridX(1,1);
gridU = fcn_chebval2d(S.chebCoef,gridX,gridY);
label = bi.label;
Ufun = @(x,y) fcn_chebval2d(S.chebCoef,x,y);

%% (1) 極小点と鞍点：位置の精密化と Hesse 行列
hf = 1e-4;
gradU = @(p) [(Ufun(p(1)+hf,p(2))-Ufun(p(1)-hf,p(2)))/(2*hf); (Ufun(p(1),p(2)+hf)-Ufun(p(1),p(2)-hf))/(2*hf)];
hessU = @(p) [ (Ufun(p(1)+hf,p(2))-2*Ufun(p(1),p(2))+Ufun(p(1)-hf,p(2)))/hf^2, ...
               (Ufun(p(1)+hf,p(2)+hf)-Ufun(p(1)+hf,p(2)-hf)-Ufun(p(1)-hf,p(2)+hf)+Ufun(p(1)-hf,p(2)-hf))/(4*hf^2); ...
               (Ufun(p(1)+hf,p(2)+hf)-Ufun(p(1)+hf,p(2)-hf)-Ufun(p(1)-hf,p(2)+hf)+Ufun(p(1)-hf,p(2)-hf))/(4*hf^2), ...
               (Ufun(p(1),p(2)+hf)-2*Ufun(p(1),p(2))+Ufun(p(1),p(2)-hf))/hf^2 ];
newton = @(p) p;   % placeholder（下で関数として定義）
minPos = bi.minPos; minVal = zeros(B,1); Hmin = zeros(2,2,B);
for b = 1:B
    p = minPos(b,:).';
    onBoundary = any(abs(abs(p)-1) < 1.5*h);      % 境界上の極小（河道の出口）は勾配が 0 でないので精密化しない
    for it = 1:20*(~onBoundary)                    % 定義域内に留めて Newton
        g = gradU(p); Hh = hessU(p);
        if any(~isfinite(g)) || rcond(Hh) < 1e-12, break, end
        step = -Hh\g; if norm(step) > 0.05, step = 0.05*step/norm(step); end
        p = min(max(p+step,-1),1);
        if norm(step) < 1e-10, break, end
    end
    minPos(b,:) = p.'; minVal(b) = Ufun(p(1),p(2)); Hmin(:,:,b) = hessU(p);
end

% 鞍点：最終ラベルが異なる 4 近傍の格子点対で max(U_i,U_j) が最小のもの（流域対ごと）
sadH = inf(B); sadPos = nan(B,B,2);
[rI,cI] = ndgrid(1:n,1:n); rI = rI(:); cI = cI(:);
for dim = 1:2
    if dim == 1, ia = find(rI < n); ib = ia+1; else, ia = find(cI < n); ib = ia+n; end
    la = label(ia); lb = label(ib); cut = la ~= lb;
    ia = ia(cut); ib = ib(cut); la = la(cut); lb = lb(cut);
    hgt = max(gridU(ia),gridU(ib));
    for kk = 1:numel(ia)
        a = la(kk); c = lb(kk);
        if hgt(kk) < sadH(a,c)
            sadH(a,c) = hgt(kk); sadH(c,a) = hgt(kk);
            pos = [(gridX(ia(kk))+gridX(ib(kk)))/2, (gridY(ia(kk))+gridY(ib(kk)))/2];
            sadPos(a,c,:) = pos; sadPos(c,a,:) = pos;
        end
    end
end
% 各流域の脱出鞍点（最も低い峠）とその精密化・Hesse 行列
kramers = nan(B,1); escSad = nan(B,1); escNb = nan(B,1); sadVal = nan(B,1); sadPosRef = nan(B,2); lamNeg = nan(B,1);
fprintf('=== (1) Kramers 則による脱出率（T = %.2f）===\n',T);
fprintf('  b   U_min     隣  U_saddle  barrier  |lam-|   pref     k_b (脱出率)  tau_esc\n');
for b = 1:B
    [sv,nb] = min(sadH(b,:));
    if ~isfinite(sv), fprintf('  %d  %8.3f   --  （最深の流域：脱出なし）\n',b,minVal(b)); continue, end
    p = squeeze(sadPos(b,nb,:));
    for it = 1:30                                  % 鞍点へ Newton（不定 Hesse でもそのまま）
        g = gradU(p); Hh = hessU(p);
        if rcond(Hh) < 1e-12, break, end
        step = -Hh\g; if norm(step) > 0.03, step = 0.03*step/norm(step); end
        p = min(max(p+step,-1),1);
        if norm(step) < 1e-10, break, end
    end
    Hs = hessU(p); es = eig(Hs); lamNeg(b) = min(es);
    sadVal(b) = Ufun(p(1),p(2)); sadPosRef(b,:) = p.'; escNb(b) = nb;
    barrier = sadVal(b) - minVal(b);
    pref = abs(lamNeg(b))/(2*pi)*sqrt(det(Hmin(:,:,b))/abs(det(Hs)));
    kramers(b) = pref*exp(-barrier/T);
    fprintf('  %d  %8.3f   %2d  %8.3f   %6.3f  %6.2f  %7.3f   %.3e    %.3e\n', ...
        b,minVal(b),nb,sadVal(b),barrier,lamNeg(b),pref,kramers(b),1/kramers(b));
end

%% (2) 連続の生成作用素を格子で離散化（点過程・グラフ不要）
N = n*n; U = gridU(:);
idx = reshape(1:N,n,n);
I = [reshape(idx(1:end-1,:),[],1); reshape(idx(:,1:end-1),[],1)]; J = [reshape(idx(2:end,:),[],1); reshape(idx(:,2:end),[],1)];
I = I(:); J = J(:);
rate = @(i,j) (T/h^2)*exp(-(U(j)-U(i))/(2*T));
Q = sparse([I;J],[J;I],[rate(I,J);rate(J,I)],N,N);
G = Q - spdiags(full(sum(Q,2)),0,N,N);
logPi = -U/T; logPi = logPi - max(logPi); sq = exp(logPi/2);
Ssym = spdiags(sq,0,N,N)*G*spdiags(1./sq,0,N,N); Ssym = (Ssym+Ssym.')/2;
opts.tol = 1e-8; opts.maxit = 500;
lamCont = sort(abs(eigs(-Ssym,K+3,'smallestabs',opts)));
fprintf('\n=== (2) 連続生成作用素（格子 %d^2）の低次固有値と，グラフ（N=%d，1/eps^2 倍）の比較 ===\n',n,size(pts,1));
lamGraph = S.gft.eigValScaled(1:K+3);
fprintf('  k :        %s\n',mat2str(0:K+2));
fprintf('  連続  :    %s\n',mat2str(lamCont.',3));
fprintf('  グラフ:    %s\n',mat2str(lamGraph(:).',3));
fprintf('  比 :       %s\n',mat2str((lamGraph(:)./max(lamCont,realmin)).',3));
fprintf('  Kramers k_b（流域 2..%d）: %s\n',B,mat2str(kramers(2:end).',3));

% 各流域に制限した生成作用素から，場だけで 2 つの時間スケールを出す：
%   反射境界（Neumann）の第 2 固有値 lambda_rel(b) = 流域内の緩和率
%   吸収境界（Dirichlet：流域外へ出る辺の流出を対角に残す）の第 1 固有値 lambda_esc(b) = 脱出率
%   Kramers 則は後者の解析近似（境界上に極小をもつ流域 2 には適用できない）
lamRel = nan(B,1); lamEsc = nan(B,1);
rowOut = full(sum(Q,2));                            % 全隣接への流出（吸収境界用）
for b = 1:B
    cells = find(label(:) == b); nc = numel(cells);
    keep = label(I) == b & label(J) == b;
    Ib = I(keep); Jb = J(keep);
    map = zeros(N,1); map(cells) = 1:nc;
    Qb = sparse([map(Ib);map(Jb)],[map(Jb);map(Ib)],[rate(Ib,Jb);rate(Jb,Ib)],nc,nc);
    sqb = sq(cells); Db = spdiags(sqb,0,nc,nc); Dbi = spdiags(1./sqb,0,nc,nc);
    GbN = Qb - spdiags(full(sum(Qb,2)),0,nc,nc);   % 反射
    GbD = Qb - spdiags(rowOut(cells),0,nc,nc);      % 吸収
    SbN = Db*GbN*Dbi; SbN = (SbN+SbN.')/2;
    SbD = Db*GbD*Dbi; SbD = (SbD+SbD.')/2;
    ev = sort(abs(eigs(-SbN,2,'smallestabs',opts))); lamRel(b) = ev(2);
    lamEsc(b) = min(abs(eigs(-SbD,1,'smallestabs',opts)));
end
ratioR = lamRel./lamEsc;
fprintf('\n=== (3) 時間スケールの分離 R_b = tau_esc/tau_rel = lambda_rel(b)/lambda_esc(b)（場のみ）===\n');
fprintf('  b   lambda_rel (Neumann 第2)  lambda_esc (Dirichlet 第1)  Kramers k_b   R_b     判定（R_b >= 10 で準安定）\n');
for b = 1:B
    if ratioR(b) >= 10, verdict = '準安定'; else, verdict = '限界（仮定 1 の破れを予告）'; end
    fprintf('  %d      %.3e                %.3e            %-11s  %7.2f   %s\n',b,lamRel(b),lamEsc(b),num2str(real(kramers(b)),'%.3e'),ratioR(b),verdict);
end

%% (4) 限界流域の副流域を併合木から取り出し，過剰標本の効果を見る
% 生の最急降下流域（8 近傍）と併合木（fcn_fieldbasins と同じ手順）を再現
nextIdx = (1:N).'; best = U;
for dr = -1:1, for dc = -1:1
    if dr==0 && dc==0, continue, end
    rr = min(max(rI+dr,1),n); cc = min(max(cI+dc,1),n); nb2 = rr+(cc-1)*n;
    lo = U(nb2) < best; best(lo) = U(nb2(lo)); nextIdx(lo) = nb2(lo);
end, end
root = nextIdx; while true, nr = nextIdx(root); if isequal(nr,root), break, end, root = nr; end
[rawRoot,~,rawLab] = unique(root); nRaw = numel(rawRoot); rawMin = U(rawRoot);
sadRaw = inf(nRaw);
for dim = 1:2
    if dim == 1, ia = find(rI < n); ib = ia+1; else, ia = find(cI < n); ib = ia+n; end
    la = rawLab(ia); lb = rawLab(ib); cut = la ~= lb;
    hgt = max(U(ia(cut)),U(ib(cut))); pa = la(cut); pb = lb(cut);
    pidx = sub2ind([nRaw nRaw],[pa;pb],[pb;pa]);
    sadRaw(:) = min(sadRaw(:),accumarray(pidx,[hgt;hgt],[nRaw^2 1],@min,inf));
end
mergeTo = (1:nRaw).'; alive = true(nRaw,1); persistAt = inf(nRaw,1);
while sum(alive) > 1
    [bv,nbI] = min(sadRaw,[],2); pers = bv - rawMin; pers(~alive) = inf;
    [worst,ib] = min(pers); if worst >= T, break, end
    ja = nbI(ib); persistAt(ib) = worst; mergeTo(mergeTo==ib) = ja; alive(ib) = false;
    sadRaw(ja,:) = min(sadRaw(ja,:),sadRaw(ib,:)); sadRaw(:,ja) = min(sadRaw(:,ja),sadRaw(:,ib));
    sadRaw(ja,ja) = inf; sadRaw(ib,:) = inf; sadRaw(:,ib) = inf;
end
% 各最終流域に併合された生の流域とその persistence（最終ラベルは格子上で対応づける）
finalOfRaw = zeros(nRaw,1);
for r = 1:nRaw, finalOfRaw(r) = mode(label(rawLab == r)); end
fprintf('\n=== (4) 限界流域の副流域（併合木）===\n');
labRaw = rawLab(:);
extraPt = []; extraInfo = {};
for b = find(ratioR < 10).'
    sub = find(finalOfRaw == b & ~alive);          % b に併合された生の流域
    [ps,ord] = sort(persistAt(sub),'descend');
    fprintf('  流域 %d に併合された生の流域 %d 個，persistence 上位: %s\n',b,numel(sub),mat2str(round(ps(1:min(3,end)).',3)));
    r = sub(ord(1));                                % 最大 persistence の副流域
    [rr,cc] = ind2sub([n n],rawRoot(r));
    fprintf('  → 副流域の極小点 (%.2f, %.2f), U = %.3f, persistence %.3f\n',gridX(1,cc),gridY(rr,1),rawMin(r),ps(1));
    % 点過程上でこの副流域に属する頂点の最深点を追加標本にする
    ix = min(max(round((pts(:,1)+1)/2*(n-1))+1,1),n); iy = min(max(round((pts(:,2)+1)/2*(n-1))+1,1),n);
    rawOfPts = rawLab(sub2ind([n n],iy,ix));
    cand = find(rawOfPts == r & lab == b);
    if isempty(cand), fprintf('  （副流域に点がない）\n'); continue, end
    [~,im] = min(S.uval(cand)); extraPt(end+1) = cand(im); extraInfo{end+1} = sprintf('basin %d sub-basin',b); %#ok<AGROW>
end

% 標本集合：seeds（各流域の最深頂点）＋副流域点，以降は Gibbs 質量配分（field 規則と同じ）
fi = find(S.ruleList=="field"); gi = find(S.ruleList=="greedy");
seeds = S.setStore{1,fi};                           % M = K の field 集合
gamma_of = @(idx) sqrt(trace(inv(V(idx,:)'*V(idx,:)))/K);
fprintf('\n  M   field    field+sub   greedy    (field+sub: seeds + 副流域点，残りは Gibbs 質量配分)\n');
resTab = [];
for im = 1:numel(S.sampleList)
    M = S.sampleList(im);
    if M < K+numel(extraPt), fprintf(' %2d   %.3f      --       %.3f\n',M,S.ampErr(im,fi),S.ampErr(im,gi)); continue, end
    idx = [seeds(:); extraPt(:)];
    nb = accumarray(lab(idx),1,[B 1]);
    while numel(idx) < M
        gain = piB./(max(nb,1).*(nb+1));
        [~,b] = max(gain);
        cand = setdiff(find(lab==b),idx); [~,im2] = min(S.uval(cand)); idx(end+1) = cand(im2); nb(b) = nb(b)+1; %#ok<AGROW>
    end
    g = gamma_of(idx); resTab(end+1,:) = [M S.ampErr(im,fi) g S.ampErr(im,gi)]; %#ok<AGROW>
    fprintf(' %2d   %.3f    %.3f      %.3f\n',M,S.ampErr(im,fi),g,S.ampErr(im,gi));
end

%% (5) 限界流域を場で 2 分し（反射境界生成作用素の第 2 固有関数の符号），追加点を置く
%   併合木の副流域は persistence 0 で意味をもたなかったので，場のスペクトル分割を使う．
%   比較：field（Gibbs 質量配分）/ field+split（種＋分割点，以降は配分）/ greedy，
%   および位置頑健性（各流域に一様 1 点の 400 試行で gamma/閉形式）
limB = find(ratioR < 10);
splitTab = []; robust = struct();
if ~isempty(limB)
    b = limB(1);
    cells = find(label(:)==b); nc = numel(cells);
    keep = label(I)==b & label(J)==b; Ib = I(keep); Jb = J(keep); map = zeros(N,1); map(cells) = 1:nc;
    Qb = sparse([map(Ib);map(Jb)],[map(Jb);map(Ib)],[rate(Ib,Jb);rate(Jb,Ib)],nc,nc);
    Gb = Qb - spdiags(full(sum(Qb,2)),0,nc,nc); sqb = sq(cells);
    Sb = spdiags(sqb,0,nc,nc)*Gb*spdiags(1./sqb,0,nc,nc); Sb = (Sb+Sb.')/2;
    [Wb,Dd] = eigs(-Sb,2,'smallestabs',opts); [~,o] = sort(abs(diag(Dd))); phi2 = Wb(:,o(2))./sqb;
    half = zeros(N,1); half(cells) = 1 + (phi2 > 0);
    ixp = min(max(round((pts(:,1)+1)/2*(n-1))+1,1),n); iyp = min(max(round((pts(:,2)+1)/2*(n-1))+1,1),n);
    halfOfPt = half(sub2ind([n n],iyp,ixp));
    seedHalf = halfOfPt(seeds(lab(seeds)==b)); other = 3 - seedHalf;
    cand = find(lab==b & halfOfPt==other); [~,imn] = min(S.uval(cand)); splitPt = cand(imn);
    fprintf('\n=== (5) 限界流域 %d を第 2 Neumann 固有関数で 2 分割：追加点 (%.2f, %.2f) ===\n',b,pts(splitPt,1),pts(splitPt,2));
    fprintf('  M   field   field+split  greedy\n');
    for im = 1:numel(S.sampleList)
        M = S.sampleList(im); if M < K+1, continue, end
        ixs = [seeds(:); splitPt]; nb = accumarray(lab(ixs),1,[B 1]);
        while numel(ixs) < M
            gain = piB./(max(nb,1).*(nb+1)); [~,bb] = max(gain);
            cnd = setdiff(find(lab==bb),ixs); [~,i2] = min(S.uval(cnd)); ixs(end+1) = cnd(i2); nb(bb) = nb(bb)+1; %#ok<AGROW>
        end
        splitTab(end+1,:) = [M S.ampErr(im,fi) gamma_of(ixs) S.ampErr(im,gi)]; %#ok<AGROW>
        fprintf(' %2d   %.3f    %.3f      %.3f\n',splitTab(end,:));
    end
    rng(21); nT = 400; r0 = zeros(nT,1); r1 = r0; r2 = r0; fcount = zeros(1,3);
    for t = 1:nT
        ixs = zeros(B,1); for bb = 1:B, cb = find(lab==bb); ixs(bb) = cb(randi(numel(cb))); end
        g0 = gamma_of(ixs); r0(t) = g0/sqrt(sum(piB)/K); fcount(1) = fcount(1)+~(g0<=10);
        hS = halfOfPt(ixs(lab(ixs)==b)); cO = find(lab==b & halfOfPt==3-hS); ixs1 = [ixs; cO(randi(numel(cO)))];
        nb = accumarray(lab(ixs1),1,[B 1]); g1 = gamma_of(ixs1); r1(t) = g1/sqrt(sum(piB./nb)/K); fcount(2) = fcount(2)+~(g1<=10);
        cA = find(lab==b); ixs2 = [ixs; cA(randi(numel(cA)))]; g2 = gamma_of(ixs2); r2(t) = g2/sqrt(sum(piB./nb)/K); fcount(3) = fcount(3)+~(g2<=10);
    end
    robust = struct('r0',r0,'r1',r1,'r2',r2,'fail',fcount);
    fprintf('\n  位置頑健性（%d 試行，gamma/閉形式の中央値 [10%%, 90%%]，失敗数）\n',nT);
    fprintf('  各流域に一様 1 点（M=%d）                   : %.2f [%.2f, %.2f], %d\n',K,median(r0),prctile(r0,10),prctile(r0,90),fcount(1));
    fprintf('  ＋限界流域の他方の半分に一様 1 点（M=%d）   : %.2f [%.2f, %.2f], %d\n',K+1,median(r1),prctile(r1,10),prctile(r1,90),fcount(2));
    fprintf('  ＋限界流域のどこかに一様 1 点（M=%d）        : %.2f [%.2f, %.2f], %d\n',K+1,median(r2),prctile(r2,10),prctile(r2,90),fcount(3));
end

save(fullfile(resultDir,'kramers_check.mat'),'T','minPos','minVal','Hmin','sadVal','sadPosRef','lamNeg', ...
    'kramers','lamCont','lamGraph','lamRel','lamEsc','ratioR','extraPt','resTab','splitTab','robust');
fprintf('保存: kramers_check.mat\n');
