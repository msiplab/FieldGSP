function medge = fcn_mobilityedges_model(theta,lab,mi,mj,ifacePairs,pts,trendRegions)
%FCN_MOBILITYEDGES_MODEL 推定モデルの辺移動度：領域ごとの定数＋領域上の低次多項式の傾き＋指定した境界ごとの定数
%
%   medge = FCN_MOBILITYEDGES_MODEL(theta,lab,mi,mj,ifacePairs,pts,trendRegions)
%     theta        : (P + Q + 2)×1．theta(1:P) は領域 1..P の定数，theta(P+(1:Q)) は境界 ifacePairs(q,:) の値，
%                    theta(P+Q+(1:2)) は傾き a = (a1, a2)（省略時は傾きなし）
%     lab          : N×1 の領域番号
%     mi,mj        : 辺の端点（fcn_edgelist）
%     ifacePairs   : Q×2 の領域対（例 [1 2] = 河床と斜面の境界）．第 2 列が 0 なら「その領域と他の全領域の境界」
%                    （例 [1 0] = 河床（河川）とそれ以外の境界 = 河岸・堤防）
%     pts          : N×2 の座標（傾きを使うとき）
%     trendRegions : 傾きを適用する領域（既定：河床 1 以外の全領域）
%   節点の移動度 m_i = theta_{r(i)} + a·x_i（trendRegions 内），辺の値は
%     同じ領域内 → 定数 theta_r，指定境界 → theta_{P+q}，その他の領域間 → 調和平均 2 m_i m_j/(m_i + m_j)．
%   原稿 4 章 式(5)：kappa(x_m,x_n) = k_mn kappa_e(m,n)．theta(1:P) が kappa_rr，theta(P+1) が河岸の kappa_b
%   （ifacePairs = [1 0]），他の境界は調和平均（原稿 5.1 節）．L は領域内と河岸の辺では theta に線形，
%   調和平均の辺では非線形なので，推定では theta ごとに本関数で辺の移動度を作り直す（式(6) は
%   感度 d L/d kappa_i の定義）．傾き a は「領域内で一定」の近似を一次まで緩める基底（x1, x2）で，
%   原稿の実験では使わない（useTrend = false）．
%
%   参考: fcn_mobilityedges_true, fcn_regionlabels, main_mobility_estimation
arguments
    theta (:,1) double
    lab (:,1) double
    mi (:,1) double
    mj (:,1) double
    ifacePairs (:,2) double = zeros(0,2)
    pts (:,2) double = zeros(0,2)
    trendRegions (1,:) double = []
end
N = numel(lab); Q = size(ifacePairs,1);
P = numel(theta) - Q; hasTrend = false;
if ~isempty(pts) && numel(theta) >= Q + 3 && numel(theta) - Q - 2 == max(lab)
    P = numel(theta) - Q - 2; hasTrend = true;
end
mustBePositive(theta(1:P+Q))
mnode = theta(lab);
if hasTrend
    if isempty(trendRegions), trendRegions = setdiff(1:P,1); end
    a = theta(P+Q+(1:2)); inTrend = ismember(lab,trendRegions);
    mnode(inTrend) = mnode(inTrend) + pts(inTrend,:)*a;
    mnode = max(mnode,1e-3);                      % 正値を保つ（推定中の一時的な負値を防ぐ）
end
li = lab(mi); lj = lab(mj);
vals = (mnode(mi)+mnode(mj))/2;                        % 同じ領域内（定数なら等しい）
cross = li ~= lj;                                      % 領域間は調和平均（二媒質の直列伝導度．低い側に引かれる）
vals(cross) = 2*mnode(mi(cross)).*mnode(mj(cross))./(mnode(mi(cross))+mnode(mj(cross)));
for q = 1:Q
    a1 = ifacePairs(q,1); b1 = ifacePairs(q,2);
    if b1 == 0, m = xor(li==a1,lj==a1); else, m = (li==a1 & lj==b1) | (li==b1 & lj==a1); end
    vals(m) = theta(P+q);
end
medge = sparse(mi,mj,vals,N,N);
end
