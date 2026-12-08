function [genL,kernelW,gibbsPi,epsScale] = fcn_langevingenerator(pts,uval,temperature,numNeighbors,mobility)
%FCN_LANGEVINGENERATOR 点過程から Langevin 生成作用素を構成する
%
%   [genL,kernelW,gibbsPi,epsScale] = FCN_LANGEVINGENERATOR(pts,uval,temperature,numNeighbors,mobility)
%
%   連続な場 U のランダム離散化（点過程 pts）に対し，k近傍グラフを張り，
%   詳細釣り合いを満たす遷移レート
%
%       q_ij = kappa_ij * exp( -(U_j - U_i) / (2T) )
%
%   を与える．kappa は対称な移動度カーネル（Gauss 核）である．
%   kappa は点の幾何（k 近傍の対と近傍距離の中央値）だけで決まり，場 U にも
%   重み W にも依存しない．関数形と幅の規則（中央値 × 1.4）は点を置く前に固定でき，
%   数値としての幅 epsScale だけが点密度から従う（原稿 4.1 節 手順 (a)，5.1 節 表 1 (a)）．
%   生成作用素は L = Q - diag(Q*1) で与えられ，マスター方程式は dp/dt = L' p．
%
%   このとき定常分布は Gibbs 測度 pi ∝ exp(-U/T) に一致する．
%
%   入力
%     pts           : N×2 の点座標（点過程の実現）
%     uval          : N×1 の各点でのポテンシャル値
%     temperature   : 温度 T（雑音強度）
%     numNeighbors  : 近傍数 k
%     mobility      : N×1 の節点移動度 m_i（省略時 1）．kappa_ij = kernel_ij (m_i+m_j)/2
%
%   出力
%     genL     : N×N 生成作用素
%     kernelW  : N×N 対称な移動度カーネル
%     gibbsPi  : N×1 Gibbs 測度（総和1に正規化）
%     epsScale : Gauss 核の幅 epsilon（連続極限で 1/epsilon^2 倍して用いる）
%
%   参考: fcn_terrainpotential, main_potential_flow_gsp
%
%   原稿（ICASSP 2027, Field GSP）との対応
%     3.3 節 式(3)   q(x,y) = kappa(x,y) exp(-(U(y)-U(x))/2T)          → rates, genQ
%     3.3 節         W = Pi Q（対称），L = Pi^{-1}(D - W)．genL = Q - diag(Q1) = -L
%                    （原稿の L は符号を反転した生成作用素）
%     3.3 節         Gibbs 測度 pi ∝ exp(-U/T)                          → gibbsPi
%     3.4 節         点への離散化 mu_N = sum_n pi_n delta_{x_n}，W_mn = pi_m Q_mn，L = Pi^{-1}(D - W)
%     4 章 式(5)     kappa(x_m,x_n) = k_mn kappa_e(m,n)：kernelW が k_mn，mobility が kappa_e
%     5.1 節 表 1 (a) k_mn = exp(-|x_m - x_n|^2/eps^2)，eps = k 近傍距離の中央値 × 1.4，k = 10，T = 0.07
%
%   引用先の原著との対応
%     Pavliotis (2014) Stochastic Processes and Applications, Springer
%       可逆な跳躍過程の生成作用素 (Qf)(x) = ∫ q(x,y)(f(y)-f(x)) dy が，詳細釣り合い
%       pi(x) q(x,y) = pi(y) q(y,x) のもとで L^2(pi) 自己共役になること（原稿 3.3 節）．
%       本関数は pi(x) q(x,y) = kappa(x,y) exp(-(U(x)+U(y))/2T) が x,y に対称である
%       ことでこれを満たす．したがって有向な rates を対称な重み W = Pi Q と測度 pi
%       の組に厳密に置き換えられる（原稿 3.3 節 (i)）．
%     Coifman & Lafon (2006) Diffusion maps, Appl. Comput. Harmon. Anal. 21
%       k 近傍 Gauss 核 kernelW から Laplace 型作用素を得る構成．原稿 2.2 節
%       では点群 Laplacian が重み付き Laplace 作用素に収束することの出典．
%     Banisch et al. (2020) Diffusion maps tailored to arbitrary non-degenerate Itô
%       processes, Appl. Comput. Harmon. Anal. 48
%       目標測度 pi を指定して核を重み付けする target-measure diffusion maps．
%       点の上での本構成はこれに一致する（原稿 3.3 節末尾）．原稿との違いは使い方の
%       向きで，Banisch らは点から測度を推定し，本研究は場が与える pi のもとで点を
%       設計変数にする．
%     Vaughn, Berry & Antil (2024) Appl. Comput. Harmon. Anal. 68
%       境界のある領域でも graph energy が Dirichlet 形式の一致推定量になること
%       （原稿 3.1 節）．定義域 [-1,1]^2 が境界を持つことの担保．
%     García Trillos, Gerlach, Hein & Slepčev (2020) Found. Comput. Math. 20
%       点群 Laplacian のスペクトル収束率（原稿 2.2 節）．
%       epsScale を返すのは，連続極限で 1/eps^2 倍して固有値を比較するため
%       （fcn_fieldgft の eigValScaled）．

arguments
    pts (:,2) double
    uval (:,1) double
    temperature (1,1) double {mustBePositive}
    numNeighbors (1,1) double {mustBePositive,mustBeInteger}
    mobility double = ones(size(pts,1),1)   % N×1 なら節点移動度 m_i（辺では (m_i+m_j)/2），N×N（疎）なら辺ごとの移動度 m_ij
end

numNodes = size(pts,1);

% --- k近傍グラフ（全点間距離から構成．N が小さいので直接計算）---
sqdist = sum(pts.^2,2) + sum(pts.^2,2).' - 2*(pts*pts.');
sqdist = max(sqdist,0);
dist = sqrt(sqdist);
[distSorted,idxSorted] = sort(dist,2);
nbrDist = distSorted(:,2:numNeighbors+1);   % 自分自身を除く
nbrIdx  = idxSorted(:,2:numNeighbors+1);

% Gauss 核の幅は近傍距離全体の中央値から定める
epsScale = median(nbrDist(:))*1.4;

rowsIdx = repmat((1:numNodes).',1,numNeighbors);
kernelVal = exp(-nbrDist.^2/epsScale^2);
kernelW = sparse(rowsIdx(:),nbrIdx(:),kernelVal(:),numNodes,numNodes);
kernelW = max(kernelW,kernelW.');            % 対称化
% 移動度：kappa_ij = kernel_ij * (m_i + m_j)/2．m は場（U）とは独立な物理量で，
% データ駆動推定の対象（main_mobility_estimation）．省略時は 1 で従来どおり
[mi,mj,mk] = find(kernelW);
if isvector(mobility)
    mustBePositive(mobility)
    kernelW = sparse(mi,mj,mk.*(mobility(mi)+mobility(mj))/2,numNodes,numNodes);
else                                          % 辺ごとの移動度（kernelW と同じ疎構造を仮定．堤防などの界面を表せる）
    me = full(mobility(sub2ind([numNodes numNodes],mi,mj)));
    mustBePositive(me)
    kernelW = sparse(mi,mj,mk.*me,numNodes,numNodes);
end

% --- ドリフト項を掛けて遷移レートへ（詳細釣り合い）---
[ii,jj,kk] = find(kernelW);
rates = kk.*exp(-(uval(jj)-uval(ii))/(2*temperature));
genQ = sparse(ii,jj,rates,numNodes,numNodes);
genL = genQ - spdiags(full(sum(genQ,2)),0,numNodes,numNodes);

% --- Gibbs 測度（対数領域で計算しオーバーフローを避ける）---
logPi = -uval/temperature;
logPi = logPi - max(logPi);
gibbsPi = exp(logPi);
gibbsPi = gibbsPi/sum(gibbsPi);

end
