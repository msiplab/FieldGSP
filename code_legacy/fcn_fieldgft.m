function gftInfo = fcn_fieldgft(pts,uval,temperature,numNeighbors,numMode,mobility)
%FCN_FIELDGFT 点過程の実現から場のグラフフーリエ基底を構成する
%
%   gftInfo = FCN_FIELDGFT(pts,uval,temperature,numNeighbors,numMode,mobility)
%
%   点過程 mu_N = sum_n delta_{x_n} と場 U から Langevin 生成作用素を作り，
%   詳細釣り合いによる対称化 D_pi^{1/2} L D_pi^{-1/2} を固有分解して
%   グラフフーリエ基底を返す．基底は R^N で正規直交であり，帯域制限空間
%   PW_K は最初の K 本の張る部分空間である．
%
%   連続極限では生成作用素は 1/epsilon^2 倍して Langevin 作用素に収束するため，
%   点数 N を変えて比較する際は eigValScaled を用いる．
%
%   入力
%     pts,uval      : N×2 の点座標と各点でのポテンシャル値
%     temperature   : 温度 T
%     numNeighbors  : 近傍数 k
%     numMode       : 求める低周波モード数（既定 []．[] なら全モード）
%
%   出力 gftInfo（struct）
%     basis         : N×numMode のグラフフーリエ基底（L^2(pi) で正規直交）
%     basisSym      : 対称化作用素の固有ベクトル（R^N で正規直交）
%     eigVal        : numMode×1 の固有値 lambda（昇順，lambda_0 = 0）
%                     数式の添字は0始まり．配列添字との対応は eigVal(k+1) = lambda_k
%     eigValScaled  : lambda / epsilon^2（連続極限で比較可能な尺度）
%     gibbsPi       : Gibbs 測度
%     epsScale      : Gauss 核の幅
%
%   参考: fcn_langevingenerator, main_sampling_study
%
%   原稿（ICASSP 2027, Field GSP）との対応
%     3.3 節 (ii)    L = Pi^{-1}(D - W) の固有基底は L^2(pi) 正規直交（GFT 基底，V^T Pi V = I） → basis
%                    相似変換 S = Pi^{1/2} L Pi^{-1/2}（対称）を固有分解し，w_k → u_k = Pi^{-1/2} w_k
%                                                                              → symL, basisSym, basis
%     3.3 節 (iii)   マスター方程式 dp/dt = -L^T p（L^T = Pi L Pi^{-1}）と信号の発展 df/dt = -L f は
%                    p = Pi f で結ばれ，同じ GFT 係数で解ける
%     3.4 節 式(4)   h(L) f = sum_k h(lambda_k) <f,u_k>_pi u_k                  → basis, eigVal
%     4 章 式(7)     e^{-tL} = V e^{-t Lambda} V^T Pi は h_t(lambda) = e^{-t lambda} のフィルタ．
%                    推定では kappa ごとに本関数で固有分解し直す（1 評価 = 1 GFT）
%
%   引用先の原著との対応
%     Shuman et al. (2013) IEEE Signal Process. Mag. 30 / Ortega et al. (2018) Proc. IEEE 106
%       GFT・フィルタ・Paley–Wiener 空間 PW_K の標準的定義（原稿 2.1 節）．本関数は
%       それらの内積を R^N のユークリッド内積から L^2(pi) 内積に置き換えたもの．
%     Pavliotis (2014) Stochastic Processes and Applications, Springer
%       生成作用素の L^2(pi) 自己共役性．symL の対称性は詳細釣り合いにより厳密で，
%       (symL + symL')/2 は丸め誤差の除去に過ぎない（原稿 3.3 節 (ii)）．
%     Klus et al. (2018) J. Nonlinear Sci. 28
%       半群 exp(-tL) は確率的 Koopman 作用素で，GFT 基底はその固有関数．
%       低次モードは遅い緩和，高次は速い緩和に対応する（原稿 3.3 節 (iii)）．
%     Deuflhard & Weber (2005) Linear Algebra Appl. 398（PCCA+）
%       0 の近傍に集まる固有値の個数 = 準安定状態の個数．numMode 本の低次モードを取り，
%       スペクトルギャップ lambda_K/lambda_{K-1} で帯域 K = B を裏づける（前版の原稿；現行では 4.1 節 手順 (b)）．

arguments
    pts (:,2) double
    uval (:,1) double
    temperature (1,1) double {mustBePositive}
    numNeighbors (1,1) double {mustBePositive,mustBeInteger}
    numMode double = []
    mobility double = ones(size(pts,1),1)   % 節点移動度 N×1，または辺移動度 N×N（省略時 1）
end

numNodes = size(pts,1);
[genL,~,gibbsPi,epsScale] = fcn_langevingenerator(pts,uval,temperature,numNeighbors,mobility);

sqrtPi = sqrt(gibbsPi);
matDh  = spdiags(sqrtPi,0,numNodes,numNodes);
matDhi = spdiags(1./sqrtPi,0,numNodes,numNodes);
symL = matDh*genL*matDhi;
symL = (symL+symL.')/2;

if isempty(numMode) || numNodes <= 4000
    % 稠密固有分解．低周波側はゼロ近傍に密集するため反復法より確実である．
    [eigVec,eigRaw] = eig(full(symL),'vector');
    [eigRaw,order] = sort(eigRaw,'descend');   % 生成作用素は半負定値
    eigVec = eigVec(:,order);
    if ~isempty(numMode)
        eigVec = eigVec(:,1:numMode);
        eigRaw = eigRaw(1:numMode);
    end
else
    % 大規模時はシフト・インバートで 0 近傍を取る（-symL は半正定値）
    [eigVec,eigRaw] = eigs(-symL,numMode,-1e-8);
    eigRaw = -diag(eigRaw);
    [eigRaw,order] = sort(eigRaw,'descend');
    eigVec = eigVec(:,order);
end

eigVal = -eigRaw;
eigVal(1) = max(eigVal(1),0);

% 生成作用素は L^2(pi) で自己共役である．固有関数 u = D_pi^{-1/2} v を
% L^2(pi) で正規化して返す．これが場の上のグラフフーリエ基底であり，
% u_1 は定数（直流），低次のモードは準安定な集水域を分離する．
basis = matDhi*eigVec;
basis = basis./vecnorm(sqrtPi.*basis);
basis = basis.*sign(sum(basis,1) + eps);   % 符号を固定する

gftInfo = struct('basis',basis,'basisSym',eigVec,'eigVal',eigVal, ...
    'eigValScaled',eigVal/epsScale^2,'gibbsPi',gibbsPi,'epsScale',epsScale);

end
