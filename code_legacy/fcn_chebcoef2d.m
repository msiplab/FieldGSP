function [coef,gridX,gridY] = fcn_chebcoef2d(fieldFun,degree,opt)
%FCN_CHEBCOEF2D 2次元チェビシェフ係数を求める（定義域 [-1,1]^2）
%
%   coef = FCN_CHEBCOEF2D(fieldFun,degree) は，[-1,1]^2 上の関数 fieldFun を
%   次数 degree のチェビシェフ多項式で補間し，(degree+1)×(degree+1) の
%   係数行列 coef を返す．
%
%       U(x,y) ~ sum_{i,j} coef(i+1,j+1) * T_i(x) * T_j(y)
%
%   節点は Chebyshev--Gauss--Lobatto 点 x_k = cos(k*pi/degree)（端点 ±1 を含む，DCT-I に対応）を用いる．
%
%   coef = FCN_CHEBCOEF2D(fieldFun,degree,nodes="gauss") は，端点を含まない Chebyshev--Gauss 点
%   x_k = cos((k+1/2)*pi/(degree+1))，k = 0..degree（T_{degree+1} の零点，DCT-II に対応）で補間する
%   （2026-09-30 追加）．既定は nodes="lobatto" で従来と同じ係数を返す．どちらも次数 degree の補間多項式で，
%   係数行列の大きさは同じ．滑らかな場では両者の差は打ち切り誤差の程度にとどまるが，一致はしないので，
%   原稿の数値（nodes="lobatto" で計算）を再現するときは既定のまま使う．
%   滑らかな場に対して係数は指数的に減衰し，**場が有限個のパラメータで
%   表現される**．これは場の不確かさを係数空間上の分布として扱うための基盤となる．
%
%   参考: fcn_chebval2d, fcn_terrainpotential
%
%   原稿（ICASSP 2027, Field GSP）との対応
%     3.4 節         場 U を有限個の係数 c で表現する．打ち切り誤差 delta U は T に対して
%                    一様に小さくなければならない（重みが exp(±delta U/T) 倍されるため）
%     4.1 節 (a) 式(cheb)  U_P(x) = sum_{k1,k2<=P} c_{k1k2} T_{k1}(x1) T_{k2}(x2)，P = 64，
%                    4000 点での max|U - U_P| = 2.6e-5（delta U/T < 1e-3）
%
%   引用先の原著との対応
%     Trefethen (2019) Approximation Theory and Approximation Practice, SIAM
%       解析的な関数の Chebyshev 補間が幾何級数的かつ一様に収束すること（第 8 章）と，
%       Chebyshev–Gauss–Lobatto 点での補間（第 2 章）．「一様」収束を要求するのは
%       原稿 3.4 節の理由（場の誤差が指数の肩に乗る）による．

arguments
    fieldFun function_handle
    degree (1,1) double {mustBePositive,mustBeInteger}
    opt.nodes (1,1) string {mustBeMember(opt.nodes,["lobatto","gauss"])} = "lobatto"
end

if opt.nodes == "gauss"
    % Chebyshev--Gauss 節点（端点を含まない）と DCT-II 型の係数変換
    % c_j = (2 - delta_{j0})/(degree+1) * sum_k f_k cos(j*(k+1/2)*pi/(degree+1))
    n1 = degree + 1;
    nodes = cos(pi*((0:degree).'+0.5)/n1);
    [gridX,gridY] = meshgrid(nodes,nodes);
    vals = fieldFun(gridX,gridY);      % 行が y，列が x に対応
    [jj,kk] = meshgrid(0:degree,0:degree);      % jj:列(次数), kk:行(節点)
    tmat = (2/n1)*cos(jj.*(kk+0.5)*pi/n1);
    tmat(:,1) = tmat(:,1)/2;
    tmat = tmat.';                               % (次数)×(節点)
    coef = (tmat*vals*tmat.').';
    return
end

% Chebyshev--Gauss--Lobatto 節点
nodes = cos(pi*(0:degree).'/degree);
[gridX,gridY] = meshgrid(nodes,nodes);
vals = fieldFun(gridX,gridY);          % 行が y，列が x に対応

% 1次元の補間係数変換行列
% c_j = (2/(degree*gam_j)) * sum_k (1/gam_k) f_k cos(j*k*pi/degree)
gam = ones(degree+1,1); gam([1 end]) = 2;
[jj,kk] = meshgrid(0:degree,0:degree);          % jj:列(次数), kk:行(節点)
tmat = (2./(degree*gam(jj+1))).*(1./gam(kk+1)).*cos(jj.*kk*pi/degree);
tmat = tmat.';                                   % (次数)×(節点)

coef = tmat*vals*tmat.';   % y方向 × x方向 → coef(i+1,j+1) は T_i(y)T_j(x)
coef = coef.';             % coef(i+1,j+1) が T_i(x)T_j(y) となるよう転置

end
