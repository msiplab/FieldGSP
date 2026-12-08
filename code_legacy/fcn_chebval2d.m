function vals = fcn_chebval2d(coef,x,y)
%FCN_CHEBVAL2D 2次元チェビシェフ級数の評価（定義域 [-1,1]^2）
%
%   vals = FCN_CHEBVAL2D(coef,x,y) は
%       sum_{i,j} coef(i+1,j+1) * T_i(x) * T_j(y)
%   を点 (x,y) で評価する．x,y は同一サイズの配列．
%
%   参考: fcn_chebcoef2d

arguments
    coef double
    x double
    y double
end

nx = size(coef,1)-1;
ny = size(coef,2)-1;
xv = x(:); yv = y(:);

% T_i(x) を三項間漸化式で構成
tx = fcn_chebbasis(xv,nx);
ty = fcn_chebbasis(yv,ny);

vals = sum((tx*coef).*ty,2);
vals = reshape(vals,size(x));

end

function tmat = fcn_chebbasis(v,deg)
%FCN_CHEBBASIS チェビシェフ基底 T_0..T_deg を列に並べた行列
tmat = zeros(numel(v),deg+1);
tmat(:,1) = 1;
if deg >= 1
    tmat(:,2) = v;
end
for ideg = 3:deg+1
    tmat(:,ideg) = 2*v.*tmat(:,ideg-1) - tmat(:,ideg-2);
end
end
