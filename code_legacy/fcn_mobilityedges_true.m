function [medge,info] = fcn_mobilityedges_true(pts,mi,mj,leveeMob,riverMask,trendCoef)
%FCN_MOBILITYEDGES_TRUE 真の辺移動度 kappa_e(m,n)（原稿 5.1 節 表 1 (c)，図 3(b)．U とは独立に手で与える）
%
%   [medge,info] = FCN_MOBILITYEDGES_TRUE(pts,mi,mj,leveeMob,riverMask)
%     河川内どうしの辺：4（整備された河道）
%     河川外どうしの辺：節点移動度 0.8 + trendCoef·x（既定 trendCoef = 0，つまり一様 0.8）の調和平均
%     堤防の 0.2 は「河道境界には堤防がある」という人工構造物についての事前知識を表す（U からは読めない）
%     河川内と河川外をまたぐ辺：leveeMob（既定 0.2．堤防・河岸による交換の抑制）
%   riverMask（N×1 logical）で河川の範囲を与える．省略時は河道中心線から |x2 - yc| < 0.09．
%   主実験では推定モデルの河床領域（fcn_regionlabels：河道底から深さ 0.75 以内）を渡し，
%   推定モデルと真の移動度の幾何を一致させる（違いは河川外の偏りだけ）．
%   出力 medge は N×N の疎行列（(mi,mj) 上），info.inChannel は節点の河川内マスク，
%   info.mobNode は節点移動度（河川内 4，河川外は偏り）
%
%   参考: fcn_truemobility, fcn_edgelist, fcn_regionlabels, fcn_mobilityedges_model
arguments
    pts (:,2) double
    mi (:,1) double
    mj (:,1) double
    leveeMob (1,1) double {mustBePositive} = 0.2
    riverMask logical = false(0,1)
    trendCoef (2,1) double = [0; 0]        % 河川外の一次の偏り（補足資料の検討用．既定は偏りなし）
end
N = size(pts,1);
if isempty(riverMask)
    yc = -0.64 + 0.12*sin(3.0*pts(:,1)); inCh = abs(pts(:,2)-yc) < 0.09;
else
    inCh = riverMask(:);
end
mnode = 0.8 + pts*trendCoef; mnode(inCh) = 4.0;
vals = 2*mnode(mi).*mnode(mj)./(mnode(mi)+mnode(mj));   % 調和平均（直列伝導度）
both = inCh(mi) & inCh(mj); vals(both) = 4.0;
cross = xor(inCh(mi),inCh(mj)); vals(cross) = leveeMob;
medge = sparse(mi,mj,vals,N,N);
info.inChannel = inCh; info.leveeMob = leveeMob; info.numCross = nnz(cross)/2; info.numRiver = nnz(both)/2; info.mobNode = mnode;
end
