function [z,resNorm,zAll,rAll,info] = fcn_fitmobility(resid,nPos,numParam,kappaInit,opts)
%FCN_FITMOBILITY 移動度パラメータの非線形最小二乗（複数初期値から最良を採る）
%
%   [z,resNorm] = FCN_FITMOBILITY(resid,nPos,numParam,kappaInit,opts)
%     resid    : z → 残差ベクトル（z の先頭 nPos 個は log kappa，残りは傾きなど線形パラメータ）
%     初期値は正のパラメータを kappaInit, 1, 1/kappaInit の 3 通り（原稿では kappaInit = 2：表 1 (e)
%     「初期値 kappa ≡ 2, 1, 1/2 の最良解」），傾きは 0 とし，残差最小の解を返す（原稿 式(7)）．
%     雑音なしなら真の解で残差 0 なので，局所解は残差で判別できる．
%
%   [z,resNorm,zAll,rAll,info] = FCN_FITMOBILITY(...) は各初期値の解 zAll，残差 rAll と，
%     失敗の記録 info を返す．info は 1×3 の構造体配列で，各初期値について
%       start    : 初期値（正のパラメータの値）
%       exitflag : lsqnonlin の終了フラグ（1〜4 は収束，0 は反復・評価回数の上限，負は異常終了，
%                  エラーで止まったときは NaN）
%       message  : エラーの文面，または収束しなかったときの lsqnonlin の説明
%       atBound  : 解の log kappa が呼び出し側の上下限 ±20（kappa = 2.1e-9 または 4.9e8）に達したか
%
%   失敗は警告で表示する（2026-09-30 追加．解そのものは従来と同じ）：
%     fcn_fitmobility:startFailed   ある初期値で lsqnonlin がエラーで止まった（その初期値は捨てる）
%     fcn_fitmobility:notConverged  ある初期値で収束せずに終わった（反復・評価回数の上限など）
%     fcn_fitmobility:atBound       ある初期値の解の log kappa が上下限 ±20 に張り付いた（同定できていない）．
%                                   採った解が張り付いたときは，その旨も明記する
%     fcn_fitmobility:allFailed     3 つの初期値がすべてエラーで止まった．このとき z は 0 ベクトル
%                                   （kappa ≡ 1）のまま返るので，推定値として使ってはいけない
%
%   参考: main_mobility_estimation, main_mobility_prediction, main_mobility_realization_check
logBound = 20;                                   % 呼び出し側の unpack が log kappa を ±20 に切る
starts = [kappaInit 1 1/kappaInit];
zAll = zeros(numParam,numel(starts)); rAll = inf(1,numel(starts));
info = struct('start',num2cell(starts),'exitflag',NaN,'message','','atBound',false);
bt = warning('off','backtrace'); restoreBt = onCleanup(@() warning(bt));   % 警告は 1 行で出す
for i = 1:numel(starts)
    z0 = [log(starts(i))*ones(nPos,1); zeros(numParam-nPos,1)];
    try
        [zAll(:,i),rAll(i),~,exitflag,output] = lsqnonlin(resid,z0,[],[],opts);
        info(i).exitflag = exitflag;
        if exitflag <= 0
            info(i).message = strtrim(extractBefore(string(output.message)+newline,newline));
            warning('fcn_fitmobility:notConverged', ...
                '初期値 kappa = %g：収束せずに終了（exitflag = %d，反復 %d，評価 %d 回）．%s', ...
                starts(i),exitflag,output.iterations,output.funcCount,info(i).message);
        end
    catch err
        rAll(i) = inf;
        info(i).message = string(err.message);
        warning('fcn_fitmobility:startFailed','初期値 kappa = %g：エラーで停止したので捨てる（%s）', ...
            starts(i),err.message);
    end
    info(i).atBound = any(abs(zAll(1:nPos,i)) >= logBound);
end
[resNorm,ib] = min(rAll); z = zAll(:,ib);
for i = find([info.atBound] & ~isinf(rAll))
    if i == ib, which = '（この解を採った）'; else, which = '（採らなかった解）'; end
    warning('fcn_fitmobility:atBound', ...
        '初期値 kappa = %g の解のパラメータ %s が上下限 kappa = exp(±%d) に達した%s．同定できていない', ...
        starts(i),mat2str(find(abs(zAll(1:nPos,i)) >= logBound).'),logBound,which);
end
if all(isinf(rAll))
    warning('fcn_fitmobility:allFailed', ...
        '3 つの初期値がすべてエラーで停止した．返す z は 0 ベクトル（kappa ≡ 1）で，推定値ではない');
end
end
