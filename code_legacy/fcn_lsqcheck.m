function [x,resNorm,exitflag] = fcn_lsqcheck(fun,x0,opts,label,logBound)
%FCN_LSQCHECK lsqnonlin を呼び，収束しなかったときと解が極端な値になったときに警告を出す
%
%   [x,resNorm,exitflag] = FCN_LSQCHECK(fun,x0,opts,label,logBound)
%     fun, x0, opts : lsqnonlin(fun,x0,[],[],opts) と同じ（制約なし）
%     label         : 警告に添える推定の名前（例 "一様 kappa"）
%     logBound      : x が log スケールの正値パラメータのとき，|x| がこの値以上なら警告する
%                     （既定 20：kappa = 2.1e-9 または 4.9e8．Inf なら調べない）
%
%   解 x と残差は lsqnonlin の戻り値そのもの（2026-09-30 追加．計算は従来の lsqnonlin の直接呼び出しと
%   同じで，警告を足すだけ）．エラーはそのまま呼び出し側に伝える．警告の ID：
%     fcn_lsqcheck:notConverged  収束せずに終了（exitflag ≤ 0：反復・評価回数の上限など）
%     fcn_lsqcheck:extreme       log パラメータの解が ±logBound を超えた（同定できていない）
%
%   参考: fcn_fitmobility, main_mobility_prediction
arguments
    fun function_handle
    x0 double
    opts
    label (1,1) string = "lsqnonlin"
    logBound (1,1) double = 20
end
[x,resNorm,~,exitflag,output] = lsqnonlin(fun,x0,[],[],opts);
bt = warning('off','backtrace'); restoreBt = onCleanup(@() warning(bt));   % 警告は 1 行で出す
if exitflag <= 0
    msg = strtrim(extractBefore(string(output.message)+newline,newline));
    warning('fcn_lsqcheck:notConverged','%s：収束せずに終了（exitflag = %d，反復 %d，評価 %d 回）．%s', ...
        label,exitflag,output.iterations,output.funcCount,msg);
end
if any(abs(x(:)) >= logBound)
    warning('fcn_lsqcheck:extreme','%s：解の log パラメータ %s が ±%g を超えた（値 %s．同定できていない）', ...
        label,mat2str(find(abs(x(:)) >= logBound).'),logBound,mat2str(exp(x(abs(x(:)) >= logBound)).',3));
end
end
