classdef MultiStartLsq
%MULTISTARTLSQ Nonlinear least squares with multiple starts (legacy fcn_fitmobility). Failures are reported as warnings
%   fit(resid,nPos,numParam,kappaInit,opts): the first nPos entries of z are log κ, the rest are linear parameters.
%   The starts set the positive parameters to kappaInit, 1, 1/kappaInit, three in all (Table 1 (e) of the paper); the solution with the smallest residual is returned.
%   Warning IDs: fieldgsp:lsq:startFailed / notConverged / atBound / allFailed (same meaning as in legacy fcn_fitmobility).
    properties
        logBound (1,1) double = 20     % bound at which the caller's unpack clips log κ
    end
    methods
        function [z,resNorm,zAll,rAll,info] = fit(obj,resid,nPos,numParam,kappaInit,opts)
            logBound = obj.logBound;
            starts = [kappaInit 1 1/kappaInit];
            zAll = zeros(numParam,numel(starts)); rAll = inf(1,numel(starts));
            info = struct('start',num2cell(starts),'exitflag',NaN,'message','','atBound',false);
            bt = warning('off','backtrace'); restoreBt = onCleanup(@() warning(bt)); %#ok<NASGU>
            for i = 1:numel(starts)
                z0 = [log(starts(i))*ones(nPos,1); zeros(numParam-nPos,1)];
                try
                    [zAll(:,i),rAll(i),~,exitflag,output] = lsqnonlin(resid,z0,[],[],opts);
                    info(i).exitflag = exitflag;
                    if exitflag <= 0
                        info(i).message = strtrim(extractBefore(string(output.message)+newline,newline));
                        warning('fieldgsp:lsq:notConverged', ...
                            'start kappa = %g: stopped without convergence (exitflag = %d, %d iterations, %d evaluations). %s', ...
                            starts(i),exitflag,output.iterations,output.funcCount,info(i).message);
                    end
                catch err
                    rAll(i) = inf;
                    info(i).message = string(err.message);
                    warning('fieldgsp:lsq:startFailed','start kappa = %g: stopped with an error and is discarded (%s)',starts(i),err.message);
                end
                info(i).atBound = any(abs(zAll(1:nPos,i)) >= logBound);
            end
            [resNorm,ib] = min(rAll); z = zAll(:,ib);
            for i = find([info.atBound] & ~isinf(rAll))
                if i == ib, which = ' (this solution was adopted)'; else, which = ' (solution not adopted)'; end
                warning('fieldgsp:lsq:atBound', ...
                    'start kappa = %g: parameter %s of the solution hit the bound kappa = exp(±%d)%s. Not identified', ...
                    starts(i),mat2str(find(abs(zAll(1:nPos,i)) >= logBound).'),logBound,which);
            end
            if all(isinf(rAll))
                warning('fieldgsp:lsq:allFailed','all 3 starts stopped with an error. The returned z is the zero vector (kappa ≡ 1) and is not an estimate');
            end
        end
    end
    methods (Static)
        function [x,resNorm,exitflag] = checked(fun,x0,opts,label,logBound)
            %CHECKED Call lsqnonlin once and warn when it did not converge and on extreme solutions (legacy fcn_lsqcheck)
            arguments
                fun function_handle
                x0 double
                opts
                label (1,1) string = "lsqnonlin"
                logBound (1,1) double = 20
            end
            [x,resNorm,~,exitflag,output] = lsqnonlin(fun,x0,[],[],opts);
            bt = warning('off','backtrace'); restoreBt = onCleanup(@() warning(bt)); %#ok<NASGU>
            if exitflag <= 0
                msg = strtrim(extractBefore(string(output.message)+newline,newline));
                warning('fieldgsp:lsq:notConverged','%s: stopped without convergence (exitflag = %d, %d iterations, %d evaluations). %s', ...
                    label,exitflag,output.iterations,output.funcCount,msg);
            end
            if any(abs(x(:)) >= logBound)
                warning('fieldgsp:lsq:extreme','%s: log parameter %s of the solution exceeded ±%g (value %s; not identified)', ...
                    label,mat2str(find(abs(x(:)) >= logBound).'),logBound,mat2str(exp(x(abs(x(:)) >= logBound)).',3));
            end
        end
        function opts = defaultOptions(maxFeval)
            %DEFAULTOPTIONS lsqnonlin settings of the paper (central differences, tolerances 1e-12 to 1e-14, 5000 evaluations)
            if nargin < 1, maxFeval = 5000; end
            opts = optimoptions('lsqnonlin','Display','off','FunctionTolerance',1e-14,'StepTolerance',1e-12, ...
                'OptimalityTolerance',1e-12,'MaxFunctionEvaluations',maxFeval,'FiniteDifferenceType','central');
            if maxFeval ~= 5000, opts.MaxIterations = max(400,ceil(maxFeval/10)); end
        end
    end
end
