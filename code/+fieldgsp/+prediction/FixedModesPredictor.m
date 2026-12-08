classdef FixedModesPredictor < fieldgsp.prediction.Predictor
%FIXEDMODESPREDICTOR DMD-type control that fixes the modes and trains only the decay rates ("field modes K=.." / "dist. modes K=..")
%   The first K columns of the basis V (orthonormal in the inner product <.,.>_w) are fixed as the dictionary, and the decay rates λ_1..λ_{K−1} of the modes are
%   trained from the observations by nonlinear least squares (the initial coefficients are eliminated by variable projection; legacy fcn_ratefit).
%   basisSource = "field" (nominal GFT, w = π) or "dist" (eigenvectors of the distance graph, w = 1).
    properties
        numModes (1,1) double = 10
        basisSource (1,1) string = "field"
        opts = []
        V double; lam double; w double
    end
    methods
        function obj = FixedModesPredictor(numModes,basisSource)
            if nargin >= 1, obj.numModes = numModes; end
            if nargin >= 2, obj.basisSource = basisSource; end
            if obj.basisSource == "field", obj.name = sprintf("field modes K=%d",obj.numModes);
            else, obj.name = sprintf("dist. modes K=%d",obj.numModes); end
        end
        function obj = fit(obj,c,Y,f0Train,tTrain,idxS)
            opts = obj.opts; if isempty(opts), opts = fieldgsp.estimation.MultiStartLsq.defaultOptions(); end
            K = obj.numModes;
            if obj.basisSource == "field"
                V = c.gftNom.basis(:,1:K); lam0 = c.gftNom.eigVal(1:K); w = c.gftTrue.gibbsPi(:);
            else
                [Vd,ld] = fieldgsp.prediction.DistanceGraphPredictor.laplacianModes(c);
                V = Vd(:,1:K); lam0 = ld(1:K); w = ones(size(c.pts,1),1);
            end
            VS = V(idxS,:); yv = Y(:);
            lsq = @(lam) fieldgsp.prediction.FixedModesPredictor.initialCoef(VS,lam,tTrain,Y);
            resid = @(lam) yv - reshape(VS*(exp(-lam(:)*tTrain).*lsq(lam)),[],1);
            lam0 = max(lam0(:),0); lam0(1) = 0;
            sFit = fieldgsp.estimation.MultiStartLsq.checked(@(ls) resid([0; exp(ls)*lam0(2:end)]),0,opts,sprintf('fixed modes K = %d, scale',K));
            lamInit = [0; exp(sFit)*lam0(2:end)];
            logl = fieldgsp.estimation.MultiStartLsq.checked(@(ll) resid([0; exp(ll)]),log(max(lamInit(2:end),1e-6)),opts,sprintf('fixed modes K = %d, decay rates',K));
            obj.lam = [0; exp(logl)]; obj.V = V; obj.w = w; obj.kappaHat = obj.lam;
        end
        function F = predict(obj,f0,tList)
            %PREDICT New excitation: c0 = Vᵀ diag(w) f0 (advanced with the trained decay rates)
            F = obj.V*(exp(-obj.lam*tList).*(obj.V.'*(obj.w(:).*f0)));
        end
        function Pf = forecast(obj,idxS,Y,tTrain,tTest)
            %FORECAST Look-ahead of the training record: advance the trained c0 to tTest (all points)
            c0 = fieldgsp.prediction.FixedModesPredictor.initialCoef(obj.V(idxS,:),obj.lam,tTrain,Y);
            Pf = obj.V*(exp(-obj.lam*tTest).*c0);
        end
    end
    methods (Static)
        function c0 = initialCoef(VS,lam,tList,Y)
            %INITIALCOEF Given the decay rates lam, solve for the initial coefficients c0 by linear least squares (variable projection)
            K = numel(lam); M = size(VS,1); J = numel(tList);
            Phi = zeros(M*J,K);
            for j = 1:J, Phi((j-1)*M+(1:M),:) = VS.*exp(-lam(:).'*tList(j)); end
            c0 = lsqminnorm(Phi,Y(:));
        end
    end
end
