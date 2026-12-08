classdef DistanceGraphPredictor < fieldgsp.prediction.Predictor
%DISTANCEGRAPHPREDICTOR Distance-weighted graph (k_mn only, without U) with a single trained diffusion speed κ ("dist.+kappa")
%   The eigendecomposition of the combinatorial Laplacian L_d = D − W_d (Euclidean inner product) gives f(t) = V_d e^{−κΛ_d t} V_dᵀ f0.
%   The equilibrium is the uniform distribution, not a Gibbs measure (the control of Sec. 5.3 of the paper).
    properties
        opts = []
        Vd double; ld double; kappa double
    end
    methods
        function obj = DistanceGraphPredictor()
            obj.name = "dist.+kappa";
        end
        function obj = fit(obj,c,Y,f0Train,tTrain,idxS)
            opts = obj.opts; if isempty(opts), opts = fieldgsp.estimation.MultiStartLsq.defaultOptions(); end
            [obj.Vd,obj.ld] = fieldgsp.prediction.DistanceGraphPredictor.laplacianModes(c);
            trajD = @(kap,f0,tL,idx) obj.Vd(idx,:)*(exp(-kap*obj.ld(:)*tL).*(obj.Vd.'*f0));
            residD = @(lk) Y(:) - reshape(trajD(exp(lk),f0Train,tTrain,idxS),[],1);
            lkd = fieldgsp.estimation.MultiStartLsq.checked(residD,0,opts,"distance-graph kappa");
            obj.kappa = exp(lkd); obj.kappaHat = obj.kappa;
        end
        function F = predict(obj,f0,tList)
            F = obj.Vd*(exp(-obj.kappa*obj.ld(:)*tList).*(obj.Vd.'*f0));
        end
    end
    methods (Static)
        function [Vd,ld] = laplacianModes(c)
            %LAPLACIANMODES Eigendecomposition of the combinatorial Laplacian of the distance kernel alone (the kernel is built with U = 0)
            N = size(c.pts,1);
            [~,kernelW] = c.generator.build(c.pts,zeros(N,1),c.setup.temperature);
            Ld = diag(sum(kernelW,2)) - full(kernelW);
            [Vd,ld] = eig((Ld+Ld.')/2,'vector'); [ld,od] = sort(ld,'ascend'); Vd = Vd(:,od); ld = max(ld,0);
        end
    end
end
