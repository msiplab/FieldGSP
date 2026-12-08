classdef RegionMobilityPredictor < fieldgsp.prediction.Predictor
%REGIONMOBILITYPREDICTOR Proposed method: trains the per-region mobility κ_rr and the bank κ_b on the field graph ("field+kappa_b")
%   If priorMu > 0, a weak prior sqrt(mu)‖Y‖ (log κ − mean log κ) is added to the residual (0 in the paper).
    properties
        priorMu (1,1) double = 0
        opts = []
        gft
    end
    methods
        function obj = RegionMobilityPredictor()
            obj.name = "field+kappa_b";
        end
        function obj = fit(obj,c,Y,f0Train,tTrain,idxS)
            est = c.estimator(); if ~isempty(obj.opts), est.opts = obj.opts; end
            nPos = est.numPositive();
            base = est.residual(Y,f0Train,tTrain,idxS);
            resid = @(z) [base(z); sqrt(obj.priorMu)*norm(Y(:))*(z(1:nPos)-mean(z(1:nPos)))];
            solver = fieldgsp.estimation.MultiStartLsq();
            z = solver.fit(resid,nPos,est.numParam(),est.kappaInit,est.opts);
            obj.kappaHat = est.unpack(z);
            obj.gft = est.gft(obj.kappaHat);
        end
        function F = predict(obj,f0,tList)
            F = obj.gft.trajectory(f0,tList);
        end
    end
end
