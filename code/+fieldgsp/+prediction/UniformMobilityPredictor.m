classdef UniformMobilityPredictor < fieldgsp.prediction.Predictor
%UNIFORMMOBILITYPREDICTOR Trains a single κ on the field graph ("field+kappa"; control showing the need for per-region values)
    properties
        opts = []
        gft
    end
    methods
        function obj = UniformMobilityPredictor()
            obj.name = "field+kappa";
        end
        function obj = fit(obj,c,Y,f0Train,tTrain,idxS)
            opts = obj.opts; if isempty(opts), opts = fieldgsp.estimation.MultiStartLsq.defaultOptions(); end
            T = c.setup.temperature; N = size(c.pts,1);
            g = @(lk) fieldgsp.graph.FieldGFT.build(c.pts,c.uval,T,c.generator,[],exp(lk)*ones(N,1));
            resid = @(lk) Y(:) - reshape(g(lk).trajectory(f0Train,tTrain,idxS),[],1);
            lks = fieldgsp.estimation.MultiStartLsq.checked(resid,log(c.setup.kappaInit),opts,"uniform kappa");
            obj.kappaHat = exp(lks); obj.gft = g(lks);
        end
        function F = predict(obj,f0,tList)
            F = obj.gft.trajectory(f0,tList);
        end
    end
end
