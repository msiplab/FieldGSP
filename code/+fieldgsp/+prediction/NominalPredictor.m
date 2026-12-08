classdef NominalPredictor < fieldgsp.prediction.Predictor
%NOMINALPREDICTOR Nominal operator κ ≡ 1 (no training, "field kappa=1")
    properties
        gft
    end
    methods
        function obj = NominalPredictor()
            obj.name = "field kappa=1";
        end
        function obj = fit(obj,c,~,~,~,~)
            obj.gft = c.gftNom;
        end
        function F = predict(obj,f0,tList)
            F = obj.gft.trajectory(f0,tList);
        end
    end
end
