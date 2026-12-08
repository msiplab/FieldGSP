classdef DmdOnSetPredictor < fieldgsp.prediction.Predictor
%DMDONSETPREDICTOR Exact DMD on the observation points S only ("DMD on S"). Predicts only the series on S (its target differs from the other methods)
    properties
        Ay double; idxS double
    end
    methods
        function obj = DmdOnSetPredictor()
            obj.name = "DMD on S";
        end
        function obj = fit(obj,~,Y,~,~,idxS)
            obj.Ay = Y(:,2:end)*pinv(Y(:,1:end-1)); obj.idxS = idxS;
        end
        function F = predict(obj,f0,tList)
            %PREDICT Return only the values on S (numel(idxS)×numel(tList)). f0 is the excitation on all points
            y = f0(obj.idxS); F = zeros(numel(obj.idxS),numel(tList));
            for j = 1:numel(tList), y = obj.Ay*y; F(:,j) = y; end
        end
        function Yf = forecast(obj,Y,tTest)
            y = Y(:,end); Yf = zeros(size(Y,1),numel(tTest));
            for j = 1:numel(tTest), y = obj.Ay*y; Yf(:,j) = y; end
        end
    end
end
