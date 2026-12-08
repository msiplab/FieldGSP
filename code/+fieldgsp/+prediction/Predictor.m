classdef (Abstract) Predictor
%PREDICTOR Abstract class of methods that predict the motion of water from training data (the methods of legacy main_mobility_prediction)
%   Role of this component: trained on the observations Y = f(t_j)|_S (training data), it predicts f(t) on all points for any excitation f0 and times.
%   fit(c,Y,f0Train,tTrain,idxS) returns a trained copy, and predict(f0,tList) returns N×numel(tList).
%   name is the row name in the result tables (same strings as methods of the legacy script).
%   Concrete classes: RegionMobilityPredictor (proposed), UniformMobilityPredictor, NominalPredictor,
%   DistanceGraphPredictor, FixedModesPredictor, DmdOnSetPredictor. Created by PredictorFactory.
    properties
        name (1,1) string = ""
        kappaHat double = []      % summary such as the trained mobility (for display)
    end
    methods (Abstract)
        obj = fit(obj,c,Y,f0Train,tTrain,idxS)
        F = predict(obj,f0,tList)
    end
end
