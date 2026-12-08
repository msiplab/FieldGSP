classdef PredictorFactory
%PREDICTORFACTORY Create a Predictor from a method name. manuscriptSet(K) gives the full comparison set of the paper
%   Names: field+kappa_b | field+kappa | field kappa=1 | dist.+kappa | field modes K=<n> | dist. modes K=<n> | DMD on S
    methods (Static)
        function p = create(name)
            arguments
                name (1,1) string
            end
            tok = regexp(name,'^(field|dist\.) modes K=(\d+)$','tokens','once');
            if ~isempty(tok)
                src = "field"; if tok{1} == "dist.", src = "dist"; end
                p = fieldgsp.prediction.FixedModesPredictor(str2double(tok{2}),src); return
            end
            switch name
                case "field+kappa_b",  p = fieldgsp.prediction.RegionMobilityPredictor();
                case "field+kappa",    p = fieldgsp.prediction.UniformMobilityPredictor();
                case "field kappa=1",  p = fieldgsp.prediction.NominalPredictor();
                case "dist.+kappa",    p = fieldgsp.prediction.DistanceGraphPredictor();
                case "DMD on S",       p = fieldgsp.prediction.DmdOnSetPredictor();
                otherwise, error('fieldgsp:prediction:unknown','unknown method "%s"',name);
            end
        end
        function names = manuscriptSet(K)
            %MANUSCRIPTSET Same methods and order as legacy main_mobility_prediction (Klist = [K 2K 16])
            Klist = [K 2*K 16];
            names = ["field+kappa_b","field+kappa","field kappa=1","dist.+kappa", ...
                arrayfun(@(k) sprintf("field modes K=%d",k),Klist), arrayfun(@(k) sprintf("dist. modes K=%d",k),Klist),"DMD on S"];
        end
    end
end
