classdef Metrics
%METRICS Definitions of the prediction errors (Sec. 5.3 of the paper)
%   signalError(Fh,F,f0,piN): ε_f = ‖F̂−F‖_F / ‖F − f_eq 1 1ᵀ‖_F, f_eq = Σ π f0 (error relative to the variation with the equilibrium value removed)
%   massError(Fh,F,f0,piN)  : ε_p = ‖Π(F̂−F)‖_1 / ‖Π(F − f_eq 1 1ᵀ)‖_1 (total amount of misplaced water)
    methods (Static)
        function e = signalError(Fh,F,f0,piN)
            e = norm(Fh-F,'fro')/norm(F-sum(piN.*f0),'fro');
        end
        function e = massError(Fh,F,f0,piN)
            e = sum(abs(piN.*(Fh-F)),'all')/sum(abs(piN.*(F-sum(piN.*f0))),'all');
        end
    end
end
