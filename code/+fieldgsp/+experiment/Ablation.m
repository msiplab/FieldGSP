classdef Ablation
%ABLATION Change one setting or component at a time and tabulate the effect on the prediction error
%   Example: base = fieldgsp.experiment.MobilitySetup();
%            variants = {"k=6",{'numNeighbors',6}; "no levee",{'leveeMob',0.8}; "T=0.1",{'temperature',0.1}};
%            tbl = fieldgsp.experiment.Ablation.sweep(base,variants,'dt',0.05,'noiseRel',0.01,'predictors',"field+kappa_b",'sets',"greedy");
%   Each row gives ε_f (new excitation, all points) and ε_p of one variant. Variants are given as name-value pairs of MobilitySetup.with.
%   Passing 'fixedSet',idx uses the same observation points in all variants (only for variants with the same realization of the points).
%   Columns that prevent misreading: regionsSeen = regions contained in the observation set (when the nominal GFT changes with the variant, the greedy set changes too),
%   sigmaMin = smallest singular value of the sensitivity matrix at the true value (the smaller, the less identifiable; Proposition 2). A row where κ hits 2e-9 or 4.9e8
%   is read as: no observation point sees that region.
    methods (Static)
        function tbl = sweep(base,variants,varargin)
            pe = fieldgsp.experiment.PredictionExperiment();
            for q = 1:2:numel(varargin), pe.(varargin{q}) = varargin{q+1}; end
            rows = [{"base",{}}; variants];
            n = size(rows,1); name = strings(n,1); epsF = nan(n,1); epsP = nan(n,1); kappa = cell(n,1);
            seen = strings(n,1); sigmaMin = nan(n,1);
            for r = 1:n
                s = base.with(rows{r,2}{:}); c = s.build(); out = pe.run(c);
                name(r) = rows{r,1}; epsF(r) = out.E(1,1,3); epsP(r) = out.E(1,1,5); kappa{r} = out.kappaHat{1}(:).';
                if ~isempty(pe.fixedSet), idx = pe.fixedSet(:); else, idx = c.observationSet(out.useSets(1)); end
                seen(r) = strjoin(string(unique(c.lab(idx)).'),",");
                J = c.estimator().sensitivity(c.kappaRef,c.f0{1},out.tTrain,idx); sv = svd(J); sigmaMin(r) = sv(end);
            end
            tbl = table(name,epsF,epsP,seen,sigmaMin,kappa,'VariableNames',{'variant','eps_f','eps_p','regionsSeen','sigmaMin','kappaHat'});
        end
    end
end
