classdef PredictionExperiment
%PREDICTIONEXPERIMENT Prediction-error experiment against the oracle (legacy main_mobility_prediction)
%   Training: observe the excitation f0{1} on the observation set S at J times (uniform spacing dt, relative noise noiseRel, rng(seedNoise)).
%   Test: (1) look-ahead of the training record (t ≤ 3 t_J), (2) a new excitation f0{2} (t ∈ (0, 3 t_J]).
%   For each method Predictor, the signal error ε_f and the water-mass error ε_p are measured at all points (Metrics).
%   E(set, method, 1..5) = [T1 on S, T1 all, T2 all (these three are ε_f), T1 water, T2 water (ε_p)].
%   Ablation: replace predictors, restrict sets, change dt and noiseRel. Giving vertex indices in fixedSet fixes
%   the observation set (among variants with the same realization of the points, this separates the effect of the kernel or the temperature from the change of the set).
    properties
        dt (1,1) double = 0.05
        noiseRel (1,1) double = 0
        predictors (1,:) string = []       % [] means the full set of the paper (PredictorFactory.manuscriptSet)
        sets (1,:) string = []             % [] means all sets
        maxFeval (1,1) double = 5000
        verbose (1,1) logical = false
        fixedSet (:,1) double = []        % if nonempty, use these vertex indices as the observation set (for ablations that fix the set across variants)
    end
    methods
        function out = run(obj,c)
            s = c.setup; N = size(c.pts,1); K = c.numRegion();
            tTrain = obj.dt*(1:s.numTime); tTest = obj.dt*(s.numTime+1:3*s.numTime); tNew = obj.dt*(1:3*s.numTime);
            piN = c.gftTrue.gibbsPi(:); f0Train = c.f0{1}; f0New = c.f0{2};
            Ftrain = c.gftTrue.trajectory(f0Train,tTrain); Ftest = c.gftTrue.trajectory(f0Train,tTest); Fnew = c.gftTrue.trajectory(f0New,tNew);
            names = obj.predictors; if isempty(names), names = fieldgsp.prediction.PredictorFactory.manuscriptSet(K); end
            setNames = obj.sets; if isempty(setNames), setNames = string({c.sets.rule}); end
            opts = fieldgsp.estimation.MultiStartLsq.defaultOptions(obj.maxFeval);
            E = nan(numel(setNames),numel(names),5); kappaHat = cell(numel(setNames),1); Qall = cell(numel(setNames),1); Pall = Qall;
            if ~isempty(obj.fixedSet), setNames = "fixed"; end
            for is = 1:numel(setNames)
                if ~isempty(obj.fixedSet), idxS = obj.fixedSet(:); else, idxS = c.observationSet(setNames(is)); end
                M = numel(idxS);
                Y = Ftrain(idxS,:);
                rng(s.seedNoise); Y = Y + obj.noiseRel*std(Y(:))*randn(size(Y));
                P = cell(1,numel(names)); Q = cell(1,numel(names));
                for im = 1:numel(names)
                    p = fieldgsp.prediction.PredictorFactory.create(names(im));
                    if isprop(p,'opts'), p.opts = opts; end
                    p = p.fit(c,Y,f0Train,tTrain,idxS);
                    if im == 1, kappaHat{is} = p.kappaHat; end
                    if isa(p,'fieldgsp.prediction.DmdOnSetPredictor')
                        Yf = p.forecast(Y,tTest); Yn = p.predict(f0New,tNew);
                        E(is,im,1) = fieldgsp.experiment.Metrics.signalError(Yf,Ftest(idxS,:),f0Train,piN);
                        E(is,im,3) = fieldgsp.experiment.Metrics.signalError(Yn,Fnew(idxS,:),f0New,piN);
                        P{im} = Yf; Q{im} = Yn;
                    else
                        if isa(p,'fieldgsp.prediction.FixedModesPredictor'), P{im} = p.forecast(idxS,Y,tTrain,tTest);
                        else, P{im} = p.predict(f0Train,tTest); end
                        Q{im} = p.predict(f0New,tNew);
                        E(is,im,1) = fieldgsp.experiment.Metrics.signalError(P{im}(idxS,:),Ftest(idxS,:),f0Train,piN);
                        E(is,im,2) = fieldgsp.experiment.Metrics.signalError(P{im},Ftest,f0Train,piN);
                        E(is,im,3) = fieldgsp.experiment.Metrics.signalError(Q{im},Fnew,f0New,piN);
                        E(is,im,4) = fieldgsp.experiment.Metrics.massError(P{im},Ftest,f0Train,piN);
                        E(is,im,5) = fieldgsp.experiment.Metrics.massError(Q{im},Fnew,f0New,piN);
                    end
                    if obj.verbose
                        fprintf('%-8s %-18s %9.3g %9.3g %9.3g %9.3g %9.3g   %s\n',setNames(is),names(im),E(is,im,1),E(is,im,2),E(is,im,3),E(is,im,4),E(is,im,5),mat2str(round(p.kappaHat(:).',3)));
                    end
                end
                Qall{is} = Q; Pall{is} = P;
            end
            out = struct('E',E,'methods',{cellstr(names)},'useSets',setNames,'kappaHat',{kappaHat},'dt',obj.dt,'noiseRel',obj.noiseRel, ...
                'tTrain',tTrain,'tTest',tTest,'tNew',tNew,'Ftest',Ftest,'Fnew',Fnew,'f0Train',f0Train,'f0New',f0New,'piN',piN,'Qall',{Qall},'Pall',{Pall});
        end
    end
end
