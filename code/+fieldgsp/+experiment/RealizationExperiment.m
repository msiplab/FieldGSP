classdef RealizationExperiment
%REALIZATIONEXPERIMENT Check the reproducibility of the mobility estimation over realizations of the points (legacy main_mobility_realization_check, the supplement Part A)
%   For each seed 1..numSeed the points are placed anew, and for each observation set (field rule, greedy, random; M = K) the estimation error, the smallest
%   singular value of the sensitivity matrix, and the prediction errors for the new excitation and the look-ahead are recorded. Random numbers are consumed in the same order as in the legacy script:
%     rng(seed) → points → uniform excitation f0 → for each rule [randperm of the random set →] randn of the observation noise (drawn even when the noise is 0)
%   The setup of run(setup) is a MobilitySetup (chanSlope, T, N, k, depthDelta, leveeMob, ifacePairs, numTime, kappaInit are used).
    properties
        numSeed (1,1) double = 10
        dt (1,1) double = 0.5
        noiseRel (1,1) double = 0
        rules (1,:) string = ["field","greedy","random"]
        verbose (1,1) logical = false
    end
    methods
        function out = run(obj,setup)
            s = setup; T = s.temperature; N = s.numNodes; nR = numel(obj.rules);
            field = fieldgsp.field.TerrainPotential(s.chanSlope);
            cheb = fieldgsp.field.ChebyshevField.fit(field,s.chebDegree,s.chebNodes);
            partition = fieldgsp.partition.BasinPartition(cheb,T,s.basinGrid,s.barrier());
            regions = fieldgsp.partition.RegionLabels(partition,cheb,s.depthDelta); K = regions.numRegion;
            B = K + size(s.ifacePairs,1); kernel = fieldgsp.graph.KnnKernel(s.numNeighbors,s.kernelScale);
            gen = fieldgsp.graph.LangevinGenerator(kernel);
            tList = obj.dt*(1:s.numTime); tTest = obj.dt*(s.numTime+1:3*s.numTime); tNew = obj.dt*(1:3*s.numTime);
            ycB = -0.64 + 0.12*sin(3.0*(-0.6));
            z = nan(obj.numSeed,nR);
            relErr = z; sigMin = z; resNorm = z; meetsAll = z; errNewF = z; errNewP = z; errFcF = z; errFcP = z;
            relErrB = nan(obj.numSeed,nR,B); kappaHat = cell(obj.numSeed,nR);
            for seed = 1:obj.numSeed
                rng(seed)
                pts = 2*rand(N,2)-1; uval = cheb.value(pts(:,1),pts(:,2));
                lab = regions.label(pts);
                if any(accumarray(lab,1,[K 1])==0), if obj.verbose, fprintf('seed %d: a region has no points, skipped\n',seed); end, continue, end
                [mi,mj] = kernel.edges(pts);
                truth = fieldgsp.mobility.LeveeTruth(s.leveeMob,lab==1); truth.riverValue = s.riverValue; truth.outsideValue = s.outsideValue;
                [MedgeTrue,tInfo] = truth.edgeMobility(pts,mi,mj); mobTrue = tInfo.mobNode;
                kappaTrue = zeros(B,1); for r = 1:K, kappaTrue(r) = mean(mobTrue(lab==r)); end
                for q = 1:size(s.ifacePairs,1)
                    a = s.ifacePairs(q,1); b = s.ifacePairs(q,2);
                    if b == 0, m = xor(lab(mi)==a,lab(mj)==a); else, m = (lab(mi)==a & lab(mj)==b) | (lab(mi)==b & lab(mj)==a); end
                    kappaTrue(K+q) = mean(nonzeros(MedgeTrue(sub2ind([N N],mi(m),mj(m)))));
                end
                model = fieldgsp.mobility.RegionConstantModel(lab,s.ifacePairs);
                est = fieldgsp.estimation.MobilityEstimator(pts,uval,T,gen,model,'kappaInit',s.kappaInit);
                gftNom = fieldgsp.graph.FieldGFT.build(pts,uval,T,gen,[]); gftTrue = fieldgsp.graph.FieldGFT.build(pts,uval,T,gen,[],MedgeTrue);
                f0 = rand(N,1);
                f0New = exp(-((pts(:,1)+0.6).^2 + (pts(:,2)-ycB).^2)/(2*0.15^2));
                piN = gftTrue.gibbsPi(:);
                Fnew = gftTrue.trajectory(f0New,tNew); Ftest = gftTrue.trajectory(f0,tTest);
                ctx = fieldgsp.sampling.SamplingRule.context('basis',gftNom.basis(:,1:K));
                for ir = 1:nR
                    switch obj.rules(ir)
                        case "field",  idxS = zeros(K,1); for r = 1:K, cand = find(lab==r); [~,im] = min(uval(cand)); idxS(r) = cand(im); end; idxS = sort(idxS);
                        otherwise,     idxS = fieldgsp.sampling.SamplingRuleFactory.create(obj.rules(ir)).select(pts,K,ctx);
                    end
                    Y = gftTrue.trajectory(f0,tList,idxS);
                    Y = Y + obj.noiseRel*std(Y(:))*randn(size(Y));
                    [kHat,rn1] = est.fit(Y,f0,tList,idxS);
                    resNorm(seed,ir) = sqrt(rn1)/norm(Y(:));
                    Jm = est.sensitivity(kappaTrue,f0,tList,idxS);
                    relErr(seed,ir) = norm(kHat-kappaTrue)/norm(kappaTrue); relErrB(seed,ir,:) = abs(kHat-kappaTrue)./max(abs(kappaTrue),1e-6);
                    sigMin(seed,ir) = min(svd(Jm)); meetsAll(seed,ir) = all(accumarray(lab(idxS),1,[K 1])>0);
                    gHat = est.gft(kHat);
                    Qn = gHat.trajectory(f0New,tNew); Pf = gHat.trajectory(f0,tTest);
                    errNewF(seed,ir) = fieldgsp.experiment.Metrics.signalError(Qn,Fnew,f0New,piN); errNewP(seed,ir) = fieldgsp.experiment.Metrics.massError(Qn,Fnew,f0New,piN);
                    errFcF(seed,ir) = fieldgsp.experiment.Metrics.signalError(Pf,Ftest,f0,piN); errFcP(seed,ir) = fieldgsp.experiment.Metrics.massError(Pf,Ftest,f0,piN);
                    kappaHat{seed,ir} = kHat;
                    if obj.verbose
                        fprintf('%4d  %-6s  %d      %.3f    %.3f    %.3f    %.3f    %.1e    %.1e   %s\n',seed,obj.rules(ir),meetsAll(seed,ir), ...
                            errNewF(seed,ir),errNewP(seed,ir),errFcF(seed,ir),errFcP(seed,ir),sigMin(seed,ir),resNorm(seed,ir),mat2str(round(kHat.',3)));
                    end
                end
            end
            out = struct('relErr',relErr,'relErrB',relErrB,'sigMin',sigMin,'resNorm',resNorm,'meetsAll',meetsAll,'ruleList',obj.rules, ...
                'numSeed',obj.numSeed,'dt',obj.dt,'numTime',s.numTime,'noiseRel',obj.noiseRel,'errNewF',errNewF,'errNewP',errNewP, ...
                'errFcF',errFcF,'errFcP',errFcP,'kappaHat',{kappaHat});
        end
    end
end
