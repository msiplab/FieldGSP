classdef SamplingStudy
%SAMPLINGSTUDY Main experiment of the previous version: field-based design of sampling sets (legacy main_sampling_study, the supplement Part B)
%   Question: can a sampling set that recovers bandlimited signals be determined from the field alone, before the graph is built?
%     1. Count the metastable regions from the field alone and set the bandwidth K = number of regions
%     2. Point process → GFT. Check that the low-order modes correspond one-to-one to the regions and that a spectral gap follows (modeEnergy)
%     3. Error amplification factor γ = sqrt(tr((AᵀA)⁻¹)/K), A = V_K(S,:), of the rules random/spread/field/greedy
%     4. Relative reconstruction error of bandlimited signals (noise σ)
%     5. The point placement N determines the spectral error and the amplification factor at the same time (includePlacementStudy, takes time)
%   Random numbers are consumed in the same order as in the legacy script: rng(7) → points → initial vector of eigs → rng(1000+im) → random sets →
%   rng(23) → noise → rng(11) → reference points → rng(5) → candidate points → rng(600+it)/rng(700+it).
%   The output is a struct with the same names as the legacy sampling_study.mat.
    properties
        numNodes (1,1) double = 7200
        temperature (1,1) double = 0.07
        numNeighbors (1,1) double = 10
        chebDegree (1,1) double = 64
        numMode (1,1) double = 12
        sampleList (1,:) double = [5 6 8 10 12 15 20]
        numTrialRand (1,1) double = 400
        ruleList (1,:) string = ["random" "spread" "field" "greedy"]
        noiseStd (1,1) double = 0.10
        includePlacementStudy (1,1) logical = true
        nodeList (1,:) double = [200 400 800 1600]
        numRef (1,1) double = 7200
        numTrialPlace (1,1) double = 20
        verbose (1,1) logical = false
    end
    methods
        function out = run(obj)
            T = obj.temperature; k = obj.numNeighbors;
            rng(7)
            field = fieldgsp.field.TerrainPotential(0);
            cheb = fieldgsp.field.ChebyshevField.fit(field,obj.chebDegree);
            partition = fieldgsp.partition.BasinPartition(cheb,T,240,T);
            basinInfo = partition.toStruct(); numBand = partition.numBasin;
            %% 2. Point process, graph, GFT
            pts = 2*rand(obj.numNodes,2)-1;
            uval = cheb.value(pts(:,1),pts(:,2));
            gft = fieldgsp.graph.FieldGFT.build(pts,uval,T,k,obj.numMode);
            basisK = gft.basis(:,1:numBand);
            labelPts = partition.labelAt(pts); labelPts = labelPts(:);
            modeEnergy = zeros(numBand+2,numBand);
            for m = 1:numBand+2
                vec = gft.basis(:,m); vec = vec/norm(vec);
                for ib = 1:numBand, modeEnergy(m,ib) = sum(vec(labelPts==ib).^2); end
            end
            %% 3. Comparison of the sampling rules
            sampleList = obj.sampleList; ruleList = obj.ruleList; nM = numel(sampleList); nRu = numel(ruleList);
            ampErr = zeros(nM,nRu); sigMin = zeros(nM,nRu); randStat = zeros(nM,3); setStore = cell(nM,nRu);
            idxRandFail = []; ampRandFail = [];
            ctx = fieldgsp.sampling.SamplingRule.context('basinInfo',basinInfo,'basis',basisK,'uval',uval);
            for im = 1:nM
                numSample = sampleList(im);
                for ir = 1:nRu
                    rule = fieldgsp.sampling.SamplingRuleFactory.create(ruleList(ir));
                    if ruleList(ir) == "random"
                        rng(1000+im)
                        ampTrial = zeros(obj.numTrialRand,1);
                        for it = 1:obj.numTrialRand
                            idxS = rule.select(pts,numSample,ctx);
                            [sg,ap] = fieldgsp.experiment.SamplingStudy.setQuality(basisK,idxS);
                            ampTrial(it) = ap;
                            if it == 1, setStore{im,ir} = idxS; sigMin(im,ir) = sg; end
                            if im == 1 && ap > 10 && isempty(idxRandFail), idxRandFail = idxS; ampRandFail = ap; end
                        end
                        randStat(im,:) = [median(ampTrial) prctile(ampTrial,90) mean(ampTrial > 10)];
                        ampErr(im,ir) = median(ampTrial);
                    else
                        idxS = rule.select(pts,numSample,ctx);
                        [sigMin(im,ir),ampErr(im,ir)] = fieldgsp.experiment.SamplingStudy.setQuality(basisK,idxS);
                        setStore{im,ir} = idxS;
                    end
                end
            end
            %% 4. Reconstruction of bandlimited signals
            coefTrue = 1./(1:numBand).'; coefTrue = coefTrue/norm(coefTrue);
            sigTrue = basisK*coefTrue;
            rng(23)
            noiseAll = obj.noiseStd*randn(obj.numNodes,1);
            errRel = obj.noiseStd*sqrt(numBand)*ampErr;
            idxDemo = setStore{1,ruleList=="field"};
            coefDemo = basisK(idxDemo,:)\(sigTrue(idxDemo)+noiseAll(idxDemo));
            sigDemo = basisK*coefDemo;
            errDemo = norm(coefDemo-coefTrue);
            out = struct('pts',pts,'uval',uval,'chebCoef',cheb.coef,'basinInfo',basinInfo,'gft',gft.toStruct(),'basisK',basisK,'numBand',numBand, ...
                'temperature',T,'numNeighbors',k,'labelPts',labelPts,'sampleList',sampleList,'ruleList',ruleList,'ampErr',ampErr,'sigMin',sigMin, ...
                'randStat',randStat,'setStore',{setStore},'errRel',errRel,'coefTrue',coefTrue,'sigTrue',sigTrue,'noiseStd',obj.noiseStd, ...
                'noiseAll',noiseAll,'modeEnergy',modeEnergy,'idxDemo',idxDemo,'sigDemo',sigDemo,'errDemo',errDemo,'idxRandFail',idxRandFail,'ampRandFail',ampRandFail);
            if ~obj.includePlacementStudy, return, end
            %% 5. One placement determines the two errors
            nodeList = obj.nodeList; nN = numel(nodeList);
            rng(11)
            ptsRef = 2*rand(obj.numRef,2)-1; uvalRef = cheb.value(ptsRef(:,1),ptsRef(:,2));
            gftRef = fieldgsp.graph.FieldGFT.build(ptsRef,uvalRef,T,k,numBand+1);
            lamRef = gftRef.eigValScaled(2:numBand);
            rng(5)
            poolPts = 2*rand(6000,2)-1; poolU = cheb.value(poolPts(:,1),poolPts(:,2));
            specField = zeros(nN,1); ampFieldN = zeros(nN,1); specRand = zeros(nN,2); ampRandN = zeros(nN,1);
            for in = 1:nN
                numPlace = nodeList(in);
                idxPlace = fieldgsp.sampling.SamplingRuleFactory.select("fieldcover",poolPts,numPlace,'basinInfo',basinInfo,'uval',poolU);
                ptsF = poolPts(idxPlace,:); uvalF = poolU(idxPlace);
                gftF = fieldgsp.graph.FieldGFT.build(ptsF,uvalF,T,k,numBand+1);
                specField(in) = max(abs(log(gftF.eigValScaled(2:numBand)./lamRef)));
                idxObs = fieldgsp.sampling.SamplingRuleFactory.select("field",ptsF,2*numBand,'basinInfo',basinInfo,'uval',uvalF);
                [~,ampFieldN(in)] = fieldgsp.experiment.SamplingStudy.setQuality(gftF.basis(:,1:numBand),idxObs);
                specTrial = zeros(obj.numTrialPlace,1); ampTrial = zeros(obj.numTrialPlace,1);
                for it = 1:obj.numTrialPlace
                    rng(600+it)
                    ptsR = 2*rand(numPlace,2)-1; uvalR = cheb.value(ptsR(:,1),ptsR(:,2));
                    gftR = fieldgsp.graph.FieldGFT.build(ptsR,uvalR,T,k,numBand+1);
                    specTrial(it) = max(abs(log(gftR.eigValScaled(2:numBand)./lamRef)));
                    rng(700+it)
                    [~,ampTrial(it)] = fieldgsp.experiment.SamplingStudy.setQuality(gftR.basis(:,1:numBand), ...
                        fieldgsp.sampling.SamplingRuleFactory.select("random",ptsR,2*numBand));
                end
                specRand(in,:) = [median(specTrial) prctile(specTrial,90)];
                ampRandN(in) = median(ampTrial);
            end
            out.nodeList = nodeList; out.specField = specField; out.specRand = specRand; out.ampFieldN = ampFieldN; out.ampRandN = ampRandN;
        end
    end
    methods (Static)
        function [sigMinVal,ampVal] = setQuality(basisK,idxS)
            %SETQUALITY Smallest singular value and error amplification factor γ = sqrt(Σ σ_i^{-2}/K) of a sampling set (inf if it is not a uniqueness set)
            matA = basisK(idxS,:);
            numBand = size(basisK,2);
            sv = svd(matA);
            if numel(sv) < numBand || min(sv) < 1e-12
                sigMinVal = 0; ampVal = inf;
            else
                sigMinVal = min(sv); ampVal = sqrt(sum(1./sv.^2)/numBand);
            end
        end
    end
end
