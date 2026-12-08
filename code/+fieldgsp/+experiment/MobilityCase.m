classdef MobilityCase
%MOBILITYCASE The assembled case: the "stage of the experiment" with the components built from the settings MobilitySetup (legacy main_mobility_estimation, Sections 1-4)
%   Built in the order field → Chebyshev representation → basins → regions → point process → edges → true mobility → nominal and true GFT → observation sets → excitations.
%   Random numbers are consumed in the same order as in the legacy script: rng(seedPoints) → points, rng(seedRandomSet) → random set → uniform excitation f0{1}.
%   All properties are public, so variants with replaced components (ablations) can be made with with*().
%   The comments (a)-(d) mark the steps of the procedure in the paper (Sec. 4; rows of Table 1). Step (e) is estimator() with EstimationExperiment and PredictionExperiment.
    properties (SetAccess = private)
        setup fieldgsp.experiment.MobilitySetup
        field                                   % fieldgsp.field.Field (analytic expression)
        cheb fieldgsp.field.ChebyshevField
        partition fieldgsp.partition.BasinPartition
        regions fieldgsp.partition.RegionLabels
        pts (:,2) double
        uval (:,1) double
        lab (:,1) double
        mi (:,1) double
        mj (:,1) double
        kernel fieldgsp.graph.KnnKernel
        generator fieldgsp.graph.LangevinGenerator
        truth fieldgsp.mobility.LeveeTruth
        MedgeTrue double                        % true edge mobility (sparse)
        mobNodeTrue (:,1) double
        kappaRef (:,1) double                   % reference values (region means and interface means) = true values
        model fieldgsp.mobility.RegionConstantModel
        gftNom fieldgsp.graph.FieldGFT
        gftTrue fieldgsp.graph.FieldGFT
        sets struct                             % name, rule, idx
        f0 cell                                 % {uniform random, Gaussian bump}
        f0name cell
    end
    methods
        function obj = MobilityCase(setup)
            obj.setup = setup; T = setup.temperature;
            rng(setup.seedPoints)
            % (a) field: the terrain U and its Chebyshev representation (T and the kernel k come from the setup)
            obj.field = fieldgsp.field.TerrainPotential(setup.chanSlope);
            obj.cheb = fieldgsp.field.ChebyshevField.fit(obj.field,setup.chebDegree,setup.chebNodes);
            % (b) regions: the basins of the gradient flow of U, merged below T
            obj.partition = fieldgsp.partition.BasinPartition(obj.cheb,T,setup.basinGrid,setup.barrier());
            % (c) discretization: the N points of mu_N and the field at the points
            obj.pts = 2*rand(setup.numNodes,2)-1;
            obj.uval = obj.cheb.value(obj.pts(:,1),obj.pts(:,2));
            % (b) regions, continued: split the channel into bed and slopes, and label the points
            obj.regions = fieldgsp.partition.RegionLabels(obj.partition,obj.cheb,setup.depthDelta);
            obj.lab = obj.regions.label(obj.pts);
            % (c) discretization, continued: join each point to its k nearest neighbors; the generator of Proposition 1
            obj.kernel = fieldgsp.graph.KnnKernel(setup.numNeighbors,setup.kernelScale);
            obj.generator = fieldgsp.graph.LangevinGenerator(obj.kernel);
            [obj.mi,obj.mj] = obj.kernel.edges(obj.pts);
            % True mobility (Table 1 (c); generates the data, unknown to the estimator) and the region-constant model fitted in (e)
            obj.truth = fieldgsp.mobility.LeveeTruth(setup.leveeMob,obj.lab==1);
            obj.truth.riverValue = setup.riverValue; obj.truth.outsideValue = setup.outsideValue;
            if ~isempty(setup.regionValues)                   % true value of each region (the channel-bed nodes are overwritten by riverValue)
                v = [setup.riverValue, setup.regionValues(:).']; assert(numel(v) == obj.regions.numRegion,'regionValues needs one value for each region other than the channel bed');
                obj.truth.nodeOutside = reshape(v(obj.lab),[],1);
            end
            [obj.MedgeTrue,info] = obj.truth.edgeMobility(obj.pts,obj.mi,obj.mj);
            obj.mobNodeTrue = info.mobNode;
            obj.model = fieldgsp.mobility.RegionConstantModel(obj.lab,setup.ifacePairs);
            obj.kappaRef = obj.referenceValues();
            % GFT of the nominal (kappa = 1) and the true operator
            obj.gftNom = fieldgsp.graph.FieldGFT.build(obj.pts,obj.uval,T,obj.generator,[]);
            obj.gftTrue = fieldgsp.graph.FieldGFT.build(obj.pts,obj.uval,T,obj.generator,[],obj.MedgeTrue);
            % (d) observation: the observation sets S (greedy, random, ...) and the excitations f0
            obj.sets = obj.buildSets();
            yc = -0.64 + 0.12*sin(3.0*(-0.6));
            obj.f0 = {rand(setup.numNodes,1), exp(-((obj.pts(:,1)+0.6).^2 + (obj.pts(:,2)-yc).^2)/(2*0.15^2))};
            obj.f0name = {'uniform random','Gaussian bump'};
        end
        function P = numRegion(obj), P = obj.regions.numRegion; end
        function n = numParam(obj), n = obj.numRegion() + size(obj.setup.ifacePairs,1) + 2*obj.setup.useTrend; end
        function idx = observationSet(obj,name)
            %OBSERVATIONSET Get an observation set by name ("greedy" etc.)
            k = find(startsWith(string({obj.sets.name}),name),1);
            assert(~isempty(k),'observation set "%s" does not exist',name);
            idx = obj.sets(k).idx;
        end
        function est = estimator(obj)
            %ESTIMATOR Estimator on this case (bundles the model, the generator and the initial value)
            est = fieldgsp.estimation.MobilityEstimator(obj.pts,obj.uval,obj.setup.temperature,obj.generator,obj.model, ...
                'kappaInit',obj.setup.kappaInit,'useTrend',obj.setup.useTrend);
        end
        function kappaRef = referenceValues(obj)
            %REFERENCEVALUES Regions: mean of the true node values; interfaces: mean of the true edge values (legacy script, Section 2)
            P = obj.numRegion(); ifacePairs = obj.setup.ifacePairs; N = size(obj.pts,1);
            kappaRef = zeros(obj.numParam(),1);
            for r = 1:P, kappaRef(r) = mean(obj.mobNodeTrue(obj.lab==r)); end
            for q = 1:size(ifacePairs,1)
                a = ifacePairs(q,1); b = ifacePairs(q,2);
                if b == 0, m = xor(obj.lab(obj.mi)==a,obj.lab(obj.mj)==a); else, m = (obj.lab(obj.mi)==a & obj.lab(obj.mj)==b) | (obj.lab(obj.mi)==b & obj.lab(obj.mj)==a); end
                kappaRef(P+q) = mean(nonzeros(obj.MedgeTrue(sub2ind([N N],obj.mi(m),obj.mj(m)))));
            end
        end
    end
    methods (Access = private)
        function sets = buildSets(obj)
            %BUILDSETS Observation sets (legacy script, Section 3). "field" is the deepest point of each region (legacy fcn_fieldset_local),
            %   "greedy" is the column-pivoted QR of the lowest K modes of the nominal GFT, "random" is a uniform draw with rng(seedRandomSet)
            K = obj.numRegion(); M = round(obj.setup.numSampleFactor*K);
            sets = struct('name',{},'rule',{},'idx',{});
            ctx = fieldgsp.sampling.SamplingRule.context('basinInfo',obj.partition.toStruct(),'basis',obj.gftNom.basis(:,1:K),'uval',obj.uval);
            for name = obj.setup.samplingRules
                switch name
                    case "field"
                        idx = zeros(K,1);
                        for r = 1:K, cand = find(obj.lab==r); [~,im] = min(obj.uval(cand)); idx(r) = cand(im); end
                        idx = sort(idx);
                        if M > K, idx = fieldgsp.sampling.SamplingRuleFactory.select("field",obj.pts,M,'basinInfo',ctx.basinInfo,'uval',obj.uval); end
                    case "random"
                        rng(obj.setup.seedRandomSet); idx = fieldgsp.sampling.SamplingRuleFactory.create("random").select(obj.pts,M,ctx);
                    otherwise
                        idx = fieldgsp.sampling.SamplingRuleFactory.create(name).select(obj.pts,M,ctx);
                end
                sets(end+1) = struct('name',sprintf('%-6s M=%d',name,M),'rule',name,'idx',idx); %#ok<AGROW>
            end
        end
    end
end
