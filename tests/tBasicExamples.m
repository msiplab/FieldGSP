classdef tBasicExamples < FieldGspTestCase
%TBASICEXAMPLES Small examples that can be checked by hand (no golden data). Tests for a person to read and understand the contract of each component
%   Reading order: field → Chebyshev representation → basins → graph and detailed balance → GFT → mobility model → observation sets → estimation → errors → settings
    methods (Test)
        %% Field: the terrain is "slopes 0.8y − channel groove − 3 wells"
        function terrainIsSlopeFarFromChannelAndPits(tc)
            f = fieldgsp.field.TerrainPotential(0);
            % (x,y) = (-0.9, 0.9) is far from the channel (y ≈ -0.64) and from the wells (centers (-0.44,0.24),(0.24,0.5),(0.6,-0.1))
            tc.verifyEqual(f.value(-0.9,0.9),0.8*0.9,'AbsTol',1e-3);
        end
        function channelIsDeepestOnItsCenterline(tc)
            f = fieldgsp.field.TerrainPotential(0);
            x = -0.9; yc = f.channelCenter(x);                 % centerline y_c(x) = -0.64 + 0.12 sin(3x)
            tc.verifyEqual(f.channelDepth(x,yc),1.1,'AbsTol',1e-12);      % depth 1.1 at the center
            tc.verifyLessThan(f.channelDepth(x,yc+0.1),0.3);                % a Gaussian of width 0.06, so shallow 0.1 away
        end
        function channelSlopeLowersTheDownstreamSide(tc)
            % with chanSlope = 0.3 the channel depth is scaled by (1 + 0.3x): x = 1 is deeper than x = -1
            f = fieldgsp.field.TerrainPotential(0.3);
            tc.verifyEqual(f.channelDepth(1,f.channelCenter(1))/f.channelDepth(-1,f.channelCenter(-1)),1.3/0.7,'RelTol',1e-12);
        end
        function randomTerrainWithoutChannelIsSlopeMinusWells(tc)
            % in the nochannel family u = slope*y − Σ wells. At a point far from the wells only the slopes remain
            f = fieldgsp.field.RandomTerrain(1,"nochannel");
            far = [0.95 0.95];                                  % the well centers lie in [-0.8,0.8]^2
            if min(vecnorm(f.par.wells(:,1:2)-far,2,2)) > 0.5
                tc.verifyEqual(f.value(far(1),far(2)),f.par.slope*far(2),'AbsTol',1e-3);
            end
            tc.verifyFalse(f.par.hasChannel);
        end
        %% Chebyshev representation: coef(i+1,j+1) is the coefficient of T_i(x) T_j(y)
        function chebyshevCoefficientsOfSimplePolynomials(tc)
            % U = x y is T_1(x) T_1(y), so coef(2,2) = 1 and the others are 0
            cf = fieldgsp.field.ChebyshevField.fit(@(x,y) x.*y,4);
            expected = zeros(5); expected(2,2) = 1;
            tc.verifyEqual(cf.coef,expected,'AbsTol',1e-12);
            % U = 2x^2 - 1 = T_2(x), so coef(3,1) = 1
            cf = fieldgsp.field.ChebyshevField.fit(@(x,y) 2*x.^2-1,4);
            expected = zeros(5); expected(3,1) = 1;
            tc.verifyEqual(cf.coef,expected,'AbsTol',1e-12);
            tc.verifyEqual(cf.value(0.3,0.7),2*0.3^2-1,'AbsTol',1e-12);
        end
        %% Basins: the double-well field U = (x^2 - 1/4)^2 + y^2/10 has wells at x = ±1/2 and a saddle of height 1/16 at x = 0
        function twoWellsAreSeparatedOnlyIfBarrierExceedsThreshold(tc)
            cf = fieldgsp.field.ChebyshevField.fit(@(x,y) (x.^2-0.25).^2 + 0.1*y.^2,8);
            bp = fieldgsp.partition.BasinPartition(cf,0.05,60,0.03);   % threshold 0.03 < barrier 1/16
            tc.verifyEqual(bp.numBasin,2);
            tc.verifyEqual(sort(bp.minPos(:,1)).',[-0.5 0.5],'AbsTol',0.04);   % grid 60, so the grid points nearest to ±0.5
            tc.verifyEqual(bp.barrier,[1/16; 1/16],'AbsTol',0.005);
            tc.verifyEqual(bp.gibbsMass,[0.5; 0.5],'AbsTol',0.02);            % symmetric, so the mass is split in half
            bp1 = fieldgsp.partition.BasinPartition(cf,0.05,60,0.1);      % threshold 0.1 > barrier, so merged into one
            tc.verifyEqual(bp1.numBasin,1);
        end
        %% Graph: the smallest example, 3 points on a line, to check the transition rates and detailed balance by hand
        function threePointGeneratorByHand(tc)
            pts = [0 0; 1 0; 2 0]; uval = [0; 1; 0]; T = 0.5; k = 2;    % the middle one is high
            gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(k));
            [genL,kernelW,gibbsPi,epsScale] = gen.build(pts,uval,T);
            % neighbor distances are 1,2,1,1,1,2 → median 1, eps = 1.4
            tc.verifyEqual(epsScale,1.4,'AbsTol',1e-12);
            % kernel k_12 = exp(-1/1.4^2), k_13 = exp(-4/1.4^2), symmetric
            tc.verifyEqual(full(kernelW(1,2)),exp(-1/1.4^2),'RelTol',1e-12);
            tc.verifyEqual(full(kernelW),full(kernelW).');
            % transition rates q_12 = k_12 e^{-(1-0)/(2T)} = k_12 e^{-1}, q_21 = k_12 e^{+1}: going down is faster
            tc.verifyEqual(full(genL(1,2)),full(kernelW(1,2))*exp(-1),'RelTol',1e-12);
            tc.verifyEqual(full(genL(2,1)),full(kernelW(1,2))*exp(+1),'RelTol',1e-12);
            % row sums are 0 (conservation of probability), π ∝ e^{-U/T} = (1, e^{-2}, 1)
            tc.verifyEqual(full(sum(genL,2)),zeros(3,1),'AbsTol',1e-15);
            tc.verifyEqual(gibbsPi,[1; exp(-2); 1]/(2+exp(-2)),'RelTol',1e-12);
            % detailed balance π_1 q_12 = π_2 q_21
            tc.verifyEqual(full(gibbsPi(1)*genL(1,2)),full(gibbsPi(2)*genL(2,1)),'RelTol',1e-12);
        end
        %% GFT: the constant vector is the eigenvector of λ_0 = 0. Each mode decays as e^{-λ t}
        function gftOfThreePoints(tc)
            pts = [0 0; 1 0; 2 0]; uval = [0; 1; 0];
            g = fieldgsp.graph.FieldGFT.build(pts,uval,0.5,2);
            tc.verifyEqual(g.eigVal(1),0,'AbsTol',1e-12);
            tc.verifyEqual(g.basis(:,1),ones(3,1),'RelTol',1e-10);        % the constant 1 has unit norm in L²(π) (Σπ = 1)
            f0 = [1; 0; 0]; F = g.trajectory(f0,[0 1 100]);
            tc.verifyEqual(F(:,1),f0,'AbsTol',1e-10);                     % t = 0 is the initial value
            tc.verifyEqual(F(:,3),sum(g.gibbsPi.*f0)*ones(3,1),'AbsTol',1e-10);   % as t → ∞ all nodes reach the equilibrium value Σπ f0
        end
        %% Mobility model: 2 regions and a constant for "the boundary between region 1 and the others". Edge values: within a region → its constant, between regions → the boundary constant
        function regionModelAssignsEdgeValuesByHand(tc)
            lab = [1; 1; 2; 2]; mi = [1; 2; 2; 3; 3; 4]; mj = [2; 1; 3; 2; 4; 3];   % edges 1-2 (within region 1), 2-3 (boundary), 3-4 (within region 2)
            model = fieldgsp.mobility.RegionConstantModel(lab,[1 0]).at([4; 0.8; 0.2]);
            M = model.edgeMobility(zeros(4,2),mi,mj);
            tc.verifyEqual(full(M(1,2)),4); tc.verifyEqual(full(M(3,4)),0.8); tc.verifyEqual(full(M(2,3)),0.2);
            tc.verifyEqual(full(M),full(M).');
            % without a boundary constant (ifacePairs empty), between regions the harmonic mean 2·4·0.8/(4+0.8) is used
            model2 = fieldgsp.mobility.RegionConstantModel(lab).at([4; 0.8]);
            M2 = model2.edgeMobility(zeros(4,2),mi,mj);
            tc.verifyEqual(full(M2(2,3)),2*4*0.8/4.8,'RelTol',1e-12);
        end
        function leveeTruthByHand(tc)
            % points 1,2 are river, 3,4 are outside the channel: 4 within the river, 0.2 on the crossing edge, 0.8 outside the channel
            riverMask = [true; true; false; false]; mi = [1; 2; 2; 3; 3; 4]; mj = [2; 1; 3; 2; 4; 3];
            [M,info] = fieldgsp.mobility.LeveeTruth(0.2,riverMask).edgeMobility(zeros(4,2),mi,mj);
            tc.verifyEqual(full([M(1,2) M(2,3) M(3,4)]),[4 0.2 0.8],'AbsTol',1e-12);   % 0.8 is the harmonic mean 2·0.8·0.8/1.6 up to rounding
            tc.verifyEqual([info.numRiver info.numCross],[1 1]);
        end
        %% Observation sets: the coordinate-only rule starts from the point nearest to the origin and adds the farthest point
        function spreadRulePicksCenterThenCorner(tc)
            pts = [0 0; 1 1; -1 -1; 1 -1; -1 1];
            idx = fieldgsp.sampling.SamplingRuleFactory.select("spread",pts,2);
            tc.verifyEqual(idx(1),1);                        % the center comes first
            tc.verifyTrue(ismember(idx(2),2:5));             % next is one of the corners (tied at distance √2)
            rng(0); idxR = fieldgsp.sampling.SamplingRuleFactory.select("random",pts,3);
            tc.verifyEqual(numel(unique(idxR)),3); tc.verifyTrue(issorted(idxR));
        end
        function fieldRulePicksDeepestPointOfEachBasin(tc)
            % Placing 6 points on the double-well field (same as above), the field rule picks the lowest point in each well, one per well
            cf = fieldgsp.field.ChebyshevField.fit(@(x,y) (x.^2-0.25).^2 + 0.1*y.^2,8);
            bp = fieldgsp.partition.BasinPartition(cf,0.05,60,0.03);
            pts = [-0.5 0; -0.5 0.5; -0.3 0; 0.5 0; 0.5 -0.5; 0.3 0];
            uval = cf.value(pts(:,1),pts(:,2));
            idx = fieldgsp.sampling.SamplingRuleFactory.select("field",pts,2,'basinInfo',bp.toStruct(),'uval',uval);
            tc.verifyEqual(idx,[1; 4]);                      % the point at the bottom of each well
        end
        %% Estimation: on a small field, the mobility is recovered from noiseless observations
        function estimatorRecoversMobilityOnSmallCase(tc)
            rng(2); pts = 2*rand(16,2)-1; uval = 0.5*pts(:,2);          % field with slopes only
            lab = 1 + double(pts(:,1) > 0);                               % 2 regions, left and right
            gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(4));
            model = fieldgsp.mobility.RegionConstantModel(lab);
            est = fieldgsp.estimation.MobilityEstimator(pts,uval,0.2,gen,model);
            thetaTrue = [2; 0.5]; tList = 0.1*(1:30); idx = (1:16).'; f0 = rand(16,1);
            Y = est.simulate(thetaTrue,f0,tList,idx);
            thetaHat = est.fit(Y,f0,tList,idx);
            tc.verifyEqual(thetaHat,thetaTrue,'RelTol',1e-4);
            tc.verifyEqual(est.unpack(est.pack(thetaTrue)),thetaTrue,'RelTol',1e-12);
        end
        %% Definition of the errors: a perfect prediction gives 0, a constant prediction gives 1 by the definition of the denominator
        function metricsAreZeroForPerfectPrediction(tc)
            piN = [0.25; 0.25; 0.5]; f0 = [1; 2; 3]; F = [f0 2*f0];
            tc.verifyEqual(fieldgsp.experiment.Metrics.signalError(F,F,f0,piN),0);
            tc.verifyEqual(fieldgsp.experiment.Metrics.massError(F,F,f0,piN),0);
            feq = sum(piN.*f0); Fh = feq*ones(size(F));                   % predict only the equilibrium value
            tc.verifyEqual(fieldgsp.experiment.Metrics.signalError(Fh,F,f0,piN),1,'RelTol',1e-12);
        end
        %% Settings: with changes only the specified values
        function setupWithChangesOnlyTheGivenField(tc)
            s = fieldgsp.experiment.MobilitySetup(); s2 = s.with('numNeighbors',6,'temperature',0.1);
            tc.verifyEqual([s2.numNeighbors s2.temperature],[6 0.1]);
            tc.verifyEqual([s2.numNodes s2.chanSlope s2.depthDelta],[s.numNodes s.chanSlope s.depthDelta]);
            tc.verifyEqual(s.barrier(),s.temperature);
        end
        function predictorFactoryKnowsTheManuscriptMethods(tc)
            names = fieldgsp.prediction.PredictorFactory.manuscriptSet(5);
            tc.verifyEqual(numel(names),11); tc.verifyEqual(names(1),"field+kappa_b");
            p = fieldgsp.prediction.PredictorFactory.create("field modes K=10");
            tc.verifyClass(p,'fieldgsp.prediction.FixedModesPredictor'); tc.verifyEqual(p.numModes,10);
        end
    end
end
