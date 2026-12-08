classdef MobilitySetup
%MOBILITYSETUP Settings of the mobility estimation experiment (a value object corresponding to the "parameters" section of legacy main_mobility_estimation)
%   Role of this component: collect the numbers and the choice of components that define the experiment in one place; ablations make copies with changed values.
%   The defaults are the settings of the paper. build() returns a MobilityCase with the components assembled.
%   Example: s = fieldgsp.experiment.MobilitySetup();  c = s.build();
%            s2 = s.with('numNeighbors',6);            % settings with only the number of neighbors changed
    properties
        % Field and discretization
        chanSlope (1,1) double = 0.3
        temperature (1,1) double = 0.07
        numNodes (1,1) double = 100
        numNeighbors (1,1) double = 10
        kernelScale (1,1) double = 1.4
        chebDegree (1,1) double = 64
        chebNodes (1,1) string = "lobatto"
        basinGrid (1,1) double = 240
        barrierMin double = []            % [] means temperature (the paper)
        depthDelta (1,1) double = 0.75
        % True mobility and estimation model
        riverValue (1,1) double = 4
        leveeMob (1,1) double = 0.2
        outsideValue (1,1) double = 0.8
        regionValues (1,:) double = []   % if nonempty, true mobility of the regions other than the channel bed (in the order slp, w2, w3, w4). Replaces outsideValue (default is empty, as in the paper)
        ifacePairs (:,2) double = [1 0]
        useTrend (1,1) logical = false
        % Observation
        samplingRules (1,:) string = ["field","greedy","random"]
        numSampleFactor (1,1) double = 1   % M = numSampleFactor × number of regions
        numTime (1,1) double = 72
        dtList (1,:) double = [0.05 0.5]
        kappaInit (1,1) double = 2
        % Seeds (consumed in the same order as in the legacy script)
        seedPoints (1,1) double = 7
        seedRandomSet (1,1) double = 3
        seedNoise (1,1) double = 11
    end
    methods
        function obj = with(obj,varargin)
            %WITH Return a copy with settings changed by name-value pairs
            for q = 1:2:numel(varargin), obj.(varargin{q}) = varargin{q+1}; end
        end
        function c = build(obj)
            c = fieldgsp.experiment.MobilityCase(obj);
        end
        function b = barrier(obj)
            if isempty(obj.barrierMin), b = obj.temperature; else, b = obj.barrierMin; end
        end
    end
end
