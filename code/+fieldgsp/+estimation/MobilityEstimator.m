classdef MobilityEstimator
%MOBILITYESTIMATOR Estimate the mobility parameters θ from the observations f(t_j)|_S (Eq. (7) of the paper; core of Section 5 of the main experiment)
%   Role of this component: gather in one place the forward computation "model θ → graph → GFT → trajectory" and the least squares on its residual.
%     gft(theta)                   build the GFT with the mobility of θ
%     simulate(theta,f0,tList,idx) observed values f(t)|_idx under θ (also used to generate the true values)
%     residual(Y,f0,tList,idx)     function handle z = pack(θ) → residual vector
%     fit(Y,f0,tList,idx)          return θ̂ by least squares with 3 starts
%     sensitivity(theta,f0,tList,idx) sensitivity matrix ∂[f(t)]_idx/∂log θ_i (central differences; evaluation of identifiability)
%   pack/unpack repack log κ and the linear parameters (trend). log κ is clipped to ±20 (legacy fcn_unpack).
    properties
        pts (:,2) double
        uval (:,1) double
        temperature (1,1) double
        generator fieldgsp.graph.LangevinGenerator = fieldgsp.graph.LangevinGenerator()
        model fieldgsp.mobility.RegionConstantModel
        kappaInit (1,1) double = 2
        opts = []
        useTrend (1,1) logical = false
        fdStep (1,1) double = 1e-4
        logBound (1,1) double = 20
    end
    methods
        function obj = MobilityEstimator(pts,uval,temperature,generator,model,varargin)
            obj.pts = pts; obj.uval = uval(:); obj.temperature = temperature;
            obj.generator = generator; obj.model = model;
            for q = 1:2:numel(varargin), obj.(varargin{q}) = varargin{q+1}; end
            if isempty(obj.opts), obj.opts = fieldgsp.estimation.MultiStartLsq.defaultOptions(); end
        end
        function n = numParam(obj)
            n = obj.model.numRegion() + obj.model.numInterface() + 2*obj.useTrend;
        end
        function n = numPositive(obj)
            n = obj.numParam() - 2*obj.useTrend;
        end
        function g = gft(obj,theta)
            g = fieldgsp.graph.FieldGFT.build(obj.pts,obj.uval,obj.temperature,obj.generator,[],obj.model.at(theta));
        end
        function Y = simulate(obj,theta,f0,tList,idx)
            g = obj.gft(theta);
            Y = g.trajectory(f0,tList,idx);
        end
        function theta = unpack(obj,z)
            nPos = obj.numPositive();
            theta = [exp(min(max(z(1:nPos),-obj.logBound),obj.logBound)); z(nPos+1:end)];
        end
        function z = pack(obj,theta)
            nPos = obj.numPositive();
            z = [log(theta(1:nPos)); theta(nPos+1:end)];
        end
        function resid = residual(obj,Y,f0,tList,idx)
            resid = @(z) Y(:) - reshape(obj.simulate(obj.unpack(z),f0,tList,idx),[],1);
        end
        function [thetaHat,resNorm,info] = fit(obj,Y,f0,tList,idx)
            resid = obj.residual(Y,f0,tList,idx);
            solver = fieldgsp.estimation.MultiStartLsq(); solver.logBound = obj.logBound;
            [z,resNorm,~,~,info] = solver.fit(resid,obj.numPositive(),obj.numParam(),obj.kappaInit,obj.opts);
            thetaHat = obj.unpack(z);
        end
        function J = sensitivity(obj,theta,f0,tList,idx)
            %SENSITIVITY Sensitivity matrix (numel(idx)*numel(tList) × numParam): central differences in log θ_i
            h = obj.fdStep; zt = obj.pack(theta); numParam = obj.numParam();
            J = zeros(numel(idx)*numel(tList),numParam);
            for b = 1:numParam
                lp = zt; lm = zt; lp(b) = lp(b)+h; lm(b) = lm(b)-h;
                J(:,b) = reshape(obj.simulate(obj.unpack(lp),f0,tList,idx) - obj.simulate(obj.unpack(lm),f0,tList,idx),[],1)/(2*h);
            end
        end
        function S = pointSensitivity(obj,theta,f0,tList)
            %POINTSENSITIVITY max_t |∂f(t)(x)/∂log θ_i| at all points (N × numParam; source of Fig. 4(a))
            h = obj.fdStep; zt = obj.pack(theta); numParam = obj.numParam(); N = size(obj.pts,1);
            S = zeros(N,numParam);
            for b = 1:numParam
                lp = zt; lm = zt; lp(b) = lp(b)+h; lm(b) = lm(b)-h;
                Yp = obj.simulate(obj.unpack(lp),f0,tList,1:N);
                Ym = obj.simulate(obj.unpack(lm),f0,tList,1:N);
                S(:,b) = max(abs(Yp-Ym),[],2)/(2*h);
            end
        end
    end
end
