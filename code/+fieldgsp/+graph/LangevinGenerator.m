classdef LangevinGenerator
%LANGEVINGENERATOR Langevin generator on a point cloud (second half of legacy fcn_langevingenerator; Eq. (3) of the paper)
%   Role of this component: from the kernel k_mn, the mobility κ_mn and the field U, build the transition rates q_mn = k_mn κ_mn exp(-(U_n - U_m)/2T).
%   Steps (static methods, so each can be checked separately):
%     applyMobility  multiply the kernel by the mobility (an N×1 node mobility is averaged over each edge; for an N×N edge mobility the values on the same sparsity pattern are used)
%     rates          multiply by the exponential factor of detailed balance, genL = Q - diag(Q1) (negative semidefinite; the sign is opposite to L in the paper)
%     gibbs          stationary measure π ∝ exp(-U/T)
%   build(pts,uval,T,mobility) returns the same 4 outputs as the legacy function.
    properties
        kernel fieldgsp.graph.KnnKernel = fieldgsp.graph.KnnKernel()
    end
    methods
        function obj = LangevinGenerator(kernel)
            if nargin >= 1, obj.kernel = kernel; end
        end
        function [genL,kernelW,gibbsPi,epsScale] = build(obj,pts,uval,temperature,mobility)
            arguments
                obj
                pts (:,2) double
                uval (:,1) double
                temperature (1,1) double {mustBePositive}
                mobility = []       % [] means 1. N×1 node mobility, N×N edge mobility, or a MobilityModel
            end
            [kernelW,epsScale] = obj.kernel.build(pts);
            if isa(mobility,'fieldgsp.mobility.MobilityModel')
                [mi,mj] = find(kernelW); mobility = mobility.edgeMobility(pts,mi,mj);
            end
            if isempty(mobility), mobility = ones(size(pts,1),1); end
            kernelW = fieldgsp.graph.LangevinGenerator.applyMobility(kernelW,mobility);
            genL = fieldgsp.graph.LangevinGenerator.rates(kernelW,uval,temperature);
            gibbsPi = fieldgsp.graph.LangevinGenerator.gibbs(uval,temperature);
        end
    end
    methods (Static)
        function kernelW = applyMobility(kernelW,mobility)
            numNodes = size(kernelW,1);
            [mi,mj,mk] = find(kernelW);
            if isvector(mobility)
                mustBePositive(mobility)
                kernelW = sparse(mi,mj,mk.*(mobility(mi)+mobility(mj))/2,numNodes,numNodes);
            else
                me = full(mobility(sub2ind([numNodes numNodes],mi,mj)));
                mustBePositive(me)
                kernelW = sparse(mi,mj,mk.*me,numNodes,numNodes);
            end
        end
        function genL = rates(kernelW,uval,temperature)
            numNodes = size(kernelW,1);
            [ii,jj,kk] = find(kernelW);
            rates = kk.*exp(-(uval(jj)-uval(ii))/(2*temperature));
            genQ = sparse(ii,jj,rates,numNodes,numNodes);
            genL = genQ - spdiags(full(sum(genQ,2)),0,numNodes,numNodes);
        end
        function gibbsPi = gibbs(uval,temperature)
            logPi = -uval/temperature;
            logPi = logPi - max(logPi);
            gibbsPi = exp(logPi);
            gibbsPi = gibbsPi/sum(gibbsPi);
        end
    end
end
