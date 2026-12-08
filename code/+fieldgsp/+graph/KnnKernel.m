classdef KnnKernel
%KNNKERNEL k-nearest-neighbor graph and Gaussian kernel k_mn = exp(-|x_m - x_n|^2/eps^2) (first half of legacy fcn_langevingenerator)
%   Role of this component: decide from the point cloud only "which points are connected to which, and how close they are". The field U and the mobility are not included.
%   eps is scaleFactor times the median neighbor distance (Table 1 (a) of the paper: 1.4 times).
%   Neighbors are symmetrized as "k-nearest neighbor of either point" (max(W, W')).
    properties
        numNeighbors (1,1) double {mustBePositive,mustBeInteger} = 10
        scaleFactor (1,1) double {mustBePositive} = 1.4
    end
    methods
        function obj = KnnKernel(numNeighbors,scaleFactor)
            if nargin >= 1, obj.numNeighbors = numNeighbors; end
            if nargin >= 2, obj.scaleFactor = scaleFactor; end
        end
        function [kernelW,epsScale] = build(obj,pts)
            %BUILD Symmetric kernel matrix kernelW (sparse, N×N) and scale epsScale
            numNodes = size(pts,1);
            sqdist = sum(pts.^2,2) + sum(pts.^2,2).' - 2*(pts*pts.');
            sqdist = max(sqdist,0);
            dist = sqrt(sqdist);
            [distSorted,idxSorted] = sort(dist,2);
            nbrDist = distSorted(:,2:obj.numNeighbors+1);   % excluding the point itself
            nbrIdx  = idxSorted(:,2:obj.numNeighbors+1);
            epsScale = median(nbrDist(:))*obj.scaleFactor;
            rowsIdx = repmat((1:numNodes).',1,obj.numNeighbors);
            kernelVal = exp(-nbrDist.^2/epsScale^2);
            kernelW = sparse(rowsIdx(:),nbrIdx(:),kernelVal(:),numNodes,numNodes);
            kernelW = max(kernelW,kernelW.');            % symmetrize
        end
        function [mi,mj] = edges(obj,pts)
            %EDGES Endpoint indices of the edges (both directions) (legacy fcn_edgelist)
            [kernelW,~] = obj.build(pts);
            [mi,mj] = find(kernelW);
        end
    end
end
