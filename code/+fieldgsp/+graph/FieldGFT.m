classdef FieldGFT
%FIELDGFT Graph Fourier basis of the field: L²(π)-orthonormal eigenvectors and eigenvalues (legacy fcn_fieldgft)
%   Role of this component: symmetrize the generator genL by π, eigendecompose it, and return the basis basis (L²(π)-orthonormal) and
%   the eigenvalues eigVal (0 = λ_0 ≤ λ_1 ≤ ..., eigVal(k+1) = λ_k). It also carries the time evolution trajectory.
%   build(pts,uval,T,generator,numMode,mobility) constructs it in the same flow as the legacy function.
    properties (SetAccess = private)
        basis double          % N×K. Column k+1 is φ_k. V' Π V = I
        basisSym double       % eigenvectors of the symmetrized operator
        eigVal (:,1) double   % ascending, eigVal(1) = 0
        eigValScaled (:,1) double
        gibbsPi (:,1) double
        epsScale (1,1) double
    end
    methods
        function obj = FieldGFT(genL,gibbsPi,epsScale,numMode)
            arguments
                genL double
                gibbsPi (:,1) double
                epsScale (1,1) double = 1
                numMode double = []
            end
            numNodes = size(genL,1);
            sqrtPi = sqrt(gibbsPi);
            matDh  = spdiags(sqrtPi,0,numNodes,numNodes);
            matDhi = spdiags(1./sqrtPi,0,numNodes,numNodes);
            symL = matDh*genL*matDhi;
            symL = (symL+symL.')/2;
            if isempty(numMode) || numNodes <= 4000
                [eigVec,eigRaw] = eig(full(symL),'vector');
                [eigRaw,order] = sort(eigRaw,'descend');   % the generator is negative semidefinite
                eigVec = eigVec(:,order);
                if ~isempty(numMode)
                    eigVec = eigVec(:,1:numMode);
                    eigRaw = eigRaw(1:numMode);
                end
            else
                [eigVec,eigRaw] = eigs(-symL,numMode,-1e-8);
                eigRaw = -diag(eigRaw);
                [eigRaw,order] = sort(eigRaw,'descend');
                eigVec = eigVec(:,order);
            end
            eigVal = -eigRaw;
            eigVal(1) = max(eigVal(1),0);
            basis = matDhi*eigVec;
            basis = basis./vecnorm(sqrtPi.*basis);
            basis = basis.*sign(sum(basis,1) + eps);   % fix the sign
            obj.basis = basis; obj.basisSym = eigVec; obj.eigVal = eigVal;
            obj.eigValScaled = eigVal/epsScale^2; obj.gibbsPi = gibbsPi; obj.epsScale = epsScale;
        end
        function Y = trajectory(obj,f0,tList,idx)
            %TRAJECTORY Compute f(t) = V e^{-Λt} V' Π f0 at the times tList, restricted to the vertices idx (numel(idx)×numel(tList))
            if nargin < 4 || isempty(idx), idx = 1:numel(f0); end
            c0 = obj.basis.'*(obj.gibbsPi(:).*f0);
            Y = obj.basis(idx,:)*(exp(-obj.eigVal(:)*tList).*c0);
        end
        function s = toStruct(obj)
            %TOSTRUCT Same struct as gftInfo in the legacy code
            s = struct('basis',obj.basis,'basisSym',obj.basisSym,'eigVal',obj.eigVal, ...
                'eigValScaled',obj.eigValScaled,'gibbsPi',obj.gibbsPi,'epsScale',obj.epsScale);
        end
    end
    methods (Static)
        function obj = build(pts,uval,temperature,generator,numMode,mobility)
            %BUILD Construct the GFT from the point cloud, the field values and the temperature (corresponds to legacy fcn_fieldgft(pts,uval,T,k,numMode,mobility))
            arguments
                pts (:,2) double
                uval (:,1) double
                temperature (1,1) double {mustBePositive}
                generator = fieldgsp.graph.LangevinGenerator()   % a LangevinGenerator, or the number of neighbors k (numeric)
                numMode double = []
                mobility = []
            end
            if isnumeric(generator), generator = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(generator)); end
            [genL,~,gibbsPi,epsScale] = generator.build(pts,uval,temperature,mobility);
            obj = fieldgsp.graph.FieldGFT(genL,gibbsPi,epsScale,numMode);
        end
    end
end
