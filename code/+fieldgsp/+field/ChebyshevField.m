classdef ChebyshevField < fieldgsp.field.Field
%CHEBYSHEVFIELD Represent a field by a 2-D Chebyshev series sum_{i,j} coef(i+1,j+1) T_i(x) T_j(y) (domain [-1,1]^2)
%   Role of this component: "represent the field by finitely many coefficients" (Sec. 3.4 of the paper). Given the coefficients coef, the field can be evaluated at any point.
%   Construction: ChebyshevField.fit(field,degree,nodes) interpolates a field. nodes is "lobatto" (includes the endpoints, DCT-I, default)
%   or "gauss" (excludes the endpoints, DCT-II). The numbers in the paper use lobatto.
%   Correspondence with the legacy code: fcn_chebcoef2d (fit), fcn_chebval2d (value). The order of the numerical operations is the same as in the legacy functions.
    properties
        coef double          % (degree+1)×(degree+1). coef(i+1,j+1) is the coefficient of T_i(x) T_j(y)
        nodes (1,1) string = "lobatto"
    end
    methods
        function obj = ChebyshevField(coef,nodes)
            obj.coef = coef;
            if nargin >= 2, obj.nodes = nodes; end
        end
        function u = value(obj,x,y)
            nx = size(obj.coef,1)-1; ny = size(obj.coef,2)-1;
            xv = x(:); yv = y(:);
            tx = fieldgsp.field.ChebyshevField.basis(xv,nx);
            ty = fieldgsp.field.ChebyshevField.basis(yv,ny);
            u = sum((tx*obj.coef).*ty,2);
            u = reshape(u,size(x));
        end
        function d = degree(obj)
            d = size(obj.coef,1)-1;
        end
    end
    methods (Static)
        function [obj,gridX,gridY] = fit(field,degree,nodes)
            %FIT Interpolate a field (a Field or a function handle) by Chebyshev polynomials of degree degree
            arguments
                field
                degree (1,1) double {mustBePositive,mustBeInteger}
                nodes (1,1) string {mustBeMember(nodes,["lobatto","gauss"])} = "lobatto"
            end
            if isa(field,'fieldgsp.field.Field'), fieldFun = field.asFunction(); else, fieldFun = field; end
            if nodes == "gauss"
                % Chebyshev--Gauss nodes (excluding the endpoints) and the DCT-II type coefficient transform
                n1 = degree + 1;
                nd = cos(pi*((0:degree).'+0.5)/n1);
                [gridX,gridY] = meshgrid(nd,nd);
                vals = fieldFun(gridX,gridY);
                [jj,kk] = meshgrid(0:degree,0:degree);
                tmat = (2/n1)*cos(jj.*(kk+0.5)*pi/n1);
                tmat(:,1) = tmat(:,1)/2;
                tmat = tmat.';
                coef = (tmat*vals*tmat.').';
            else
                % Chebyshev--Gauss--Lobatto nodes (including the endpoints)
                nd = cos(pi*(0:degree).'/degree);
                [gridX,gridY] = meshgrid(nd,nd);
                vals = fieldFun(gridX,gridY);          % rows correspond to y, columns to x
                gam = ones(degree+1,1); gam([1 end]) = 2;
                [jj,kk] = meshgrid(0:degree,0:degree);
                tmat = (2./(degree*gam(jj+1))).*(1./gam(kk+1)).*cos(jj.*kk*pi/degree);
                tmat = tmat.';
                coef = tmat*vals*tmat.';
                coef = coef.';
            end
            obj = fieldgsp.field.ChebyshevField(coef,nodes);
        end
        function tmat = basis(v,deg)
            %BASIS Matrix whose columns are the Chebyshev basis T_0..T_deg (three-term recurrence)
            tmat = zeros(numel(v),deg+1);
            tmat(:,1) = 1;
            if deg >= 1, tmat(:,2) = v; end
            for ideg = 3:deg+1
                tmat(:,ideg) = 2*v.*tmat(:,ideg-1) - tmat(:,ideg-2);
            end
        end
    end
end
