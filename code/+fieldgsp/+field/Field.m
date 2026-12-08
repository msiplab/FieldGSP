classdef (Abstract) Field
%FIELD Abstract class of a field U(x,y) (domain [-1,1]^2)
%   Role of this component: return the value of the potential at a point (x,y). This is the only contract with the other components.
%   Concrete classes: TerrainPotential (analytic terrain), ChebyshevField (Chebyshev series), FunctionField (function handle).
%   Correspondence with the legacy code: fcn_terrainpotential, fcn_chebval2d
    methods (Abstract)
        u = value(obj,x,y)       % x,y are arrays of the same size. u has the same size
    end
    methods
        function f = asFunction(obj)
            %ASFUNCTION Return as a function handle @(x,y) (same form as fieldFun in the legacy code)
            f = @(x,y) obj.value(x,y);
        end
    end
end
