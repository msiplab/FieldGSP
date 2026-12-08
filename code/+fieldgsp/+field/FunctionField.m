classdef FunctionField < fieldgsp.field.Field
%FUNCTIONFIELD Use a function handle @(x,y) as a field as it is (a container for the random terrain fcn_randomterrain etc.)
    properties
        fun function_handle
    end
    methods
        function obj = FunctionField(fun)
            obj.fun = fun;
        end
        function u = value(obj,x,y)
            u = obj.fun(x,y);
        end
    end
end
