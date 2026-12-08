classdef FieldCoverRule < fieldgsp.sampling.FieldRule
%FIELDCOVERRULE Variant of the field rule: after the deepest point of each basin, spread the rest by farthest points
    methods
        function obj = FieldCoverRule()
            obj.cover = true;
        end
    end
end
