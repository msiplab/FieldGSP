classdef (Abstract) MobilityModel
%MOBILITYMODEL Abstract class of the mobility κ: gives a value for each edge (m,n)
%   Role of this component: define the mobility that multiplies the generator, independently of the field U (Eq. (5) of the paper).
%   edgeMobility(pts,mi,mj) returns an N×N sparse matrix (a value per edge) or an N×1 vector (a value per node).
%   Concrete classes: UniformMobility (uniform), LeveeTruth (true value: river/levee/outside the channel), RegionConstantModel (estimation model).
    methods (Abstract)
        medge = edgeMobility(obj,pts,mi,mj)
    end
end
