classdef tFieldEquivalence < FieldGspTestCase
%TFIELDEQUIVALENCE The field components (TerrainPotential, ChebyshevField) match the golden data and satisfy their mathematical properties
    methods (Test)
        function terrainMatchesGolden(tc)
            G = tc.golden(); t = G.terrain;
            tc.assertClose(fieldgsp.field.TerrainPotential(0).value(t.x,t.y),t.u0,'chanSlope = 0');
            tc.assertClose(fieldgsp.field.TerrainPotential(0.3).value(t.x,t.y),t.u03,'chanSlope = 0.3');
        end
        function terrainPartsAddUp(tc)
            % The sum of the components (slopes, channel, wells) equals the whole (the contribution of each component can be checked)
            f = fieldgsp.field.TerrainPotential(0.3);
            [x,y] = meshgrid(linspace(-1,1,20),linspace(-1,1,20));
            u = f.slope(x,y) - f.channelDepth(x,y);
            for ipit = 1:size(f.pits,1), u = u - f.pitDepth(x,y,ipit); end
            tc.assertClose(u,f.value(x,y),'parts');
        end
        function chebyshevFitMatchesGolden(tc)
            G = tc.golden();
            cf = fieldgsp.field.ChebyshevField.fit(fieldgsp.field.TerrainPotential(G.chanSlope),G.chebDegree);
            tc.assertClose(cf.coef,G.chebCoef,'coef');
            tc.assertClose(cf.value(G.pts(:,1),G.pts(:,2)),G.uval,'value at points');
            tc.verifyEqual(cf.degree(),G.chebDegree);
        end
        function chebyshevReproducesPolynomials(tc)
            % Polynomials of degree n or less are reproduced exactly at both sets of nodes
            rng(1); n = 12; A = randn(n+1);
            p = fieldgsp.field.ChebyshevField(A);
            for nodes = ["lobatto","gauss"]
                q = fieldgsp.field.ChebyshevField.fit(p,n,nodes);
                tc.verifyEqual(q.coef,A,'AbsTol',1e-12,char(nodes));
            end
        end
        function chebyshevApproximatesTerrainUniformly(tc)
            % Sec. 3.4 of the paper: at degree 64, max|U - U_P| is sufficiently small relative to T
            G = tc.golden();
            f = fieldgsp.field.TerrainPotential(G.chanSlope);
            cf = fieldgsp.field.ChebyshevField(G.chebCoef);
            rng(5); q = 2*rand(2000,2)-1;
            err = max(abs(cf.value(q(:,1),q(:,2)) - f.value(q(:,1),q(:,2))));
            tc.verifyLessThan(err/G.T,1e-3);
        end
    end
end
