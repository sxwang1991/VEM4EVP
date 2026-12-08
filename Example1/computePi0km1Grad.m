function Pi0km1Grad = computePi0km1Grad(VanderBoundary, ...
    BoundaryWeightsNormal, area, cellDerivationMatrices, cellMatrixH_Cholkm1)
N_k = 6;
N_km1 = 3;
N_km2 = 1;

Pi0km1Grad = cell(2,1);
for d = 1:2
    cellMatrixE = [ ...
        bsxfun(@times,VanderBoundary(:,1:N_km1)',BoundaryWeightsNormal{d}.'), ...
        -area*cellDerivationMatrices{d}(1:N_km2,1:N_km1)' ];
    Pi0km1Grad{d} = cellMatrixH_Cholkm1\(cellMatrixH_Cholkm1'\cellMatrixE);
end

end

