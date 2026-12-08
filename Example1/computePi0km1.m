function Pi0km1 = computePi0km1(area, cellMatrixH, cellPiNabla, ...
    cellMatrixH_Cholkm1)

N_k = 6;
N_km1 = 3;
N_km2 = 1;

N_boundaryDofs = size(cellPiNabla,2) - N_km2;

cellMatrixC = [ ...
    [zeros(N_km2,N_boundaryDofs), area*eye(N_km2,N_km2)];
    cellMatrixH((N_km2+1:N_km1),:)*cellPiNabla ];

Pi0km1 = cellMatrixH_Cholkm1\(cellMatrixH_Cholkm1'\cellMatrixC);

end
