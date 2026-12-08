function [PiNabla_VemDofs, cellMatrixD] = computePiNablaVemDofs( ...
    VanderBoundary, area, cellMatrixH, PiNabla)

N_k = 6;
N_km1 = 3;
N_km2 = 1;

cellMatrixD = [ VanderBoundary ; (1/area)*cellMatrixH(1:N_km2,:)];

PiNabla_VemDofs = cellMatrixD*PiNabla;

end

