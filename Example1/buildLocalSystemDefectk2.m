function [cellStiffness, cellReaction, info] = buildLocalSystemDefectk2(node,elem,iel,aux)
%%
if ~iscell(elem)
    elem = mat2cell(elem,ones(size(elem,1),1),size(elem,2));
end
if nargin < 4 || isempty(aux)
    aux = prepareDefectGeometryk2(node,elem(iel));
    geomIndex = 1;
else
    geomIndex = iel;
end
centroid = aux.centroid(geomIndex,:)';
diam = aux.diameter(geomIndex);
area = aux.area(geomIndex);
index = elem{iel};
Nv = numel(index);
verts = node(index,:);
N_km1 = 3;
order = 2;
nDOF = 2*Nv+1;

%%
refTriQuad=[ ...    
   0.249286745170910   0.249286745170910   0.116786275726380;...
   0.249286745170910   0.501426509658180   0.116786275726380;...
   0.501426509658180   0.249286745170910   0.116786275726380;...
   0.063089014491500   0.063089014491500   0.050844906370210;...
   0.063089014491500   0.873821971017000   0.050844906370210;...
   0.873821971017000   0.063089014491500   0.050844906370210;...
   0.310352451033780   0.636502499121400   0.082851075618370;...
   0.636502499121400   0.053145049844820   0.082851075618370;...
   0.053145049844820   0.310352451033780   0.082851075618370;...
   0.636502499121400   0.310352451033780   0.082851075618370;...
   0.310352451033780   0.053145049844820   0.082851075618370;...
   0.053145049844820   0.636502499121400   0.082851075618370];

monomialExponents = [0     0; 1     0;0     1;2     0;1     1;0     2];
derivationMatrices={};
derivationMatrices{1}=[ ...    
     0     1     0     0     0     0;...
     0     0     0     2     0     0;...
     0     0     0     0     1     0;...
     0     0     0     0     0     0;...
     0     0     0     0     0     0;...
     0     0     0     0     0     0];
derivationMatrices{2}=[ ... 
     0     0     1     0     0     0;...
     0     0     0     0     1     0;...
     0     0     0     0     0     2;...
     0     0     0     0     0     0;...
     0     0     0     0     0     0;...
     0     0     0     0     0     0];
laplacianMatrix = [ ...
     0     0     0     2     0     2;...
     0     0     0     0     0     0;...
     0     0     0     0     0     0;...
     0     0     0     0     0     0;...
     0     0     0     0     0     0;...
     0     0     0     0     0     0];

alphas = monomialExponents;
cellDerivationMatrices = {(1/diam)*derivationMatrices{1}; ...
                         (1/diam)*derivationMatrices{2}};
cellLaplacianMatrix = (1/(diam*diam))*laplacianMatrix;

%%
[BoundaryQuadPoints,~,BoundaryWeightsNormal] = ...
    boundaryQuadratureDefectk2(verts,centroid);

%%
nq = size(refTriQuad,1);
InternalQuadPoints = zeros(Nv*nq,2);
next = [2:Nv,1];
triX = [verts(:,1)';verts(next,1)';repmat(centroid(1),1,Nv)];
triY = [verts(:,2)';verts(next,2)';repmat(centroid(2),1,Nv)];
subArea = polyarea(triX,triY,1);
InternalWeights = reshape(refTriQuad(:,3)*subArea,[],1);
for d = 1:2
    q = refTriQuad(:,1)*(verts(next,d)-verts(:,d))' ...
      + refTriQuad(:,2)*(centroid(d)-verts(:,d))';
    InternalQuadPoints(:,d) = reshape(bsxfun(@plus,q,verts(:,d)'),[],1);
end

%%
VanderInternal = Vander(order,alphas,centroid,diam,InternalQuadPoints);
VanderBoundary = Vander(order,alphas,centroid,diam,BoundaryQuadPoints);
VanderInternalDerivatives = VanderDerivatives(VanderInternal,alphas,diam);
VanderBoundaryDerivatives = VanderDerivatives(VanderBoundary,alphas,diam);
[cellPiNabla,cellMatrixG,cellMatrixB] = computePiNabla(area, ...
    cellLaplacianMatrix,VanderInternalDerivatives,InternalWeights, ...
    VanderBoundaryDerivatives,BoundaryWeightsNormal,VanderBoundary,VanderInternal);
cellMatrixD = cellMatrixB \ cellMatrixG;

%%
cellMatrixH = VanderInternal'*bsxfun(@times,InternalWeights,VanderInternal);
Hkm1 = cellMatrixH(1:N_km1,1:N_km1);
cellMatrixH_Cholkm1 = chol(Hkm1);
cellPi0km1 = computePi0km1(area,cellMatrixH,cellPiNabla,cellMatrixH_Cholkm1);
cellPi0km1Grad = computePi0km1Grad(VanderBoundary,BoundaryWeightsNormal, ...
    area,cellDerivationMatrices,cellMatrixH_Cholkm1);
cellPiNabla_VemDofs = computePiNablaVemDofs( ...
    VanderBoundary,area,cellMatrixH,cellPiNabla);

%%
aR = complex(0.1069220800406739,0.08937533852238478);
x = InternalQuadPoints(:,1); y = InternalQuadPoints(:,2);
cell_epsilonx_points = aR*(x>1/2)+1.*(x<=1/2);
cell_epsilony_points = aR*(y>1/2)+1.*(y<=1/2);
cell_epsilonx_weights = cell_epsilonx_points.*InternalWeights;
cell_epsilony_weights = cell_epsilony_points.*InternalWeights;
V1 = VanderInternal(:,1:N_km1);
cellMatrixH_epsilonx = V1'*bsxfun(@times,cell_epsilonx_weights,V1);
cellMatrixH_epsilony = V1'*bsxfun(@times,cell_epsilony_weights,V1);
cellStiffness_proj = cellPi0km1Grad{1}'*cellMatrixH_epsilonx*cellPi0km1Grad{1} ...
                  + cellPi0km1Grad{2}'*cellMatrixH_epsilony*cellPi0km1Grad{2};

%% Trace-scaled stiffness stabilization
IminusPi = eye(nDOF)-cellPiNabla_VemDofs;
stabilization = IminusPi'*IminusPi;
alphaE = trace(cellStiffness_proj)/2;
cellStiffness = cellStiffness_proj + alphaE*stabilization;
cellReaction_proj = cellPi0km1'*Hkm1*cellPi0km1;
cellReaction = cellReaction_proj + diam^2*stabilization;

info.cellPiNabla = cellPiNabla;
info.cellPi0km1Gradx = cellPi0km1Grad{1};
info.cellPi0km1Grady = cellPi0km1Grad{2};
info.cellPi0km1 = cellPi0km1;
info.cellPiNabla_VemDofs = cellPiNabla_VemDofs;
info.cellMatrixH = cellMatrixH;
info.cellMatrixD = cellMatrixD;
info.diam = diam;
info.stabilizationAlpha = alphaE;
end
