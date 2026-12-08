function [A,B,freeDof,info] = assembleDefectSystemk2(node,elem,bdStruct)
%% Get auxiliary data
aux = prepareDefectGeometryk2(node,elem);
c_r = -0.9634059612381408;
c_i = 0.5989684988897067;
c = complex(c_r,c_i);
%%
auxT = auxstructure(node,elem);
elem2edge = auxT.elem2edge; edge = auxT.edge;
% number
N = size(node,1); NT = size(elem,1); NE = size(edge,1);
NNdof = N+NE+NT;  % total dof number
%% Compute and assemble the linear system
cellPiNabla = cell(NT,1); 
cellPi0km1Gradx = cell(NT,1);
cellPi0km1Grady = cell(NT,1);
cellPi0km1 = cell(NT,1);
cellPiNabla_VemDofs = cell(NT,1);
cellMatrixH = cell(NT,1);
cellMatrixD = cell(NT,1);
cellStabilizationAlpha = complex(zeros(NT,1));
elem2dof = cell(NT,1);
elemLen = cellfun('length',elem); 
nnz = sum((2*elemLen+1).^2);
ii = zeros(nnz,1); jj = zeros(nnz,1); 
ssA = complex(zeros(nnz,1)); ssB = zeros(nnz,1); 
ia = 0; 
for iel = 1:NT
    % ------- element information ----------
    index = elem{iel};  indexEdge = elem2edge{iel};   
    Nv = length(index); Ndof = 2*Nv+1;
    [cellStiffness, cellReaction, info_cell] = buildLocalSystemDefectk2(node,elem,iel,aux);
    cellPiNabla{iel} = info_cell.cellPiNabla;
    cellPi0km1Gradx{iel} = info_cell.cellPi0km1Gradx; 
    cellPi0km1Grady{iel} = info_cell.cellPi0km1Grady; 
    cellPi0km1{iel} = info_cell.cellPi0km1;
    cellPiNabla_VemDofs{iel} = info_cell.cellPiNabla_VemDofs; 
    cellMatrixH{iel} = info_cell.cellMatrixH;
    cellMatrixD{iel} = info_cell.cellMatrixD;
    cellStabilizationAlpha(iel) = info_cell.stabilizationAlpha;
    A = reshape(cellStiffness,1,[]); 
    B = reshape(cellReaction,1,[]); 
    % --------- assembly index for ellptic projection -----------
    indexDof = [index,indexEdge+N,iel+N+NE];  % local to global index
    ii(ia+1:ia+Ndof^2) = reshape(repmat(indexDof, Ndof, 1), [], 1);
    jj(ia+1:ia+Ndof^2) = repmat(indexDof(:), Ndof, 1);
    ssA(ia+1:ia+Ndof^2) = A(:);
    ssB(ia+1:ia+Ndof^2) = B(:);
    ia = ia + Ndof^2;
    % --------- matrix for L2 and H1 error evaluation  ---------
    elem2dof{iel} = indexDof;
end
kk = sparse(ii,jj,ssA,NNdof,NNdof);
mm = sparse(ii,jj,ssB,NNdof,NNdof);
% Release the four large triplet arrays before the eigenvalue solve.
clear ii jj ssA ssB
%%
DD = assembleRobinDefectk2(node,edge,bdStruct.bdEdgeN,NNdof);
%% Apply Dirichlet boundary conditions
bdEdgeN = bdStruct.bdEdgeN; 
bdEdgeIdxN = bdStruct.bdEdgeIdxN;
%% Set solver
bdNodeIdxD = bdStruct.bdNodeIdxD; 
bdEdgeD = bdStruct.bdEdgeD;
bdEdgeIdxD = bdStruct.bdEdgeIdxD; 
id = [bdNodeIdxD; bdEdgeIdxD+N];
isBdNode = false(NNdof,1); isBdNode(id) = true;
bdDof = (isBdNode); freeDof = (~isBdNode);
%%
kk = c*DD + kk;
A = kk(freeDof,freeDof);
B = mm(freeDof,freeDof);
%%
info.cellPiNabla = cellPiNabla;
info.cellPi0km1Gradx = cellPi0km1Gradx; 
info.cellPi0km1Grady = cellPi0km1Grady; 
info.cellPi0km1 = cellPi0km1;
info.cellPiNabla_VemDofs = cellPiNabla_VemDofs; 
info.cellMatrixH = cellMatrixH;
info.cellMatrixD = cellMatrixD;
info.cellStabilizationAlpha = cellStabilizationAlpha;
info.elem2dof = elem2dof;
info.NNdof=NNdof;
end
