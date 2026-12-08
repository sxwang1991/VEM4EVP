clc;clear;close all;
startup;
format long
%% Parameters
maxN = 2e4;     theta = 0.6;    maxIt = 7;
h = zeros(maxIt,1);  N = zeros(maxIt,1);
ErrL2 = zeros(maxIt,1);
ErrH1 = zeros(maxIt,1);

%% Generate an initial mesh
nPerQuadrant = 30;
maxIter = 80;
randomSeed = 1;
for k = 1:maxIt
    [node0,elem,region,interface] = ...
    interface_voronoi_square(nPerQuadrant*(4^(k-1)),maxIter,randomSeed,true);
    node = [node0(:,1)/2 + 0.5, node0(:,2)/2 + 0.5];
    bdNeumann = 'x==1 | y==1';
    [bdStruct,node,elem] = setboundary(node,elem,bdNeumann);
    aux = auxgeometry(node,elem);
    h = max(aux.diameter)
    % solve
    [uh,lamh, info] = Example1sovlerk2(node,elem,bdStruct);
end
