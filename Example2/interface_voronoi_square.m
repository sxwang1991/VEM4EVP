function [node,elem,region,interface,info] = interface_voronoi_square(nq,maxIter,randomSeed,doPlot)
%%
if nargin < 1 || isempty(nq),         nq = 100;         end
if nargin < 2 || isempty(maxIter),    maxIter = 80;      end
if nargin < 3 || isempty(randomSeed), randomSeed = 1;    end
if nargin < 4 || isempty(doPlot),     doPlot = true;     end
validateattributes(nq,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'},mfilename,'nq');
validateattributes(maxIter,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'},mfilename,'maxIter');
validateattributes(randomSeed,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative','<=',2^32-1}, ...
    mfilename,'randomSeed');
validateattributes(doPlot,{'logical','numeric'}, ...
    {'scalar','real','finite'},mfilename,'doPlot');
assert(doPlot == 0 || doPlot == 1,'doPlot must be true or false.');

required = {'PolyMesher_init_Pointset','PolyMesher_VoroCentroid','auxstructure'};
if doPlot, required{end+1} = 'showmesh'; end
for k = 1:numel(required)
    if exist(required{k},'file') ~= 2
        error('interface_voronoi_square:MissingMVEM', ...
            'Missing mVEM function %s. Run addpath(genpath(mVEMRoot)).',required{k});
    end
end

%%
oldRng = rng;
rngCleanup = onCleanup(@() rng(oldRng)); 
rng(randomSeed,'twister');
P = PolyMesher_init_Pointset(@unitQuadrantDomain,nq);

%%
lloydTol = 1e-4;
iterations = 0;
for k = 1:maxIter
    [qnode,qelem] = quadrantVoronoi(P);
    [Pc,~,err] = PolyMesher_VoroCentroid(P,qnode,qelem);
    assert(all(isfinite(Pc(:))) && all(Pc(:) > 0) && all(Pc(:) < 1), ...
        'Invalid Lloyd centroid.');
    P = Pc;
    iterations = k;
    if err < lloydTol, break; end
end
%%
[qnode,qelem] = quadrantVoronoi(P);
[~,~,finalError] = PolyMesher_VoroCentroid(P,qnode,qelem);

%%
signs = [1 1; -1 1; -1 -1; 1 -1];
nqnode = size(qnode,1);
allNode = zeros(4*nqnode,2);
generator = zeros(4*nq,2);
for q = 1:4
    allNode((q-1)*nqnode+(1:nqnode),:) = bsxfun(@times,qnode,signs(q,:));
    generator((q-1)*nq+(1:nq),:) = bsxfun(@times,P,signs(q,:));
end
%%
[node,~,newIndex] = unique(allNode,'rows');
elem = cell(4*nq,1);
region = zeros(4*nq,1);
for q = 1:4
    for k = 1:nq
        ids = newIndex(qelem{k}+(q-1)*nqnode);
        ids = ids(:)';
        if prod(signs(q,:)) < 0
            ids = ids(end:-1:1); 
        end
        elem{(q-1)*nq+k} = ids;
        region((q-1)*nq+k) = q;
    end
end
%%
aux = auxstructure(node,elem);
edge = aux.edge;
isVertical = node(edge(:,1),1) == 0 & node(edge(:,2),1) == 0;
isHorizontal = node(edge(:,1),2) == 0 & node(edge(:,2),2) == 0;
isInterface = isVertical | isHorizontal;
interface.edgeIdx = find(isInterface);
interface.edge = edge(isInterface,:);
interface.verticalEdgeIdx = find(isVertical);
interface.horizontalEdgeIdx = find(isHorizontal);
interface.verticalEdge = edge(isVertical,:);
interface.horizontalEdge = edge(isHorizontal,:);
interface.nodeIdx = unique(interface.edge(:));
interface.originIdx = find(node(:,1) == 0 & node(:,2) == 0);
interface.elemPair = aux.edge2elem(isInterface,:);
interface.regionPair = reshape(region(interface.elemPair),size(interface.elemPair));

info.generator = generator;
info.quadrantGenerator = P;
info.edge = edge;
info.elem2edge = aux.elem2edge;
info.edge2elem = aux.edge2elem;
info.bdEdge = aux.bdEdge;
info.bdEdgeIdx = aux.bdEdgeIdx;
info.bdNodeIdx = aux.bdNodeIdx;
info.iterations = iterations;
info.lloydError = finalError;
info.lloydTolerance = lloydTol;
info.nPerQuadrant = nq;
info.randomSeed = randomSeed;
[info.area,info.centroid,info.check] = validateMesh(node,elem,region,interface,info);
end

function out = unitQuadrantDomain(request,P)
%%
switch request
    case 'BdBox'
        out = [0 1 0 1];
    case 'PFix'
        out = zeros(0,2);
    case 'Dist'
        d = [-P(:,1),P(:,1)-1,-P(:,2),P(:,2)-1];
        out = [d,max(d,[],2)];
    otherwise
        error('Unknown domain request: %s.',request);
end
end

function [node,elem] = quadrantVoronoi(P)
n = size(P,1);
G = [P; -P(:,1),P(:,2); 2-P(:,1),P(:,2); ...
        P(:,1),-P(:,2); P(:,1),2-P(:,2)];
[V,C] = voronoin(G,{'Qbb','Qz'});
elem = C(1:n);
allIds = [elem{:}];
assert(all(isfinite(reshape(V(allIds,:),[],1))), ...
    'An unbounded Voronoi cell was encountered.');
[used,~,mapped] = unique(allIds(:));
node = V(used,:);
assert(all(node(:) >= -1e-10) && all(node(:) <= 1+1e-10), ...
    'A Voronoi cell extends outside the quadrant.');
snapTol = 5e-12;
node(abs(node) < snapTol) = 0;
node(abs(node-1) < snapTol) = 1;
offset = 0;
for k = 1:n
    nv = numel(elem{k});
    ids = mapped(offset+(1:nv));
    ids = ids(:)';
    XY = node(ids,:);
    XYnext = XY([2:end,1],:);
    signedArea = sum(XY(:,1).*XYnext(:,2)-XYnext(:,1).*XY(:,2))/2;
    if signedArea < 0, ids = ids(end:-1:1); end
    assert(abs(signedArea) > eps,'Degenerate Voronoi cell.');
    elem{k} = ids;
    offset = offset + nv;
end
elem = elem(:);
end

function [area,centroid,report] = validateMesh(node,elem,region,interface,info)
%%
nt = numel(elem);
tol = 1e-9;
area = zeros(nt,1);
centroid = zeros(nt,2);
assert(all(abs(node(:)) <= 1+tol),'A node lies outside the square.');
for k = 1:nt
    ids = elem{k};
    assert(numel(ids) >= 3 && numel(unique(ids)) == numel(ids), ...
        'An element has too few or repeated vertices.');
    p = node(ids,:);
    pn = p([2:end,1],:);
    w = p(:,1).*pn(:,2)-pn(:,1).*p(:,2);
    area(k) = sum(w)/2;
    assert(area(k) > 0,'Nonpositive area / incorrect orientation.');
    centroid(k,:) = sum(bsxfun(@times,p+pn,w),1)/(6*area(k));
    assert(~(min(p(:,1)) < -tol && max(p(:,1)) > tol), ...
        'An element crosses x=0.');
    assert(~(min(p(:,2)) < -tol && max(p(:,2)) > tol), ...
        'An element crosses y=0.');
end
quadrantArea = accumarray(region,area,[4 1]);
assert(max(abs(quadrantArea-1)) < tol,'Incorrect quadrant areas.');
edge = info.edge;
p = node(edge(:,1),:);
q = node(edge(:,2),:);
edgeLength = sqrt(sum((p-q).^2,2));
assert(all(edgeLength > 0),'A zero-length edge was found.');
counts = accumarray(horzcat(info.elem2edge{:})',1,[size(edge,1),1]);
isOuter = (p(:,1)==-1 & q(:,1)==-1) | (p(:,1)==1 & q(:,1)==1) | ...
          (p(:,2)==-1 & q(:,2)==-1) | (p(:,2)==1 & q(:,2)==1);
assert(all(counts(isOuter)==1) && all(counts(~isOuter)==2), ...
    'Nonconforming mesh: incorrect edge incidences / hanging nodes.');
assert(numel(interface.originIdx)==1,'The origin must be one shared node.');
assert(all(counts(interface.edgeIdx)==2), ...
    'An interface edge is not shared by exactly two elements.');
assert(all(interface.regionPair(:,1)~=interface.regionPair(:,2)), ...
    'An interface edge does not separate different regions.');
lenX0 = sum(edgeLength(interface.verticalEdgeIdx));
lenY0 = sum(edgeLength(interface.horizontalEdgeIdx));
outerLength = sum(edgeLength(isOuter));
assert(abs(lenX0-2)<tol && abs(lenY0-2)<tol,'Incomplete interfaces.');
assert(abs(outerLength-8)<tol,'Incorrect exterior boundary.');
assert(size(node,1)-size(edge,1)+nt==1,'Incorrect Euler characteristic.');
report.passed = true;
report.totalArea = sum(area);
report.quadrantArea = quadrantArea;
report.verticalInterfaceLength = lenX0;
report.horizontalInterfaceLength = lenY0;
report.outerBoundaryLength = outerLength;
report.nNodes = size(node,1);
report.nElements = nt;
report.nEdges = size(edge,1);
report.nInterfaceEdges = numel(interface.edgeIdx);
report.minEdgeLength = min(edgeLength);
report.minArea = min(area);
report.maxArea = max(area);
end