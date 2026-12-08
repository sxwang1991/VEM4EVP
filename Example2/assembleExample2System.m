function [A,M,free,info] = assembleExample2System(node,elem,k,g)
%%
if nargin<4 || isempty(g), g=prepareExample2Geometry(node,elem); end
T = example2Topology(node,g.elem,k);
nt = numel(g.elem); 
ni = k*(k-1)/2; 
nd = k*g.nv+ni; 
nz = sum(nd.^2);
I = zeros(nz,1); 
J = zeros(nz,1); 
sA = zeros(nz,1); 
sM = zeros(nz,1);
alpha = zeros(nt,1);
keys = cell(nt,1);
for n = unique(g.nv(:))'
    ids = find(g.nv==n); 
    E = cell2mat(g.elem(ids));
    x = reshape(node(E,1),numel(ids),n); 
    y = reshape(node(E,2),numel(ids),n);
    x = bsxfun(@rdivide,bsxfun(@minus,x,g.centroid(ids,1)),g.diameter(ids));
    y = bsxfun(@rdivide,bsxfun(@minus,y,g.centroid(ids,2)),g.diameter(ids));
    Z = [x,y]; 
    [~,~,cls] = unique(round(Z*1e10),'rows');
    for s=1:max(cls)
        group=ids(cls==s); ze=Z(cls==s,:);
        if max(max(abs(bsxfun(@minus,ze,ze(1,:)))))>2e-10
            error('VEM:Cache','Shape equivalence tolerance exceeded.');
        end
        keys{group(1)}=group;
    end
end
groups=keys(~cellfun(@isempty,keys)); 
off=0;
for j = 1 : numel(groups)
    group = groups{j}; 
    first = group(1); 
    nloc = k*g.nv(first) + ni;
    L = buildLocalSystemExample2(node(g.elem{first},:),k);
    Ce = L.Cx + L.Cy;
    alpha(group) = L.alpha;
    [lr,lc] = ndgrid(1:nloc,1:nloc);
    for firstInGroup = 1:512:numel(group)
        ids = group(firstInGroup:min(firstInGroup+511,end));
        h = g.diameter(ids)'; 
        dofs = cell2mat(T.elem2dof(ids)); 
        ng = numel(ids);
        rr = dofs(:,lr(:))'; 
        cc = dofs(:,lc(:))';
        nn = ng*nloc^2; 
        pos = off + (1:nn);
        I(pos) = rr(:); 
        J(pos) = cc(:);
        aa = bsxfun(@plus,L.K(:),Ce(:)*h); 
        mm = L.M(:)*(h.^2);
        sA(pos) = aa(:); 
        sM(pos) = mm(:); 
        off = off+nn;
    end
end
A = sparse(I,J,sA,T.ndof,T.ndof); 
M = sparse(I,J,sM,T.ndof,T.ndof);
clear I J sA sM
free = T.free; 
A = A(free,free); 
M = M(free,free);
info = struct('nTotal',T.ndof,'nFree',sum(free),'nElements',nt, ...
    'h',max(g.diameter),'alpha',alpha);
end
