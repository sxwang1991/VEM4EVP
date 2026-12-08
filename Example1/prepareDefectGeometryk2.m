function aux = prepareDefectGeometryk2(node,elem)
%%
NT = size(elem,1);
if ~iscell(elem)
    elem = mat2cell(elem,ones(NT,1),size(elem,2));
end
elemLen = cellfun('length',elem);
centroid = zeros(NT,2);
area = zeros(NT,1);
diameter = zeros(NT,1);

for Nv = unique(elemLen(:))'
    ids = find(elemLen == Nv);
    %%
    chunkSize = max(1,floor(2e5/max(Nv,1)));
    for first = 1:chunkSize:numel(ids)
        group = ids(first:min(first+chunkSize-1,numel(ids)));
        ng = numel(group);
        vertices = cell2mat(elem(group));
        x = reshape(node(vertices(:),1),ng,Nv);
        y = reshape(node(vertices(:),2),ng,Nv);
        next = [2:Nv,1];
        xn = x(:,next); yn = y(:,next);
        crossXY = x.*yn-xn.*y;
        ar = 0.5*abs(sum(crossXY,2));
        area(group) = ar;
        centroid(group,1) = sum((x+xn).*crossXY,2)./(6*ar);
        centroid(group,2) = sum((y+yn).*crossXY,2)./(6*ar);

        %%
        d2 = zeros(ng,1);
        for i = 1:Nv-1
            for j = i+1:Nv
                d2 = max(d2,(x(:,i)-x(:,j)).^2+(y(:,i)-y(:,j)).^2);
            end
        end
        diameter(group) = sqrt(d2);
    end
end
aux.node = node;
aux.elem = elem;
aux.centroid = centroid;
aux.area = area;
aux.diameter = diameter;
end
