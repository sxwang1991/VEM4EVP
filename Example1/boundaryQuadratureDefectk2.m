function [points,weights,normalWeights] = boundaryQuadratureDefectk2(verts,centroid)
%%
Nv = size(verts,1);
next = [2:Nv,1]; previous = [Nv,1:Nv-1];
edgeVector = verts(next,:)-verts;
edgeLength = sqrt(sum(edgeVector.^2,2));
normals = bsxfun(@rdivide,[edgeVector(:,2),-edgeVector(:,1)],edgeLength);
outward = sum(bsxfun(@minus,verts,centroid(:)').*normals,2) < 0;
normals(outward,:) = -normals(outward,:);

endpointWeight = (edgeLength/2)*0.333333333333333;
midpointWeight = (edgeLength/2)*1.333333333333333;
endpointNormal = bsxfun(@times,endpointWeight,normals);
midpointNormal = bsxfun(@times,midpointWeight,normals);
weights = [endpointWeight+endpointWeight(previous); midpointWeight];
normal = [endpointNormal+endpointNormal(previous,:); midpointNormal];
normalWeights = {normal(:,1); normal(:,2)};
points = [verts;(verts+verts(next,:))/2];
end
