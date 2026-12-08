function DD = assembleRobinDefectk2(node,edge,NeumannEdge,NNdof)
%%
N = size(node,1);
if isempty(NeumannEdge)
    DD = sparse(NNdof,NNdof);
    return
end
[~,edgeIdx] = ismember(sort(NeumannEdge,2),sort(edge,2),'rows');
idx = [NeumannEdge,edgeIdx+N];
p1 = node(NeumannEdge(:,1),:);
p2 = node(NeumannEdge(:,2),:);
J = sqrt(sum((p2-p1).^2,2))/2;
t = [-sqrt(3/5);0;sqrt(3/5)];
w = [5/9;8/9;5/9];
phi = [0.5*t.*(t-1),0.5*t.*(t+1),1-t.^2];
referenceMass = phi.'*bsxfun(@times,w,phi);
Ds = J*reshape(referenceMass.',1,9);

%%
iis = reshape(repmat(idx,3,1),[],1);
jjs = repmat(idx(:),3,1);
DD = sparse(iis,jjs,Ds(:),NNdof,NNdof);
end
