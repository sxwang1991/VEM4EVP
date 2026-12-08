function T = example2Topology(node,elem,k)
%%
nt=numel(elem); nv=cellfun(@numel,elem); offsets=[0;cumsum(nv)];
ends=zeros(sum(nv),2);
for e=1:nt
    v=elem{e}; ends(offsets(e)+(1:nv(e)),:)=[v(:),v([2:end,1])'];
end
[edge,~,id]=unique(sort(ends,2),'rows');
counts=accumarray(id,1); be=find(counts==1);
if any(counts>2), error('VEM:Mesh','Non-manifold edge detected.'); end
N=size(node,1); NE=size(edge,1); ne=k-1; ni=k*(k-1)/2;
total=N+ne*NE+ni*nt;
edgeDofs=reshape(N+(1:ne*NE),ne,NE)';
cellDofs=reshape(N+ne*NE+(1:ni*nt),ni,nt)';
elem2dof=cell(nt,1);
for e=1:nt
    rows=offsets(e)+(1:nv(e)); ee=id(rows); d=edgeDofs(ee,:);
    flip=ends(rows,1)>ends(rows,2); d(flip,:)=d(flip,end:-1:1);
    elem2dof{e}=[elem{e},reshape(d',1,[]),cellDofs(e,:)];
end
bd=unique([reshape(edge(be,:),[],1);reshape(edgeDofs(be,:),[],1)]);
free=true(total,1); free(bd)=false;
T=struct('elem2dof',{elem2dof},'free',free,'ndof',total);
end
