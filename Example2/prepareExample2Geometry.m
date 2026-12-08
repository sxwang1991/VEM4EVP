function g = prepareExample2Geometry(node,elem)
%%
if ~iscell(elem), elem=mat2cell(elem,ones(size(elem,1),1),size(elem,2)); end
elem=elem(:); nt=numel(elem); nv=cellfun(@numel,elem);
area=zeros(nt,1); c=zeros(nt,2); diam=zeros(nt,1);
for n=unique(nv(:))'
    ids=find(nv==n); E=cell2mat(elem(ids));
    x=reshape(node(E,1),numel(ids),n); y=reshape(node(E,2),numel(ids),n);
    j=[2:n,1]; cr=x.*y(:,j)-x(:,j).*y;
    ar=sum(cr,2)/2;
    bad=find(ar<0);
    for k=bad', elem{ids(k)}=fliplr(elem{ids(k)}); end
    if ~isempty(bad)
        E=cell2mat(elem(ids)); x=reshape(node(E,1),numel(ids),n);
        y=reshape(node(E,2),numel(ids),n); cr=x.*y(:,j)-x(:,j).*y; ar=sum(cr,2)/2;
    end
    if any(ar<=0), error('VEM:Area','Degenerate polygon.'); end
    area(ids)=ar;
    c(ids,:)=[sum((x+x(:,j)).*cr,2),sum((y+y(:,j)).*cr,2)]./(6*ar);
    d2=zeros(numel(ids),1);
    for i=1:n-1
        for k=i+1:n, d2=max(d2,(x(:,i)-x(:,k)).^2+(y(:,i)-y(:,k)).^2); end
    end
    diam(ids)=sqrt(d2);
end
g=struct('node',node,'elem',{elem},'area',area,'centroid',c,'diameter',diam,'nv',nv);
end
