function q = polygonPolynomialData(v,k)
%%
nv=size(v,1); vn=v([2:nv,1],:); e=vn-v;
cr=v(:,1).*vn(:,2)-vn(:,1).*v(:,2); a=sum(cr)/2;
if a<=0, error('VEM:Orientation','Vertices must have positive CCW area.'); end
c=sum(bsxfun(@times,v+vn,cr),1)/(6*a);
h=0;
for i=1:nv-1
    h=max(h,max(sqrt(sum(bsxfun(@minus,v(i+1:end,:),v(i,:)).^2,2))));
end
z=bsxfun(@rdivide,bsxfun(@minus,v,c),h);
zn=z([2:nv,1],:); ez=zn-z;
[t,w]=gauss01(k+1); nq=numel(t);
qx=bsxfun(@plus,z(:,1)',t*ez(:,1)');
qy=bsxfun(@plus,z(:,2)',t*ez(:,2)');
qb=[qx(:),qy(:)];
wx=reshape(w*ez(:,2)',[],1); wy=reshape(-w*ez(:,1)',[],1);
[V,Dx,Dy,exps]=vemMonomials(qb,k);
[Vp,~,~,ep]=vemMonomials(qb,2*k);
flux=qx(:).*wx+qy(:).*wy;
mom=(Vp'*flux)./(sum(ep,2)+2);
nm=size(exps,1); H=zeros(nm);
for i=1:nm
    for j=1:nm
        ab=exps(i,:)+exps(j,:);
        s=sum(ab); ind=s*(s+1)/2+ab(2)+1;
        H(i,j)=mom(ind);
    end
end
q=struct('v',z,'centroid',c,'diameter',h,'area',a/h^2, ...
    'H',H,'Vb',V,'Dx',Dx,'Dy',Dy,'wx',wx,'wy',wy, ...
    't',t,'w',w,'nq',nq,'nv',nv,'exps',exps,'boundaryPoints',qb);
end
