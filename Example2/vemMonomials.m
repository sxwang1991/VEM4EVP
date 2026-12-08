function [V,Dx,Dy,exps] = vemMonomials(z,k)
%VEMMONOMIALS Scaled coordinates z are supplied by caller.
exps = zeros((k+1)*(k+2)/2,2); j=0;
for s=0:k
    for b=0:s
        j=j+1; exps(j,:)=[s-b,b];
    end
end
V = bsxfun(@power,z(:,1),exps(:,1)').* ...
    bsxfun(@power,z(:,2),exps(:,2)');
if nargout<2, return; end
nm=size(exps,1); Dx=zeros(nm); Dy=zeros(nm);
for j=2:nm
    a=exps(j,1); b=exps(j,2);
    if a>0
        i=find(exps(:,1)==a-1 & exps(:,2)==b); Dx(i,j)=a;
    end
    if b>0
        i=find(exps(:,1)==a & exps(:,2)==b-1); Dy(i,j)=b;
    end
end
end
