function [lambda,modes] = example2ExactEigenvalues(Lx,Ly,nev,beta)
%%
if nargin<4, beta=[1,1]; end
[a,b]=ndgrid(1:nev+2); modes=[a(:),b(:)];
vals=pi^2*((modes(:,1)/Lx).^2+(modes(:,2)/Ly).^2)+sum(beta.^2)/4;
[lambda,id]=sort(vals); lambda=lambda(1:nev); modes=modes(id(1:nev),:);
end
