function [t,w] = gauss01(n)
%GAUSS01 Gauss-Legendre rule on [0,1], no toolbox required.
b = (1:n-1)./sqrt(4*(1:n-1).^2-1);
[V,D] = eig(diag(b,1)+diag(b,-1));
[t,id] = sort((diag(D)+1)/2);
w = (V(1,id).^2)';
end
