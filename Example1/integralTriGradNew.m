function Int = integralTriGradNew(fun1,n,nodeT)
%integralTri approximates integrals in a polygonal domain with trianguation (nodeT,elemT).
% n: n-th order quadrature rule
% fun: one or more anonymous functions, e.g. fun = @(x,y) [f1(x,y), f2(x,y)]

%%
[lambda,weight] = quadpts(n);
%NT = size(elemT,1); 
Int = 0;
%for iel = 1:NT
    vT = nodeT;%nodeT(elemT,:);
    area = 0.5*abs(det([[1;1;1],vT]));

    xy = lambda*vT;
    for p = 1:size(xy,1)
        f1 = fun1(xy(p,1),xy(p,2));
        Int = Int + area*weight(p)*(f1);
    end
%end

end