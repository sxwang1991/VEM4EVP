function [eigf,eigv,info] = Example1sovlerk2(node,elem,bdStruct)
[A,B,freeDof,info] = assembleDefectSystemk2(node,elem,bdStruct);
NNdof = info.NNdof
eigf= zeros(NNdof,12);
[eigf(freeDof,:),lam] = eigs(A, B, 12, 'smallestabs');
eigf=eigf(:,1);
eigf(freeDof) = eigf(freeDof)/sqrt(abs(eigf(freeDof)' * A * eigf(freeDof)));
eigv = diag(lam)
err = abs(sum(eigv(1:9)) / 9 - 2 * ( 5.250721274740938 + 6.750931815875402i ))
info.err =  err;
info.lambdah = eigv;
end
