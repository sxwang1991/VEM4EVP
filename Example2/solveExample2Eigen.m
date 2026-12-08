function [lambda,U,info] = solveExample2Eigen(A,M,nev)
%%
n=size(A,1);
if size(A,2)~=n || ~isequal(size(M),[n,n])
    error('VEM:MatrixSize','A and M must be square matrices of the same size.');
end
if n<nev
    error('VEM:FewDOFs','There are fewer than %d free degrees of freedom.',nev);
end
timer=tic;
if n<max(45,nev+3)
    [U,D]=eig(full(A),full(M)); lambda=diag(D); flag=0;
else
    % Compute extra candidates before selecting the ten smallest values.
    ncand=min(n-2,max(nev+6,2*nev));
    opts.tol=2e-13; opts.maxit=1500;
    opts.issym=false; opts.isreal=isreal(A)&&isreal(M);
    opts.p=min(n,max(50,2*ncand+8));
    opts.v0=sin((1:n)'*sqrt(2))+cos((1:n)'*sqrt(3));
    scale=1./sqrt(max(abs(diag(A)),eps)); S=spdiags(scale,0,n,n);
    As=S*A*S; Ms=S*M*S;
    [L,R,P,Q]=lu(As);
    op=@(x) Q*(R\(L\(P*(Ms*x))));
    [U,D,flag]=eigs(op,n,ncand,'lm',opts);
    mu=diag(D); lambda=1./mu;
    U=bsxfun(@times,scale,U);
end
finite=isfinite(lambda); lambda=lambda(finite); U=U(:,finite);
if flag~=0 || numel(lambda)<nev
    error('VEM:Eigensolve', ...
        'Could not obtain %d converged finite eigenvalues (flag %d).',nev,flag);
end
% Keep multiplicities and all computed candidates; no exact-value filtering.
[~,id]=sortrows([abs(lambda),real(lambda),imag(lambda)],[1,2,3]);
id=id(1:nev); lambda=lambda(id); U=U(:,id);
for j=1:nev
    mass=real(U(:,j)'*M*U(:,j));
    if mass>0, U(:,j)=U(:,j)/sqrt(mass); else, U(:,j)=U(:,j)/norm(U(:,j)); end
    [~,i]=max(abs(U(:,j)));
    if isreal(U(:,j))
        U(:,j)=U(:,j)*sign(U(i,j));
    else
        U(:,j)=U(:,j)*exp(-1i*angle(U(i,j)));
    end
end
AV=A*U; MV=M*U; residual=zeros(nev,1);
for j=1:nev
    denom=norm(AV(:,j))+abs(lambda(j))*norm(MV(:,j));
    residual(j)=norm(AV(:,j)-lambda(j)*MV(:,j))/max(denom,eps);
end
info=struct('time',toc(timer),'flag',flag,'residual',residual, ...
    'maxResidual',max(residual),'ordering','ascending modulus');
if any(~isfinite(residual)) || info.maxResidual>1e-8
    error('VEM:Eigensolve','Eigenpair residual is too large: %.3g.',info.maxResidual);
end
end
