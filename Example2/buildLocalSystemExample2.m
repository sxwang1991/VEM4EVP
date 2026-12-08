function L = buildLocalSystemExample2(vertices,k)
%%
if ~isscalar(k) || ~ismember(k,[2,3])
    error('VEM:Degree','Only k=2 and k=3 are supported.');
end
q=polygonPolynomialData(vertices,k);
nv=q.nv; ni=k*(k-1)/2; nr=k*(k+1)/2; nm=(k+1)*(k+2)/2;
nd=k*nv+ni; a=q.area; H=q.H; Hr=H(1:nr,1:nr);
Dx=q.Dx; Dy=q.Dy; t=q.t; nq=q.nq;
if k==2
    s=[0,1/2,1];
else
    s=[0,(1-1/sqrt(5))/2,(1+1/sqrt(5))/2,1];
end
ell=ones(nq,k+1);
for i=1:k+1
    for j=1:k+1
        if i~=j, ell(:,i)=ell(:,i).*(t-s(j))/(s(i)-s(j)); end
    end
end
T=zeros(nq*nv,nd);
for e=1:nv
    rows=(e-1)*nq+(1:nq);
    cols=[e,nv+(k-1)*(e-1)+(1:k-1),mod(e,nv)+1];
    T(rows,cols)=ell;
end
v=q.v; vn=v([2:nv,1],:); edge=vn-v;
edgePoints=zeros((k-1)*nv,2);
for j=1:k-1
    edgePoints(j:k-1:end,:)=v+s(j+1)*edge;
end
% Polynomial coefficients -> VEM DOFs; internal DOFs are cell averages.
D=[vemMonomials(v,k);vemMonomials(edgePoints,k);H(1:ni,:)/a];
Q=zeros(ni,nd); Q(:,k*nv+(1:ni))=a*eye(ni);
G=Dx'*H*Dx+Dy'*H*Dy;
Lap=Dx*Dx+Dy*Dy;
B=(q.Vb*Dx)'*bsxfun(@times,q.wx,T) + ...
  (q.Vb*Dy)'*bsxfun(@times,q.wy,T) - Lap(1:ni,:)'*Q;
Gfix=G; Gfix(1,:)=H(1,:)/a; B(1,:)=Q(1,:)/a;
Pn=Gfix\B;
R=[Q;H(ni+1:nm,:)*Pn];
Pr=Hr\R(1:nr,:);
Ex=q.Vb(:,1:nr)'*bsxfun(@times,q.wx,T)-Dx(1:ni,1:nr)'*Q;
Ey=q.Vb(:,1:nr)'*bsxfun(@times,q.wy,T)-Dy(1:ni,1:nr)'*Q;
Pgx=Hr\Ex; Pgy=Hr\Ey;
F=eye(nd)-D*Pn; S=F'*F;
Kcons=Pgx'*Hr*Pgx+Pgy'*Hr*Pgy;
alphaE=1;
K=Kcons + alphaE*S;
% Preserve the original reduced P_(k-1) mass and its h_E^2 stabilization.
M=Pr'*Hr*Pr+S;
Cx=Pr'*Hr*Pgx; Cy=Pr'*Hr*Pgy;
L=struct('K',(K+K')/2,'M',(M+M')/2,'Cx',Cx,'Cy',Cy, ...
    'alpha',alphaE,'ndof',nd,'degree',k);
end
