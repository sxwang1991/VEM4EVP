function VandermondeMatrices = VanderDerivatives(Vander, exponents, diameter)
%VANDERDERIVATIVES Vandermonde matrices of derivatives of scaled monomials
%   VANDERMONDEMATRICES = VANDERDERIVATIVES(VANDER, EXPONENTS, DIAMETER)
%   returns a 2-by-1 cell array containing the Vandermonde matrices of
%   derivatives of scaled monomials whose Vandermonde matrix is VANDER and
%   whose exponents are in EXPONENTS. DIAMETER is the diameter of the
%   polygon
%
%   See also MONOMIALEXPONENTS, VANDER

[numQuadraturePoints, numMonomials] = size(Vander);
VandermondeMatrices = cell(2,1);
[VandermondeMatrices{:}] = deal(zeros(numQuadraturePoints,numMonomials));
for d = 1:2
    columns = find(exponents(:,d)>0);
    columns = columns(columns>=2);
    source = columns-sum(exponents(columns,:),2)-(d-1);
    factor = (1/diameter)*exponents(columns,d)';
    VandermondeMatrices{d}(:,columns) = ...
        bsxfun(@times,Vander(:,source),factor);
end



end
