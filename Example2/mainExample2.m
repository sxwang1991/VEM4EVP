function summaries = mainExample2(options)
%%
%   mainExample2                    computes k=2 and k=3 on the same meshes.
%   mainExample2(struct('degrees',2)) computes k=2 only.
%   mainExample2(struct('degrees',3)) computes k=3 only.
if nargin<1, options=struct; end
root=startup();
if ~isstruct(options) || ~isscalar(options)
    error('VEM:Options','options must be a scalar structure.');
end
defaults=struct('degrees',[2,3],'nPerQuadrant',30,'maxIt',7, ...
    'maxIter',80,'randomSeed',1,'doPlot',true,'saveResults',true, ...
    'outputDir',fullfile(root,'results'));
fields=fieldnames(defaults);
given=fieldnames(options);
if any(~ismember(given,fields))
    error('VEM:Options','Unknown option. See the defaults in mainExample2.m.');
end
for j=1:numel(fields)
    key=fields{j};
    if ~isfield(options,key), options.(key)=defaults.(key); end
end
validateattributes(options.degrees,{'numeric'},{'vector','nonempty','real','finite'});
degrees=options.degrees(:)';
if any(~ismember(degrees,[2,3])) || numel(unique(degrees))~=numel(degrees)
    error('VEM:Degree','degrees must be 2, 3, or [2,3], without duplicates.');
end
validateattributes(options.nPerQuadrant,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(options.maxIt,{'numeric'},{'scalar','real','finite','integer','positive'});
validateattributes(options.maxIter,{'numeric'},{'scalar','real','finite','integer','nonnegative'});
validateattributes(options.randomSeed,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative','<=',2^32-1});
validateattributes(options.doPlot,{'numeric','logical'},{'scalar','real','finite'});
validateattributes(options.saveResults,{'numeric','logical'},{'scalar','real','finite'});
if ~ismember(options.doPlot,[0,1]) || ~ismember(options.saveResults,[0,1])
    error('VEM:Options','doPlot and saveResults must be true or false.');
end
if options.saveResults && ~exist(options.outputDir,'dir'), mkdir(options.outputDir); end
nev=10; exact = example2ExactEigenvalues(1,1,nev,[1,1]);
summaries=cell(numel(degrees),options.maxIt);
format long g
for level=1:options.maxIt
    nq=options.nPerQuadrant*4^(level-1);
    timer=tic;
    [node0,elem]=interface_voronoi_square(nq,options.maxIter,options.randomSeed,false);
    node=(node0+1)/2; clear node0
    meshTime=toc(timer);
    timer=tic; g=prepareExample2Geometry(node,elem); geometryTime=toc(timer);
    if options.doPlot
        figure(1); clf; showmesh(node,g.elem);
        title(sprintf('Voronoi: level %d, %d elements',level,numel(elem)));
        drawnow;
    end
    fprintf('\nLevel %d/%d: nPerQuadrant=%d, elements=%d, h=%.15g\n', ...
        level,options.maxIt,nq,numel(elem),max(g.diameter));
    for degreeIndex=1:numel(degrees)
        k=degrees(degreeIndex);
        [A,M,free,assembly]=assembleExample2System(node,g.elem,k,g);
        [lambda,U,solver]=solveExample2Eigen(A,M,nev);
        result=struct('degree',k,'level',level,'nPerQuadrant',nq, ...
            'nElements',assembly.nElements,'nTotal',assembly.nTotal, ...
            'nFree',sum(free),'h',assembly.h,'lambda',lambda, ...
            'exact',exact,'absError',abs(lambda-exact),'solver',solver, ...
            'alphaMin',min(assembly.alpha),'alphaMax',max(assembly.alpha), ...
            'meshTime',meshTime,'geometryTime',geometryTime, ...
            'options',options);
        summaries{degreeIndex,level}=result;
        fprintf('\n VEM with k = %d: total DOFs = %d, free DOFs = %d\n', ...
            k,result.nTotal,result.nFree);
        fprintf('  j              real(lambda_j)              imag(lambda_j)\n');
        for j=1:nev
            fprintf('%3d   % .16e   %+.16e i\n',j,real(lambda(j)),imag(lambda(j)));
        end
        if options.saveResults
            stem=sprintf('voronoi_k%d_level%02d_nq%d',k,level,nq);
            save(fullfile(options.outputDir,[stem,'.mat']),'result','-v7');
            writeEigenvalues(fullfile(options.outputDir,[stem,'.csv']),result);
            writeSummary(fullfile(options.outputDir,sprintf('voronoi_k%d_summary.csv',k)), ...
                summaries(degreeIndex,1:level));
            % Save after each completed degree/level, before the next solve.
            save(fullfile(options.outputDir,'voronoi_summary.mat'), ...
                'summaries','degrees','options','-v7');
        end
        clear A M free U assembly result
    end
    clear node elem g
end
end

function writeEigenvalues(file,r)
fid=fopen(file,'w');
if fid<0, error('VEM:Output','Cannot create %s.',file); end
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'mode,real_lambda,imag_lambda,analytic_reference,absolute_error,relative_residual\n');
for j=1:10
    fprintf(fid,'%d,%.17g,%.17g,%.17g,%.17g,%.17g\n',j, ...
        real(r.lambda(j)),imag(r.lambda(j)),r.exact(j),r.absError(j),r.solver.residual(j));
end
end

function writeSummary(file,records)
fid=fopen(file,'w');
if fid<0, error('VEM:Output','Cannot create %s.',file); end
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'k,level,n_per_quadrant,elements,total_dofs,free_dofs,h,alpha_min,alpha_max,max_residual');
for j=1:10, fprintf(fid,',lambda%d_real',j); end
for j=1:10, fprintf(fid,',lambda%d_imag',j); end
for j=1:10, fprintf(fid,',error%d',j); end
fprintf(fid,'\n');
for i=1:numel(records)
    r=records{i};
    row=[r.degree,r.level,r.nPerQuadrant,r.nElements,r.nTotal,r.nFree,r.h, ...
        r.alphaMin,r.alphaMax,r.solver.maxResidual,real(r.lambda(:))', ...
        imag(r.lambda(:))',r.absError(:)'];
    fprintf(fid,'%.17g',row(1)); fprintf(fid,',%.17g',row(2:end)); fprintf(fid,'\n');
end
end
