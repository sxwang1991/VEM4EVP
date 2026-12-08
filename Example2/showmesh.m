function showmesh(node,elem)
%SHOWMESH Plot a two-dimensional polygonal mesh.
% Adapted from the supplied mVEM showmesh by Terence Yu; unused options removed.
nv=cellfun(@numel,elem); faces=nan(numel(elem),max(nv));
for e=1:numel(elem), faces(e,1:nv(e))=elem{e}; end
patch('Faces',faces,'Vertices',node,'FaceColor','white','EdgeColor','black');
axis equal; axis tight;
xlabel('x'); ylabel('y');
end
