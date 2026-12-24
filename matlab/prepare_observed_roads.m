function prepare_observed_roads(sourceRoot,outputRoot)
% Use observed map coordinates from the three source files. Never use _pos or graph layouts.
if nargin<1 || isempty(sourceRoot)
    sourceRoot=fullfile(fileparts(fileparts(mfilename('fullpath'))),'raw');
end
if nargin<2 || isempty(outputRoot)
    outputRoot=fullfile(fileparts(sourceRoot),'outputs');
end
if ~isfolder(outputRoot), mkdir(outputRoot); end
for city=["paris","seoul"]
    archive=fullfile(sourceRoot,city+".csv.zip");
    temp=tempname; mkdir(temp); cleanup=onCleanup(@()rmdir(temp,'s'));
    unzip(archive,temp);
    header=readlines(fullfile(temp,'nodes.csv'));
    assert(matches(strtrim(header(1)),"# index, pos, _pos"),'Unexpected node schema');
    % Match precisely the first quoted vector after the node ID (pos).
    pat='^(\d+),"array\(\[\s*([-+.\deE]+)\s*,\s*([-+.\deE]+)\s*\]\)"';
    lines=header(2:end); lines=lines(strlength(strtrim(lines))>0);
    items=regexp(cellstr(lines),pat,'tokens','once');
    assert(all(~cellfun(@isempty,items)),'Invalid pos coordinates');
    nodes=sortrows(str2double(vertcat(items{:})),1);
    n=size(nodes,1); sourceID=nodes(:,1); mapXY=nodes(:,2:3);
    assert(isequal(sourceID,(0:n-1)') && all(isfinite(mapXY),'all'));
    edges=readmatrix(fullfile(temp,'edges.csv'),'NumHeaderLines',1);
    u=edges(:,1)+1; v=edges(:,2)+1; lengths=edges(:,3);
    A=full(sparse(u,v,1,n,n)); A=double(A|A');
    assert(all(diag(A)==0) && nnz(A)==2*numel(u) && all(conncomp(graph(A))==1));
    assert((city=="paris" && n==335 && numel(u)==494) || (city=="seoul" && n==869 && numel(u)==1307));
    span=range(mapXY,1); assert(all(span>0));
    positions=(mapXY-min(mapXY,[],1))./span;
    source="https://networks.skewed.de/net/urban_streets";
    sourceField="nodes.csv: pos";
    name="infra_"+city+"_streets";
    save(fullfile(outputRoot,name+".mat"),'A','positions','sourceID','mapXY','source','sourceField','edges','-v7');
    chord=vecnorm(mapXY(u,:)-mapXY(v,:),2,2);
    fprintf('%s nodes=%d edges=%d x=[%g,%g] y=[%g,%g] median length discrepancy=%g\n', ...
        city,n,numel(u),min(mapXY(:,1)),max(mapXY(:,1)),min(mapXY(:,2)),max(mapXY(:,2)),median(abs(chord-lengths)));
    clear cleanup
end
book=fullfile(sourceRoot,'minnesota.xlsx');
nodes=sortrows(readmatrix(book,'Sheet','node','NumHeaderLines',1),1);
links=readmatrix(book,'Sheet','link','NumHeaderLines',1);
assert(isequal(size(nodes),[2642,3]) && isequal(size(links),[3303,2]));
assert(numel(unique(nodes(:,1)))==2642 && all(isfinite(nodes),'all'));
[ok,ends]=ismember(links,nodes(:,1)); assert(all(ok,'all'));
B=sparse(ends(:,1),ends(:,2),1,2642,2642); B=B|B';
assert(~any(diag(B)) && nnz(B)==6606);
[groups,sizes]=conncomp(graph(B)); [~,gi]=max(sizes); keep=groups==gi;
A=full(double(B(keep,keep))); sourceID=nodes(keep,1); mapXY=nodes(keep,2:3);
assert(all(mapXY(:,1)>-99 & mapXY(:,1)<-88 & mapXY(:,2)>42 & mapXY(:,2)<50));
positions=(mapXY-min(mapXY,[],1))./range(mapXY,1);
source="minnesota_road_data/raw.xlsx"; sourceField="node: X,Y (longitude, latitude)";
[u,v]=find(triu(A,1));edges=[sourceID(u) sourceID(v)];
fprintf('Minnesota component sizes: ');disp(sizes);
save(fullfile(outputRoot,'infra_minnesota.mat'),'A','positions','sourceID','mapXY','source','sourceField','edges','-v7');
end
