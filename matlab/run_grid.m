function [phi,labels,greedy,rules] = run_grid(inputFile,ri,ids,includeBaselines)
% Evaluate one radius. Use the simulation functions in this folder and BCT.
% Inputs: MAT file with A and positions, radius index (1..4),
% one-based strategy indices in strategy_labels.csv and optional baselines.
% Output axes are p, alpha, strategy. Counts are absolute LCC reductions.
if nargin<3 || isempty(ids), ids=1:4095; end
if nargin<4, includeBaselines=false; end
validateattributes(ri,{'numeric'},{'scalar','integer','>=',1,'<=',4});
validateattributes(ids,{'numeric'},{'vector','integer','>=',1,'<=',4095});
ids=ids(:).';
D=load(inputFile,'A','positions');
A=double(full(D.A)); n=size(A,1);
assert(isequal(size(D.positions),[n,2]) && isequal(A,A.') && ~any(diag(A)));
assert(all(isfinite(D.positions),'all') && all(A==0 | A==1,'all'));
[C,metrics]=compute_expanded_centralities(A);
V=virtualNodeDivide(A,D.positions,.01);
if isempty(V), V=zeros(0,4); end
[u,v]=ind2sub([n,n],V(:,3));
deg=full(sum(A,2));
edgeBenefit=C(u,:)./deg(u)+C(v,:)./deg(v);
[x,y]=ndgrid(1:100,1:100); grid=[x(:),y(:)]/100;
M=size(grid,1); radii=.005:.005:.02; P=0:.2:2; alpha=0:.1:1;
nm=pdist2(D.positions,grid)<radii(ri);
vm=pdist2(V(:,1:2),grid)<radii(ri);
benefit=full(nm.'*C+vm.'*edgeBenefit);
nodes=cell(M,1); virtuals=cell(M,1);
for j=1:M
    nodes{j}=find(nm(:,j)); virtuals{j}=find(vm(:,j));
end
members=cell(4095,1); labels=strings(4095,1); q=0;
for k=1:12
    L=nchoosek(1:12,k);
    for j=1:size(L,1)
        q=q+1; members{q}=L(j,:);
        labels(q)=strjoin(string(metrics(L(j,:))),'+');
    end
end
labels=labels(ids);
phi=zeros(11,11,numel(ids)); greedy=[]; rules=[];
if includeBaselines
    greedy=zeros(11,11); rules=zeros(11,11,7);
end
for ip=1:11
    nc=C(:,1).^P(ip); vc=V(:,4).^P(ip);
    budget=sum(nc); cost=nm.'*nc+vm.'*vc;
    active=cost>0; ce=zeros(M,12);
    ce(active,:)=benefit(active,:)./cost(active);
    votes=zeros(M,12);
    for j=1:12
        [~,~,g]=unique(ce(:,j)); counts=accumarray(g,1);
        points=[0;cumsum(counts(1:end-1))]; votes(:,j)=points(g);
    end
    score=@(order) simuDisintegration_given_P(A,n,M,V,alpha,numel(alpha), ...
        order,nodes,virtuals,nc,vc,budget);
    for j=1:numel(ids)
        if ids(j)<=12
            s=ce(:,ids(j));
        else
            s=sum(votes(:,members{ids(j)}),2);
        end
        [~,order]=sort(s,'descend');
        phi(ip,:,j)=score(order);
    end
    if includeBaselines
        greedy(ip,:)=simuDisintegration_greedy_ratio(A,n,M,V,alpha,numel(alpha), ...
            nodes,virtuals,nc,vc,budget);
        orders=all_source_orders(ce,votes);
        for j=1:7
            rules(ip,:,j)=score(orders(:,j));
        end
    end
end
end

function orders=all_source_orders(ce,votes)
% Table 2 order. Ties in ordinal ranks use the original grid index.
[m,k]=size(ce); rank=zeros(m,k); mag=zeros(m,k);
for j=1:k
    x=ce(:,j);
    [~,order]=sort(x,'descend'); rank(order,j)=(1:m)';
    if max(x)>min(x), mag(:,j)=(x-min(x))/(max(x)-min(x)); end
end
orders=zeros(m,7);
[~,orders(:,1)]=sort(sum(votes,2),'descend');
[~,orders(:,2)]=sort(mean(rank,2),'ascend');
[~,orders(:,3)]=sort(median(rank,2),'ascend');
[~,orders(:,4)]=sort(sum(1./rank,2),'descend');
[~,orders(:,5)]=sort(sum(log(rank),2),'ascend');
[~,orders(:,6)]=sortrows([-sum(rank==1,2),sum(rank,2)],[1 2]);
[~,orders(:,7)]=sort(sum(mag,2),'descend');
end
