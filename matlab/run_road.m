function phi = run_road(inputFile,ri)
% Evaluate all subsets on a connected held-out road network using the MEX evaluator.
% Per-radius output axes are p, alpha and strategy.
validateattributes(ri,{'numeric'},{'scalar','integer','>=',1,'<=',4});
radii=.005:.005:.02;
R=radii(ri); P=0:.2:2; alpha=0:.1:1; W=100; M=W^2;
D=load(inputFile); [~,name]=fileparts(inputFile); A=D.A; n=size(A,1);
assert(all(conncomp(graph(A))==1) && isequal(D.positions,(D.mapXY-min(D.mapXY,[],1))./range(D.mapXY,1)));
[C,metrics]=compute_expanded_centralities(A);
V=virtualNodeDivide(A,D.positions,1/W);
[u,v]=ind2sub([n,n],V(:,3));deg=sum(A,2);edgeBenefit=C(u,:)./deg(u)+C(v,:)./deg(v);
[x,y]=ndgrid(1:W,1:W);grid=[x(:),y(:)]/W;
nm=pdist2(D.positions,grid)<R;vm=pdist2(V(:,1:2),grid)<R;
benefit=full(nm.'*C+vm.'*edgeBenefit);
active=find(any(nm,1)|any(vm,1));active=active(:);
nodes=cell(M,1);virtuals=cell(M,1);
for j=1:M,nodes{j}=find(nm(:,j));virtuals{j}=find(vm(:,j));end
[iv,jv]=find([nm(:,active);vm(:,active)]);
offsets=[0;cumsum(accumarray(jv,1))];
[uu,vv]=find(triu(A,1));[ok,ve]=ismember(V(:,3),sub2ind([n,n],uu,vv));assert(all(ok));
members=zeros(12,4095);labels=strings(4095,1);q=0;
for sizeS=1:12
 L=nchoosek(1:12,sizeS);
 for t=1:size(L,1)
   q=q+1;members(L(t,:),q)=1;labels(q)=strjoin(string(metrics(L(t,:))),'+');
 end
end
phi=zeros(11,11,4095); checks=0;tic
for pi=1:11
    nc=C(:,1).^P(pi);vc=V(:,4).^P(pi);budget=sum(nc);
    cost=nm.'*nc+vm.'*vc;ce=zeros(M,12);ce(active,:)=benefit(active,:)./cost(active);
    votes=zeros(M,12);
    for j=1:12
      [~,~,g]=unique(ce(:,j));cnt=accumarray(g,1);
      pts=[0;cumsum(cnt(1:end-1))];votes(:,j)=pts(g);
    end
    assert(all(ce(active,:)>0,'all'));
    for start=1:256:4095
      ids=start:min(start+255,4095);
      scores=votes(active,:)*members(:,ids);
      [~,orders]=sort(scores,1,'descend');
      effects=aggregate_lcc(nc,vc,orders,alpha*budget,[uu,vv],ve,offsets,iv,n);
      phi(pi,:,ids)=reshape(effects,1,11,[]);
    end
    % Original cluster reference, with empty circles included, for every p and R.
    for ci=[1 12 13 298 923 4095]
        if ci<=12,s=ce(:,ci);else,s=sum(votes(:,members(:,ci)>0),2);end
        [~,ord]=sort(s,'descend');
        ref=simuDisintegration_given_P(A,n,M,V,alpha,numel(alpha),ord,nodes,virtuals,nc,vc,budget);
        assert(isequal(ref,phi(pi,:,ci)),'Reference mismatch p=%d ci=%d',pi,ci);
        checks=checks+numel(alpha);
    end
    fprintf('%s R=%g p=%g elapsed %.1fs\n',name,R,P(pi),toc);
end
assert(all(phi(:,1,:)==0,'all') && all(diff(phi,1,2)>=0,'all') && max(phi(:))<=n);
assert(checks==726);
end
